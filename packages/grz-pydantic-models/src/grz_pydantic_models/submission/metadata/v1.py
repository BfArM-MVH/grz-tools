from __future__ import annotations

import copy
import hashlib
import json
import logging
import re
from dataclasses import dataclass
from datetime import UTC, date, datetime, time, tzinfo
from enum import StrEnum
from functools import cache
from importlib.resources import files
from itertools import groupby
from operator import attrgetter
from pathlib import Path, PurePosixPath
from typing import Annotated, Any, Self, cast

from pydantic import (
    AfterValidator,
    ConfigDict,
    Field,
    StringConstraints,
    ValidationError,
    WithJsonSchema,
    field_validator,
    model_validator,
)
from pydantic.json_schema import GenerateJsonSchema

from ...common import StrictBaseModel, as_aware_datetime
from ...mii.consent import (
    BroadConsentVersion,
    Consent,
    Period,
    ProvisionType,
    Status,
    RELEVANT_CONSENT_DOCUMENT_OIDS,
)
from .. import thresholds as thresholds_model
from .versioning import Version

SCHEMA_URL_PATTERN = r"https://raw\.githubusercontent\.com/BfArM-MVH/MVGenomseq/refs/tags/v([0-9]+)\.([0-9]+)(?:\.([0-9]+))?/GRZ/grz-schema\.json"
REDACTED_TAN = "0" * 64
REDACTED_LOCAL_CASE_ID = "REDACTED_LOCAL_CASE_ID"
# The archive contains both an empty string and REDACTED_LOCAL_CASE_ID as redaction
# placeholders; neither spelling identifies a patient.
LOCAL_CASE_ID_PLACEHOLDERS = ("", REDACTED_LOCAL_CASE_ID)


def is_redacted_local_case_id(local_case_id: str | None) -> bool:
    """Whether *local_case_id* is a redaction placeholder rather than a submitter's value.

    A placeholder identifies no patient, so it must never be stored as one, keyed on, or
    treated as a case identifier.
    """
    return local_case_id is None or local_case_id in LOCAL_CASE_ID_PLACEHOLDERS


def redact_metadata_dict(metadata: dict[str, Any]) -> dict[str, Any]:
    """Redact a metadata document's sensitive fields in a copy, leaving the argument untouched.

    Replaces ``tanG`` with :data:`REDACTED_TAN`, ``localCaseId`` with
    :data:`REDACTED_LOCAL_CASE_ID`, and the index donor's pseudonym with ``"index"``.
    v1.1.7 and earlier (still supported) told submitters to put the tanG in ``donorPseudonym``;
    v1.2.1 onward says ``"index"``. So that overwrite can be removing a real tanG.

    Takes a plain dict so archival can apply it to the raw metadata.json it read from disk,
    keeping the archived record faithful to what the submitter sent, while
    :meth:`GrzSubmissionMetadata.to_redacted_dict` applies the same rule to a model dump.
    One list of sensitive fields, two carriers.

    :param metadata: Parsed metadata JSON. Not modified.
    :returns: A deep copy of ``metadata`` with the sensitive fields redacted.
    """
    redacted = copy.deepcopy(metadata)
    redacted["submission"]["tanG"] = REDACTED_TAN
    redacted["submission"]["localCaseId"] = REDACTED_LOCAL_CASE_ID
    for donor in redacted.get("donors", []):
        if donor.get("relation") == "index":
            donor["donorPseudonym"] = "index"
    return redacted


log = logging.getLogger(__name__)


Tan = Annotated[str, StringConstraints(pattern=r"^[A-Fa-f0-9]{64}$")]
SubmitterId = Annotated[str, StringConstraints(pattern=r"^[0-9]{9}$")]
GenomicDataCenterId = Annotated[str, StringConstraints(pattern=r"^GRZ[A-Z0-9]{3}[0-9]{3}$")]
ClinicalDataNodeId = Annotated[str, StringConstraints(pattern=r"^KDK[A-Z0-9]{3}[0-9]{3}$")]


def is_supported_version(version: str) -> bool:
    return Version("1.1.1") <= Version(version) <= Version("1.3.1")


class ResearchConsentCodes(StrEnum):
    """
    Permissions consent to research is derived from. Neither has been retired by the MII.

    Research use needs MDAT_WISSENSCHAFTLICH_NUTZEN_EU_DSGVO_NIVEAU, which the MII policy
    CodeSystem places inside the PATDAT_ERHEBEN_SPEICHERN_NUTZEN module, so permitting the module
    grants it as well. Either permit therefore suffices, while a deny on either revokes; see
    ``ResearchConsent.consents_to_research``.

    Matched on the OID alone: OIDs are globally unique, while the policy system is stated
    inconsistently, with and without its 'urn:oid:' prefix.
    """

    PATDAT_ERHEBEN_SPEICHERN_NUTZEN = "2.16.840.1.113883.3.1937.777.24.5.3.1"
    MDAT_WISSENSCHAFTLICH_NUTZEN_EU_DSGVO_NIVEAU = "2.16.840.1.113883.3.1937.777.24.5.3.8"


class DataCollectionConsentCodes(StrEnum):
    """
    Permissions that state which data a research consent covers, by when the data was collected.

    MDAT_ERHEBEN covers data collected after the consent (prospectively), and
    MDAT_RETROSPEKTIV_SPEICHERN_VERARBEITEN covers data collected before it (retrospectively);
    see ``ResearchConsent.consents_to_research``.

    Matched on the OID alone, like the ``ResearchConsentCodes``.
    """

    MDAT_ERHEBEN = "2.16.840.1.113883.3.1937.777.24.5.3.6"
    MDAT_RETROSPEKTIV_SPEICHERN_VERARBEITEN = "2.16.840.1.113883.3.1937.777.24.5.3.45"


class SubmissionType(StrEnum):
    """
    The options are: 'initial' for first submission, 'followup' is for followup submissions, 'addition' for additional submission, 'correction' for correction, 'test' for test submissions
    """

    initial = "initial"
    followup = "followup"
    addition = "addition"
    correction = "correction"
    test = "test"


class GenomicStudyType(StrEnum):
    """
    whether additional persons are tested as well
    """

    single = "single"
    duo = "duo"
    trio = "trio"


class GenomicStudySubtype(StrEnum):
    """
    whether tumor and/or germ-line are tested
    """

    tumor_only = "tumor-only"
    tumor_germline = "tumor+germline"
    germline_only = "germline-only"


class CoverageType(StrEnum):
    """
    Health insurance providers
    """

    # Gesetzliche Krankenversicherung
    GKV = "GKV"
    # Private Krankenversicherung
    PKV = "PKV"
    # Berufsgenossenschaft
    BG = "BG"
    # Selbstzahler
    SEL = "SEL"
    # Sozialamt
    SOZ = "SOZ"
    # Gesetzliche Pflegeversicherung
    GPV = "GPV"
    # Private Pflegeversicherung
    PPV = "PPV"
    # Beihilfe
    BEI = "BEI"
    # Sonstige Kostenträger
    SKT = "SKT"
    # Unklar/Unbekannt
    UNK = "UNK"


class DiseaseType(StrEnum):
    """
    Type of the disease
    """

    oncological = "oncological"
    rare = "rare"
    hereditary = "hereditary"


class Submission(StrictBaseModel):
    submission_date: date
    """
    Date of submission in ISO 8601 format YYYY-MM-DD
    """

    submission_type: SubmissionType
    """
    The options are: 'initial' for first submission, 'followup' is for followup submissions, 'addition' for additional submission, 'correction' for correction
    """

    tan_g: Tan
    """
    The VNg of the genomic data of the index patient that will be reimbursed --> a unique 32-length byte code represented in a hex string of length 64.
    Randomly generated by an LE and collision-free within an LE.
    """

    local_case_id: str
    """
    A local case identifier for synchronizing locally
    """

    coverage_type: CoverageType
    """
    Health insurance provider
    """

    submitter_id: SubmitterId
    """
    Institutional ID of the submitter according to §293 SGB V.
    """

    genomic_data_center_id: GenomicDataCenterId
    """
    ID of the genomic data center in the format GRZXXXnnn.
    """

    clinical_data_node_id: ClinicalDataNodeId
    """
    ID of the clinical data node in the format KDKXXXnnn.
    """

    disease_type: DiseaseType
    """
    Type of the disease
    """

    genomic_study_type: GenomicStudyType
    """
    whether additional persons are tested as well
    """

    genomic_study_subtype: GenomicStudySubtype
    """
    whether tumor and/or germ-line are tested
    """

    lab_name: str
    """
    Name of the sequencing lab.
    """

    @field_validator("submission_date", mode="before")
    @classmethod
    def _coerce_datetime_to_date(cls, value: Any) -> Any:
        if isinstance(value, datetime):
            return value.date()
        return value


class Gender(StrEnum):
    """
    Gender of the donor.
    """

    male = "male"
    female = "female"
    other = "other"
    unknown = "unknown"


class Relation(StrEnum):
    """
    Relationship of the donor in respect to the index patient, e.g. 'index', 'brother', 'mother', etc.
    """

    mother = "mother"
    father = "father"
    brother = "brother"
    sister = "sister"
    child = "child"
    index_ = "index"
    other = "other"


class MvConsentScopeType(StrEnum):
    """
    Consent or refusal to participate and consent, must be indicated for each option listed in the scope of consent.
    """

    permit = "permit"
    deny = "deny"


class MvConsentScopeDomain(StrEnum):
    """
    Scope of consent or revocation.
    """

    mv_sequencing = "mvSequencing"
    re_identification = "reIdentification"
    case_identification = "caseIdentification"


class MvConsentScope(StrictBaseModel):
    """
    The scope of the Modellvorhaben consent given by the donor.
    """

    type_: Annotated[MvConsentScopeType, Field(alias="type")]
    """
    Consent or refusal to participate and consent, must be indicated for each option listed in the scope of consent.
    """

    date: date
    """
    Date of signature of the pilot projects consent; in ISO 8601 format YYYY-MM-DD.
    """

    domain: MvConsentScopeDomain
    """
    Scope of consent or revocation.
    """


class MvConsent(StrictBaseModel):
    presentation_date: date | None = None
    """
    Date of delivery. Date (in ISO 8601 format YYYY-MM-DD) on which the Model Project Declaration of Participation 
    was presented to the patient, unless identical to the date of signature
    """

    version: str
    """
    Version of the declaration of participation. 
    Name and version of the declaration of participation in the MV GenomSeq, e.g.: 
    'Patient Info TE Consent MVGenomSeq vers01'
    """

    scope: list[MvConsentScope]
    """
    Modules of the consent to MV: must have at least a permit of mvSequencing
    """


@dataclass(frozen=True)
class ResearchConsentPackage:
    """
    The rules in which one MII "Modul Consent" package, named by ``researchConsents[].schemaVersion``, differs.

    ``docs/mii-consent.md`` lists every difference between the packages, with its source.
    """

    profile: str
    """Version of MII_PR_Consent_Einwilligung that the package ships."""

    requires_period_end: bool
    """
    Whether the profile pins the end of both provision periods to 1..1. ``test_model_matches_the_profile`` checks it
    against the vendored profiles.
    """

    requires_patient_reference_or_identifier: bool
    """
    Whether the IG text requires ``Consent.patient.reference`` or ``.identifier``. The profile requires neither, so no
    test can check this against an artefact. From 2026.0.0 on, the IG text of
    https://simplifier.net/guide/mii-ig-modul-consent-2026/MII-IG-Modul-Consent/TechnischeImplementierung/FHIRProfile/Consent
    requires it, and the IG text of the 2025 packages calls both optional.
    """


# MII "Modul Consent" package versions the Consent model is checked against, in publication order. A package
# cannot be accepted without deciding every rule. GRZ metadata schema 1.3.1 also lists 2026.0.1, which the MII has
# not released; add it here once it is, together with its artefacts in example_terminology.
RESEARCH_CONSENT_PACKAGES = {
    "2025.0.1": ResearchConsentPackage(
        profile="1.0.8", requires_period_end=True, requires_patient_reference_or_identifier=False
    ),
    "2025.0.2": ResearchConsentPackage(
        profile="1.0.8", requires_period_end=True, requires_patient_reference_or_identifier=False
    ),
    "2025.0.3": ResearchConsentPackage(
        profile="1.0.8", requires_period_end=True, requires_patient_reference_or_identifier=False
    ),
    "2025.0.4": ResearchConsentPackage(
        profile="1.0.8", requires_period_end=True, requires_patient_reference_or_identifier=False
    ),
    "2026.0.0": ResearchConsentPackage(
        profile="1.0.9", requires_period_end=False, requires_patient_reference_or_identifier=True
    ),
}

RESEARCH_CONSENT_PACKAGE_PROFILES = {version: package.profile for version, package in RESEARCH_CONSENT_PACKAGES.items()}

RESEARCH_CONSENT_SCHEMA_VERSIONS = tuple(RESEARCH_CONSENT_PACKAGES)

PROFILES_REQUIRING_PERIOD_END = frozenset(
    package.profile for package in RESEARCH_CONSENT_PACKAGES.values() if package.requires_period_end
)


def _validate_research_consent_schema_version(value: str) -> str:
    if value not in RESEARCH_CONSENT_SCHEMA_VERSIONS:
        raise ValueError(
            f"Unsupported researchConsent schemaVersion {value!r}; "
            f"accepted versions are {', '.join(RESEARCH_CONSENT_SCHEMA_VERSIONS)}"
        )
    return value


# Restated for JSON Schema, which cannot express a validator and would export a bare string.
ResearchConsentSchemaVersion = Annotated[
    str,
    AfterValidator(_validate_research_consent_schema_version),
    WithJsonSchema(
        {
            "type": "string",
            "description": "Schema version of de.medizininformatikinitiative.kerndatensatz.consent",
            "enum": list(RESEARCH_CONSENT_SCHEMA_VERSIONS),
        }
    ),
]


class ResearchConsentNoScopeJustification(StrEnum):
    UNABLE = "patient unable to consent"
    REFUSED = "patient refuses to sign consent"
    NO_RETURN = "patient did not return consent documents"
    OTHER = "other patient-related reason"
    LE_TECH = "consent information cannot be submitted by LE due to technical reason"
    LE_ORG = "consent is not implemented at LE due to organizational issues"


class ResearchConsent(StrictBaseModel):
    """
    Research consents. Multiple declarations of consent are possible! Must be assigned to the respective data sets.
    """

    schema_version: ResearchConsentSchemaVersion | None = None
    """
    Schema version of de.medizininformatikinitiative.kerndatensatz.consent
    """

    presentation_date: date | None = None
    """
    Date of the delivery of the research consent in ISO 8601 format (YYYY-MM-DD)
    """

    # try Consent model first, falling back to dict
    scope: Annotated[Consent | dict | None, Field(union_mode="left_to_right")] = None
    """
    Scope of the research consent in JSON format following the MII IG Consent FHIR schema
    (schemaVersion 2025.0.1 or newer).
    See 'https://simplifier.net/guide/mii-ig-modul-consent-2026' and
    'https://packages2.fhir.org/packages/de.medizininformatikinitiative.kerndatensatz.consent'.
    """

    no_scope_justification: ResearchConsentNoScopeJustification | None = None

    @model_validator(mode="after")
    def ensure_scope_xor_justification(self):
        if (self.scope is None) != (self.no_scope_justification is None):
            return self
        raise ValueError("Either scope or noScopeJustification must be provided, but not both.")

    @model_validator(mode="after")
    def ensure_top_level_provision_deny(self):
        if isinstance(self.scope, Consent):
            if (top_level_provision := self.scope.provision) and (top_level_provision.type != ProvisionType.DENY):
                raise ValueError(
                    f"The root provision type must be deny, not {self.scope.provision.type}, "
                    "since the profile follows an opt-in consent scheme. "
                    "Explicit opt-in consents must be made via nested provisions."
                )
        elif self.scope:
            log.warning(
                "Could not recognize the object passed to researchConsents[].scope as a FHIR Consent profile. "
                "GRZs cannot confirm non-MVH research consent unless a valid FHIR Consent profile is provided. "
                "This is not currently required for submission. "
                "See below for errors encountered during validation."
            )
            try:
                Consent(**self.scope)
                raise RuntimeError(
                    "Pydantic correctly parsed research consent scope but failed to assign it to the correct type during model validation"
                )
            except ValidationError as e:
                for error in e.errors():
                    log.warning(
                        f"Validation error of type '{error['type']}' at location '{'.'.join(str(l) for l in error['loc'])}': {error['msg']}"
                    )

        return self

    @model_validator(mode="after")
    def warn_when_not_in_force(self):
        """
        A status other than active is easy to state by mistake, and otherwise surfaces only as a
        consented flag reading False.
        """
        if isinstance(self.scope, Consent) and not self.scope.is_in_force:
            log.warning(
                f"Research consent has status '{self.scope.status}' rather than '{Status.ACTIVE}', "
                "so it grants nothing regardless of its provisions."
            )
        return self

    @model_validator(mode="after")
    def ensure_period_end_where_the_profile_requires_it(self):
        """
        Reject an open-ended period under a package whose profile pins the period end to 1..1.

        A period without an end never expires, so honouring one where the profile demands an end
        would grant indefinitely a permission that was written to run out.

        A submission declaring no schemaVersion, which metadata 1.3 permits, names no package and
        therefore no profile, so nothing is enforced here.
        """
        if self.schema_version is None or not isinstance(self.scope, Consent):
            return self

        package = RESEARCH_CONSENT_PACKAGES[self.schema_version]
        if not package.requires_period_end or self.scope.provision is None:
            return self

        root = self.scope.provision
        periods = [("provision.period", root.period)] if root.period is not None else []
        periods += [
            (f"provision.provision[{index}].period", nested.period) for index, nested in enumerate(root.provision)
        ]
        if open_ended := [name for name, period in periods if period.end is None]:
            raise ValueError(
                f"researchConsent schemaVersion {self.schema_version} ships MII consent profile {package.profile}, "
                f"which requires an end on every provision period; missing on {', '.join(open_ended)}"
            )
        return self

    @staticmethod
    def _as_utc_datetime(value: date | datetime, zone_default: tzinfo = UTC) -> datetime:
        """Coerce a date or datetime to a timezone-aware datetime.

        :param value: date or datetime to coerce.
        :param zone_default: tzinfo to attach when ``value`` is naive (no tzinfo).
        :returns: timezone-aware datetime.
        """
        if isinstance(value, datetime):
            return as_aware_datetime(value, zone_default)
        return datetime.combine(value, time.min, tzinfo=zone_default)

    @property
    def broad_consent_versions(self) -> frozenset[BroadConsentVersion]:
        """
        Versions of the MII broad consent document this consent declares, derived from its policy OIDs.

        Empty if the scope did not parse as a FHIR Consent or states no recognized OID. The declared
        ``schemaVersion`` names the KDS package instead and says nothing about the document version.
        """
        return self.scope.broad_consent_versions if isinstance(self.scope, Consent) else frozenset()

    def consent_by_code(self, dt: date | datetime) -> dict[str, bool]:
        dt = self._as_utc_datetime(dt)
        code2consent: dict[str, bool] = {}

        if not isinstance(self.scope, Consent):
            # the scope fell back to dict, so nothing can be read from it
            return code2consent

        # Consent.status is a modifier element: a consent that is not in force grants nothing,
        # no matter what its provisions say.
        if not self.scope.is_in_force or self.scope.provision is None:
            return code2consent

        # the root provision frames every nested rule: outside its period, none of them applies.
        # Before schema v1.3 the root period may be missing. Then only the nested periods count.
        root_period = self.scope.provision.period
        if root_period is not None and not root_period.contains(dt):
            return code2consent

        for provision in self.scope.provision.provision:
            if not provision.period.contains(dt):
                continue
            for codeable_concept in provision.code:
                for coding in codeable_concept.coding:
                    if provision.type == ProvisionType.PERMIT:
                        code2consent[coding.code] = code2consent.get(coding.code, True)
                    else:
                        code2consent[coding.code] = False

        return code2consent

    @staticmethod
    def merged_consent_by_code(consents: list[ResearchConsent], date: date) -> dict[str, bool]:
        code2consent: dict[str, bool] = {}
        for consent in consents:
            for code, consented in consent.consent_by_code(date).items():
                if code in code2consent:
                    # keep permit only if both permitted
                    code2consent[code] = code2consent[code] and consented
                else:
                    code2consent[code] = consented
        return code2consent

    @staticmethod
    def consents_to_research(consents: list[ResearchConsent], usage_date: date, data_date: date) -> bool:
        """
        Whether ``consents`` grant consent to research at ``usage_date`` for data collected at ``data_date``.

        True if ``data_date`` falls into the right period of MDAT_ERHEBEN (prospectively) or
        MDAT_RETROSPEKTIV_SPEICHERN_VERARBEITEN (retrospectively) of a consent and that consent isn't followed
        by a deny of sorts. Note that denies may be simply dropped and not stated explicitly.
        Relevant denies are MDAT_WISSENSCHAFTLICH_NUTZEN_EU_DSGVO_NIVEAU but also to
        MDAT_RETROSPEKTIV_SPEICHERN_VERARBEITEN.

        :param consents: research consents to evaluate together.
        :param usage_date: date the consent state is evaluated at for research use.
        :param data_date: date the data collection to be used in research.
        :returns: True if research consent is granted at ``date``.
        """

        # TODO: Maybe also consider minor BC
        # group consents by date
        # TODO: should also group by oid (in case there are different types of consent
        #       on the same day (e.g. a consent followed by a withdrawal).
        by_day: dict[datetime, list[ResearchConsent]] = {}
        skipped: list[str] = []
        for index, consent in enumerate(consents):
            if consent.scope is None:
                skipped.append(f"researchConsents[{index}] has no scope ({consent.no_scope_justification})")
            elif not isinstance(consent.scope, Consent):
                skipped.append(f"researchConsents[{index}] has a scope that is not a valid FHIR Consent")
            elif not consent.scope.is_in_force:
                skipped.append(f"researchConsents[{index}] is not in force, status '{consent.scope.status}'")
            elif not any([oid in RELEVANT_CONSENT_DOCUMENT_OIDS for oid in consent.scope.document_oids]):
                skipped.append(f"researchConsents[{index}] OID is not relevant  '{consent.document_oids}'")
                # consider throwing an error (not for the minor versions / addl moduls but everything else)
            else:
                consent_date = datetime.fromisoformat(consent.scope.date_time.raw)  # FIXME this needs to be a proper datetime
                if consent_date.tzinfo is None:
                    consent_date = consent_date.replace(tzinfo=UTC)
                by_day.setdefault(
                    consent_date,
                    [],
                ).append(consent)

        # Sort by time
        sorted_codes_for_use = []
        sorted_codes_for_data_collection = []
        sorted_versions = []
        idx_before_data = -1
        for idx, (consent_date, resources) in enumerate(sorted(by_day.items())):
            if consent_date.date() < data_date:
                idx_before_data = idx
            version_is_1_7_2 = False
            for consent in resources:
                version_is_1_7_2 |= BroadConsentVersion.V1_7_2 in consent.broad_consent_versions
                # TODO: We may need to make sure that denies remain valid even after end date.
                sorted_codes_for_use.append(consent.consent_by_code(usage_date))
                sorted_codes_for_data_collection.append(consent.consent_by_code(data_date))
                sorted_versions.append(version_is_1_7_2)

        # v1 am 1.1. einwilligung, v2 1.2. keine einwilligung, v3 1.3. umentschieden --> einwilligung prospektiven
        # Sequenzierung am 15.1.
        # idx_before_data 0 --> v1
        # usage_date 17.1. --> true
        # usage_date 15.2. --> false
        # usage_date nach 1.3. --> false

        # Sequenzierung am 2.3.
        #  usage_date nach 1.3. --> True

        # beispiel 1.3. einwilligung, sequenzierung am 15.1. --> False

        # falls PATDAT_ERHEBEN_SPEICHERN_NUTZEN sollten wir data_date check max 5 Jahre einführen.

        # Level 1 und alle Level 2,
        # nur Level 1
        # nur Level 2
        # Level 1 und manchmal Level 2
        # Plattform sollte nicht interpretieren


        # retro - langt der jüngste?
        # sequenzierung x  danach MDAT_RETROSPEKTIV_SPEICHERN_VERARBEITEN true
        # alle consents danach nicht MDAT_WISSENSCHAFTLICH_NUTZEN_EU_DSGVO_NIVEAU oder  PATDAT_ERHEBEN_SPEICHERN_NUTZEN deny sagen

        # If data could be covered prospectively:
        if idx_before_data > -1 and (
            sorted_codes_for_data_collection[idx_before_data].get(DataCollectionConsentCodes.MDAT_ERHEBEN, False) # if true MDAT_ERHEBEN
            or (
                DataCollectionConsentCodes.MDAT_ERHEBEN not in sorted_codes_for_data_collection[idx_before_data]
                and sorted_codes_for_data_collection[idx_before_data].get(
                    ResearchConsentCodes.PATDAT_ERHEBEN_SPEICHERN_NUTZEN, False
                )
            )
        ):
            # before data_date either MDAT_ERHEBEN permit or (PATDAT_ERHEBEN_SPEICHERN_NUTZEN permit and no MDAT_ERHEBEN deny)
            # check usage is fine for that and following consents
            prosp_use = True
            for code2consent, version_is_1_7_2 in zip(
                sorted_codes_for_use[idx_before_data:], sorted_versions[idx_before_data:]
            ):
                if ResearchConsentCodes.MDAT_WISSENSCHAFTLICH_NUTZEN_EU_DSGVO_NIVEAU in code2consent:
                    if not code2consent[ResearchConsentCodes.MDAT_WISSENSCHAFTLICH_NUTZEN_EU_DSGVO_NIVEAU]:
                        prosp_use = False
                        # subsequent explicit deny overwrites previous permits
                        break
                elif not code2consent.get(ResearchConsentCodes.PATDAT_ERHEBEN_SPEICHERN_NUTZEN, False):
                    # (potentially implicit) deny overwrites previous permits
                    prosp_use = False
                    break

                if version_is_1_7_2:
                    if not code2consent.get(DataCollectionConsentCodes.MDAT_RETROSPEKTIV_SPEICHERN_VERARBEITEN, False):
                        # (potentially implicit) retrospective deny overwrites previous prospective permits
                        # retro module not in 1.6.d and 1.6.f
                        # in 1.7.2 we cannot distinguish someone not being asked from someone saying no
                        # but their deny being left out - hence we assume if it is not there it's a deny.
                        prosp_use = False
                        break


            # Fall 1
            # v1 1.6.d am 1.1. prosp einwilligung MDAT_ERHEBEN,
            # v2 1.7.2 am 1.2. prosp einwilligung MDAT_ERHEBEN deny MDAT_RETROSPEKTIV_SPEICHERN_VERARBEITEN

            # sequenzierungsdaten am 15.1. können nach 1.2. nicht genutzt werden

            # Fall 2
            # v1 1.6.d am 1.1. prosp einwilligung MDAT_ERHEBEN,
            # v2 1.7.2 am 1.2. prosp einwilligung MDAT_ERHEBEN nicht abgefragt MDAT_RETROSPEKTIV_SPEICHERN_VERARBEITEN
            #  sequenzierungsdaten am 15.1. können nach 1.2. genutzt werden


            if prosp_use:
                # Note that we assume that even in the case of a partial withdrawal, a withdrawal of MDAT_ERHEBEN
                # would always go with one for MDAT_WISSENSCHAFTLICH_NUTZEN_EU_DSGVO_NIVEAU.
                # TODO: Confirm this assumption with the task force.
                return True

        # If data could be covered retrospectively in last consent:
        if idx_before_data >= len(sorted_codes_for_use) - 1:
            return False
        code2consent, version_is_1_7_2 = list(reversed(
            list(zip(sorted_codes_for_use[idx_before_data + 1 :], sorted_versions[idx_before_data + 1 :]))
        ))[-1]
        if not version_is_1_7_2:
            return False
        if ResearchConsentCodes.MDAT_WISSENSCHAFTLICH_NUTZEN_EU_DSGVO_NIVEAU in code2consent:
            if not code2consent[ResearchConsentCodes.MDAT_WISSENSCHAFTLICH_NUTZEN_EU_DSGVO_NIVEAU]:
                return False
        elif not code2consent.get(ResearchConsentCodes.PATDAT_ERHEBEN_SPEICHERN_NUTZEN, False):
            return False
        if code2consent.get(DataCollectionConsentCodes.MDAT_RETROSPEKTIV_SPEICHERN_VERARBEITEN, False):
            return True
        return False

    def explain_no_research_consent(self, dt: date | datetime) -> str | None:
        """
        Why this consent permits no research at ``dt``.

        The checks follow the order in which ``consent_by_code`` reads the scope.
        The reason is phrased to follow the name of the consent, such as ``researchConsents[0]``.
        It leaves out ``dt``, so that a caller can state it once for several consents.

        :param dt: date or datetime the consent state is evaluated at.
        :returns: the reason, or ``None`` if this consent permits research at ``dt``.
        """
        if self.scope is None:
            # ensure_scope_xor_justification guarantees a noScopeJustification here
            return f"has no scope, noScopeJustification '{self.no_scope_justification}'"
        if not isinstance(self.scope, Consent):
            return f"has a scope that is not a valid FHIR Consent: {_why_not_a_consent(self.scope)}"

        research = {
            code: permitted for code, permitted in self.consent_by_code(dt).items() if code in ResearchConsentCodes
        }
        if denied := [ResearchConsentCodes(code).name for code, permitted in research.items() if not permitted]:
            return f"denies {', '.join(denied)}"
        if research:
            return None
        return _why_no_research_code(self.scope, self._as_utc_datetime(dt))


def _why_not_a_consent(scope: dict) -> str:
    """
    Why *scope* does not parse as a :class:`Consent`.

    :param scope: a research consent scope that the model kept as a dict.
    :returns: the location and message of each validation error, separated by ``; ``.
    """
    try:
        Consent.model_validate(scope)
    except ValidationError as e:
        return "; ".join(
            f"{'.'.join(map(str, error['loc']))}: {error['msg']}" if error["loc"] else error["msg"]
            for error in e.errors()
        )
    raise RuntimeError("The scope parses as a Consent, but the model kept it as a dict.")


def _why_no_research_code(scope: Consent, moment: datetime) -> str:
    """
    Why ``ResearchConsent.consent_by_code`` states no research code for *scope* at *moment*.

    The checks follow the order in which ``consent_by_code`` skips the scope or a provision.

    :param scope: the consent that states no research code at *moment*.
    :param moment: the moment the consent state is evaluated at.
    :returns: the reason, phrased to follow the name of the consent.
    """
    if not scope.is_in_force:
        return f"is not in force, status '{scope.status}'"
    if scope.provision is None:
        return "has no provision"
    root_period = scope.provision.period
    if root_period is not None and not root_period.contains(moment):
        return f"is outside the root provision period {_period_text(root_period)}"
    research_periods = [
        provision.period
        for provision in scope.provision.provision
        if any(coding.code in ResearchConsentCodes for concept in provision.code for coding in concept.coding)
    ]
    if not research_periods:
        return "has no provision for a research code"
    return "is outside every research provision period: " + ", ".join(
        _period_text(period) for period in research_periods
    )


def _period_text(period: Period) -> str:
    """
    A period as a report states it, such as ``2020-09-01 to 2050-08-31``.

    :param period: the period to state.
    :returns: the bounds as submitted.
    """
    if period.end is None:
        return f"{period.start} without end"
    return f"{period.start} to {period.end}"


class TissueOntology(StrictBaseModel):
    name: str
    """
    Name of the tissue ontology
    """

    version: str
    """
    Version of the tissue ontology
    """


class SampleConservation(StrEnum):
    """
    Sample conservation
    """

    fresh_tissue = "fresh-tissue"
    cryo_frozen = "cryo-frozen"
    ffpe = "ffpe"
    other = "other"
    unknown = "unknown"


class SequenceType(StrEnum):
    """
    Type of sequence (DNA or RNA)
    """

    dna = "dna"
    rna = "rna"


class SequenceSubtype(StrEnum):
    """
    Subtype of sequence (germline, somatic, etc.)
    """

    germline = "germline"
    somatic = "somatic"
    other = "other"
    unknown = "unknown"


class FragmentationMethod(StrEnum):
    """
    Fragmentation method
    """

    sonication = "sonication"
    enzymatic = "enzymatic"
    none = "none"
    other = "other"
    unknown = "unknown"


class LibraryType(StrEnum):
    """
    Library type
    """

    panel = "panel"
    panel_lr = "panel_lr"
    wes = "wes"
    wes_lr = "wes_lr"
    wgs = "wgs"
    wgs_lr = "wgs_lr"
    wxs = "wxs"
    wxs_lr = "wxs_lr"
    other = "other"
    unknown = "unknown"


class EnrichmentKitManufacturer(StrEnum):
    """
    Manufacturer of the enrichment kit
    """

    illumina = "Illumina"
    agilent = "Agilent"
    twist = "Twist"
    neb = "NEB"
    other = "other"
    unknown = "unknown"
    none = "none"


class SequencingLayout(StrEnum):
    """
    The sequencing layout, aka the end type of sequencing.
    """

    single_end = "single-end"
    paired_end = "paired-end"
    reverse = "reverse"
    other = "other"


class TumorCellCountMethod(StrEnum):
    """
    Method used to determine cell count.
    """

    pathology = "pathology"
    bioinformatics = "bioinformatics"
    other = "other"
    unknown = "unknown"


class TumorCellCount(StrictBaseModel):
    """
    Tuple of tumor cell counts and how they were determined.
    """

    count: Annotated[float, Field(ge=0.0, le=100.0)]
    """
    Tumor cell count in %
    """

    method: TumorCellCountMethod
    """
    Method used to determine cell count.
    """


class CallerUsedItem(StrictBaseModel):
    name: str
    """
    Name of the caller used
    """

    version: str
    """
    Version of the caller used
    """


class FileType(StrEnum):
    """
    Type of the file; if BED file is submitted, only 1 file is allowed.
    """

    bam = "bam"
    vcf = "vcf"
    bed = "bed"
    fastq = "fastq"


class ChecksumType(StrEnum):
    """
    Type of checksum algorithm used
    """

    sha256 = "sha256"


class ReadOrder(StrEnum):
    """
    Indicates the read order for paired-end reads.
    """

    r1 = "R1"
    r2 = "R2"


def _path_is_relative_and_normalized(path_str: str) -> str:
    path = PurePosixPath(path_str)
    if path.is_absolute():
        raise ValueError(
            "File paths must be relative to files/ under the submission root, "
            "e.g.: patient_001/patient_001_dna.fastq.gz; "
            "symlinks are allowed."
        )
    # pathlib.Path does not normalize '..' so we must explicitly check
    if (".." in path.parts) or (str(path) != path_str):
        raise ValueError("File paths must be normalized. '..' or '.' in paths is not allowed.")

    return path_str


class File(StrictBaseModel):
    file_path: Annotated[str, AfterValidator(_path_is_relative_and_normalized)]
    """
    Path relative to files/ under the submission root, for example 'patient_001/patient_001_dna.bam'
    for a submission layout similar to:

    my_submission/
      files/
        patient_001/…
      metadata/
    """

    file_type: FileType
    """
    Type of the file; if BED file is submitted, only 1 file is allowed.
    """

    read_length: Annotated[int, Field(strict=True, ge=0)] | None = None
    """
    The read length; in the case of long-read sequencing it is the rounded average read length.
    """

    checksum_type: ChecksumType | None = ChecksumType.sha256
    """
    Type of checksum algorithm used
    """

    file_checksum: Annotated[str, StringConstraints(pattern=r"^[a-fA-F0-9]{64}$")]
    """
    checksum of the file
    """

    file_size_in_bytes: Annotated[int, Field(strict=True, ge=0)]
    """
    Size of the file in bytes
    """

    read_order: ReadOrder | None = None
    """
    Indicates the read order for paired-end reads.
    """

    flowcell_id: str | None = None
    """
    Indicates the flow cell.
    """

    lane_id: str | None = None
    """
    Indicates the lane
    """

    @model_validator(mode="after")
    def ensure_read_length_is_present_for_bam_and_fastq(self):
        if self.file_type in {FileType.bam, FileType.fastq} and self.read_length is None:
            raise ValueError(f"Read length missing for file '{self.file_path}' of type '{self.file_type}'.")
        return self

    @model_validator(mode="after")
    def ensure_extension_matches_type(self):
        """
        The QC pipeline will reject file names that don't satify the criteria below.
        """
        file_path = Path(self.file_path)
        match self.file_type:
            case FileType.bam:
                if re.fullmatch(r"\S+\.bam", file_path.name) is None:
                    raise ValueError("BAM files must have no spaces in the file name and a .bam extension")
            case FileType.bed:
                if re.fullmatch(r"\S+\.bed(?:\.gz)?", file_path.name) is None:
                    raise ValueError("BED files must have no spaces in the file name and a .bed or .bed.gz extension")
            case FileType.fastq:
                if re.fullmatch(r"\S+\.f(?:ast)?q\.gz", file_path.name) is None:
                    raise ValueError(
                        "FASTQ files must have no spaces in the file name and have a .fastq.gz or .fq.gz extension"
                    )
        return self

    def encrypted_file_path(self):
        return self.file_path + ".c4gh"


class PercentBasesAboveQualityThreshold(StrictBaseModel):
    """Percentage of bases with a specified minimum quality threshold"""

    minimum_quality: Annotated[float, Field(strict=True, ge=0.0)]
    """The minimum quality score threshold"""

    percent: Annotated[float, Field(strict=True, ge=0.0, le=100.0)]
    """
    Percentage of bases with a specified minimum quality threshold, according to https://www.bfarm.de/SharedDocs/Downloads/DE/Forschung/modellvorhaben-genomsequenzierung/Qs-durch-GRZ.pdf?__blob=publicationFile
    """


class ReferenceGenome(StrEnum):
    """
    Reference genome used according to the Genome Reference Consortium (https://www.ncbi.nlm.nih.gov/grc)
    """

    GRCh37 = "GRCh37"
    GRCh38 = "GRCh38"


class SequenceData(StrictBaseModel):
    bioinformatics_pipeline_name: str
    """
    Name of the bioinformatics pipeline used
    """

    bioinformatics_pipeline_version: str
    """
    Version or commit hash of the bioinformatics pipeline
    """

    reference_genome: ReferenceGenome
    """
    Reference genome used according to the Genome Reference Consortium (https://www.ncbi.nlm.nih.gov/grc)
    """

    percent_bases_above_quality_threshold: PercentBasesAboveQualityThreshold
    """
    Percentage of bases with a specified minimum quality threshold
    """

    mean_depth_of_coverage: Annotated[float, Field(strict=True, ge=0.0)]
    """
    Mean depth of coverage
    """

    min_coverage: Annotated[float, Field(strict=True, ge=0.0)]
    """
    Minimum coverage
    """

    targeted_regions_above_min_coverage: Annotated[float, Field(strict=True, ge=0.0, le=1.0)]
    """
    Fraction of targeted regions that are above minimum coverage
    """

    non_coding_variants: bool
    """
    The analysis includes non-coding variants -> true or false
    """

    caller_used: list[CallerUsedItem]
    """
    Caller that is used in the pipeline
    """

    files: list[File]
    """
    List of files generated and required in this analysis.
    """

    def contains_files(self, file_type: FileType) -> bool:
        return any(f.file_type == file_type for f in self.files)

    def list_files(self, file_type: FileType) -> list[File]:
        return [f for f in self.files if f.file_type == file_type]


class LabDatum(StrictBaseModel):
    lab_data_name: str
    """
    Name/ID of the biospecimen e.g. 'Blut DNA normal'
    """

    tissue_ontology: TissueOntology

    tissue_type_id: str
    """
    Tissue ID according to the ontology in use.
    """

    tissue_type_name: str
    """
    Tissue name according to the ontology in use.
    """

    sample_date: date
    """
    Date of sample in ISO 8601 format YYYY-MM-DD
    """

    sample_conservation: SampleConservation
    """
    Sample conservation
    """

    sequence_type: SequenceType
    """
    Type of sequence (DNA or RNA)
    """

    sequence_subtype: SequenceSubtype
    """
    Subtype of sequence (germline, somatic, etc.)
    """

    fragmentation_method: FragmentationMethod
    """
    Fragmentation method
    """

    library_type: LibraryType
    """
    Library type
    """

    library_prep_kit: str
    """
    Name/version of the library prepkit
    """

    library_prep_kit_manufacturer: str
    """
    Library prep kit manufacturer
    """

    sequencer_model: str
    """
    Name/version of the sequencer model
    """

    sequencer_manufacturer: str
    """
    Sequencer manufacturer
    """

    kit_name: str
    """
    Name/version of the sequencing kit
    """

    kit_manufacturer: str
    """
    Sequencing kit manufacturer
    """

    enrichment_kit_manufacturer: EnrichmentKitManufacturer
    """
    Manufacturer of the enrichment kit
    """

    enrichment_kit_description: str
    """
    Name/version of the enrichment kit
    """

    barcode: str
    """
    The barcode used or 'na'
    """

    sequencing_layout: SequencingLayout
    """
    The sequencing layout, aka the end type of sequencing.
    """

    tumor_cell_count: list[TumorCellCount] | None = None
    """
    Tuple of tumor cell counts and how they were determined.
    """

    sequence_data: SequenceData | None = None
    """
    Sequence data generated from the wet lab experiment.
    """

    @model_validator(mode="after")
    def ensure_sequence_data_is_not_empty(self) -> Self:
        if not self.sequence_data:
            raise ValueError(
                f"No sequence data for '{self.lab_data_name}'. "
                "If this truly is a submission without sequence data, "
                "only submission of relevant data to a clinical data node / KDK is necessary."
            )
        return self

    @model_validator(mode="after")
    def validate_sequencing_setup(self) -> Self:
        if self.library_type in {LibraryType.wxs, LibraryType.wxs_lr} and self.sequence_type != SequenceType.rna:
            raise ValueError(
                f"Error in lab datum '{self.lab_data_name}': "
                f"WXS requires RNA sequencing, but got '{self.sequence_type}'."
            )
        return self

    @model_validator(mode="after")
    def ensure_unpaired_long_read_data(self) -> Self:
        if self.library_type.endswith("_lr") and (self.sequencing_layout == SequencingLayout.paired_end):
            raise ValueError("Long read libraries can't be paired-end.")
        return self

    @model_validator(mode="after")
    def validate_sequencing_file_exists(self):  # noqa: C901
        """
        Check if there is a FASTQ or BAM file (depending on library type)
        """
        if self.sequence_data is None:
            # Skip if no sequence data is present
            return self

        fastq_files = self.sequence_data.list_files(FileType.fastq)
        bam_files = self.sequence_data.list_files(FileType.bam)

        if self.library_type.endswith("_lr"):
            if len(fastq_files) + len(bam_files) == 0:
                raise ValueError("Long-read datasets must contain at least one BAM or FASTQ file!")
        else:
            if len(bam_files) > 0:
                raise ValueError("Short-read datasets cannot contain BAM files!")
            if len(fastq_files) == 0:
                raise ValueError("Short-read datasets must contain at least one FASTQ file!")

        if self.sequencing_layout == SequencingLayout.paired_end:
            # check if read order is specified
            for i in fastq_files:
                if i.read_order is None:
                    raise ValueError(
                        f"Error in lab datum '{self.lab_data_name}': "
                        f"No read order specified for FASTQ file '{i.file_path}'!"
                    )

            key = lambda f: (f.flowcell_id, f.lane_id)
            fastq_files.sort(key=key)
            for (flowcell_id, lane_id), group in groupby(fastq_files, key):
                files = list(group)

                # separate R1 and R2 files
                fastq_r1_files = [f for f in files if f.read_order == ReadOrder.r1]
                fastq_r2_files = [f for f in files if f.read_order == ReadOrder.r2]

                # check that there are exactly one R1 and on R2 file present
                if (len(fastq_r1_files) != 1) or (len(fastq_r2_files) != 1):
                    raise ValueError(
                        f"Error in lab datum '{self.lab_data_name}': "
                        f"Paired end sequencing layout but not there is not exactly one R1 and one R2 file for flowcell id '{flowcell_id}', lane id '{lane_id}'!"
                    )

        return self

    @model_validator(mode="after")
    def ensure_unique_run_id(self) -> Self:
        if not self.sequence_data:
            return self

        read_files = filter(lambda f: f.file_type in {FileType.fastq, FileType.bam}, self.sequence_data.files)
        read_files_sorted = sorted(read_files, key=attrgetter("flowcell_id", "lane_id", "read_order"))
        for (flowcell_id, lane_id, read_order), group in groupby(
            read_files_sorted, key=attrgetter("flowcell_id", "lane_id", "read_order")
        ):
            group_t = tuple(group)
            if len(group_t) > 1:
                raise ValueError(
                    "Each read file in a lab datum must have a unique combination of flowcell_id, lane_id, and read_order. "
                    f"Found {len(group_t)} files with flowcell_id '{flowcell_id}', lane_id '{lane_id}', and read_order '{read_order}': {', '.join(f.file_path for f in group_t)}"
                )
        return self


class Donor(StrictBaseModel):
    # v1.1.7 and earlier (still supported) said "For Index patient use TanG", so a document in
    # that range may carry the tanG here. v1.2.1 onward says "index", as the description below.
    donor_pseudonym: str
    """
    A unique identifier given by the Leistungserbringer for each donor of a single, duo or trio sequencing;
    the donorPseudonym needs to be identifiable by the Leistungserbringer
    in case of changes to the consents by one of the donors.
    For Index patient use index.
    """

    gender: Gender
    """
    Gender of the donor.
    """

    relation: Relation
    """
    Relationship of the donor in respect to the index patient, e.g. 'index', 'brother', 'mother', etc.
    """

    mv_consent: MvConsent

    research_consents: list[ResearchConsent]
    """
    Research consents. Multiple declarations of consent are possible! Must be assigned to the respective data sets.
    """

    lab_data: list[LabDatum]
    """
    Lab data related to the donor.
    """

    @model_validator(mode="after")
    def warn_empty_sequence_data(self):
        for lab_datum in self.lab_data:
            if lab_datum.sequence_data is None:
                log.warning(
                    f"No sequence data found for lab datum '{lab_datum.lab_data_name}' in donor '{self.donor_pseudonym}'. "
                    "Is this a submission without sequence data?"
                )
        return self

    @model_validator(mode="after")
    def validate_target_bed_files_exist(self):
        """
        Check if the submission has the required bed files for panel sequencing.
        """
        lib_types = {
            LibraryType.panel,
            LibraryType.wes,
            LibraryType.wxs,
            LibraryType.panel_lr,
            LibraryType.wes_lr,
            LibraryType.wxs_lr,
        }

        for lab_datum in self.lab_data:
            if (
                lab_datum.sequence_data is not None
                and lab_datum.library_type in lib_types
                and not lab_datum.sequence_data.contains_files(FileType.bed)
            ):
                raise ValueError(
                    f"BED file missing for lab datum '{lab_datum.lab_data_name}' in donor '{self.donor_pseudonym}'."
                )

        return self

    @model_validator(mode="after")
    def validate_vcf_file_exists(self):
        """
        Check if there is a VCF file
        """
        for lab_datum in self.lab_data:
            if lab_datum.sequence_data is not None and not lab_datum.sequence_data.contains_files(FileType.vcf):
                log.warning(
                    f"VCF file missing for lab datum '{lab_datum.lab_data_name}' in donor '{self.donor_pseudonym}'."
                    "VCF files are recommended, but not required."
                )

        return self

    def consents_to_research(self, date: date) -> bool:
        return ResearchConsent.consents_to_research(self.research_consents, date)

    def explain_no_research_consent(self, date: date) -> str | None:
        """
        Why this donor gives no research consent at ``date``.

        Names every research consent that permits no research, each with its own reason.
        A consent that permits research is never named: it cannot be the cause,
        because a single deny in another consent refuses for the donor.

        :param date: date the consent state is evaluated at.
        :returns: the reasons as one line, or ``None`` if the donor consents to research at ``date``.
        """
        if self.consents_to_research(date):
            return None
        if not self.research_consents:
            return "no researchConsents"
        return ", ".join(
            f"researchConsents[{index}] {reason}"
            for index, consent in enumerate(self.research_consents)
            if (reason := consent.explain_no_research_consent(date)) is not None
        )

    def consents_to_mv(self) -> bool:
        if self.mv_consent.scope:
            return any(
                scope.domain == MvConsentScopeDomain.mv_sequencing and scope.type_ == MvConsentScopeType.permit
                for scope in self.mv_consent.scope
            )
        else:
            if self.relation not in {Relation.mother, Relation.father}:
                log.warning("Donors must have at least a permit of mvSequencing. Exemptions only apply to parents.")
                return False
            if not self.research_consents:
                log.warning(
                    "Neither mvConsent nor researchConsent provided. Cannot confirm donor consented to participation."
                )
                return False

            mv_consent_exempt = False
            for research_consent in self.research_consents:
                presented_before_cutoff = (research_consent.presentation_date is not None) and (
                    research_consent.presentation_date <= date(year=2025, month=6, day=15)
                )
                consents_to_research = ResearchConsent.consents_to_research([research_consent], date.today())
                if presented_before_cutoff and consents_to_research:
                    mv_consent_exempt = True

            if not mv_consent_exempt:
                log.warning(
                    "mvConsent not provided and researchConsent does not specify broad consent presented before 2025-06-15. Cannot confirm donor consented to participation."
                )

            return mv_consent_exempt

        return False

    @model_validator(mode="after")
    def ensure_index_has_dna_data(self):
        # index donors must have a known DNA library type submittable in a Prüfbericht
        pruefbericht_library_types = {"panel", "wes", "wgs", "wgs_lr"}
        donor_library_types = {datum.library_type for datum in self.lab_data}
        if self.relation == Relation.index_ and not (donor_library_types & pruefbericht_library_types):
            raise ValueError(
                "Index donor must have at least one lab datum with one of the following library types: "
                f"{', '.join(pruefbericht_library_types)}."
            )

        return self


def _lacks_root_provision_period(consent: ResearchConsent) -> bool:
    """
    Whether the scope is a Consent whose root provision is set but has no period.

    :param consent: The research consent to check.
    :returns: ``True`` if the root provision period is missing.
    """
    return (
        isinstance(consent.scope, Consent)
        and consent.scope.provision is not None
        and consent.scope.provision.period is None
    )


def _lacks_patient_reference_and_identifier(consent: ResearchConsent) -> bool:
    """
    Whether the scope is a Consent whose package requires a patient reference or identifier, and whose patient has
    neither.

    A consent declaring no schemaVersion, which metadata 1.3 permits, names no package, so nothing is required.

    :param consent: The research consent to check.
    :returns: ``True`` if the patient has neither.
    """
    return (
        isinstance(consent.scope, Consent)
        and consent.schema_version is not None
        and RESEARCH_CONSENT_PACKAGES[consent.schema_version].requires_patient_reference_or_identifier
        and consent.scope.patient.reference is None
        and consent.scope.patient.identifier is None
    )


class GrzSubmissionMetadata(StrictBaseModel):
    """
    General metadata schema for submissions to the GRZ
    """

    schema_: Annotated[str, Field(alias="$schema", pattern=SCHEMA_URL_PATTERN)]
    model_config = ConfigDict(json_schema_extra={"$schema": GenerateJsonSchema.schema_dialect})

    submission: Submission

    donors: list[Donor]
    """
    List of donors including the index patient.
    """

    @property
    def submission_id(self) -> str:
        """
        A deterministic metadata-derived submission identifier for long-term use within GRZs.

        Uses the first 8 characters of the SHA256 hash of the tanG to virtually prevent collisions.
        """
        if self.submission.tan_g == REDACTED_TAN:
            raise ValueError("Cannot compute submission ID from metadata with a redacted TAN.")

        return "_".join(
            (
                self.submission.submitter_id,
                self.submission.submission_date.isoformat(),
                hashlib.sha256(self.submission.tan_g.encode("utf-8")).hexdigest()[:8],
            )
        )

    def consents_to_research(self, date: date) -> bool:
        return all(donor.consents_to_research(date) for donor in self.donors)

    def explain_no_research_consent(self, date: date) -> str | None:
        """
        Why this submission gives no research consent at ``date``.

        The submission consents to research only if every donor does.
        So every donor without research consent is named, by its position and relation, such as
        ``donors[1] (father)``. The donorPseudonym is left out, because it can be a long hash.

        :param date: date the consent state is evaluated at.
        :returns: the reasons as one line, or ``None`` if every donor consents to research at ``date``.
        """
        reasons = [
            f"donors[{index}] ({donor.relation}): {reason}"
            for index, donor in enumerate(self.donors)
            if (reason := donor.explain_no_research_consent(date)) is not None
        ]
        return "; ".join(reasons) or None

    def create_redaction_patterns(self) -> list[tuple[str, str]]:
        """
        Create redaction patterns for tanG and localCaseId from this metadata.

        Returns patterns for sensitive information that should be redacted
        before archiving logs.

        :returns: List of (pattern, replacement) tuples for log redaction
        """
        patterns: list[tuple[str, str]] = []
        # only add tanG if it's not already redacted (all zeros)
        if self.submission.tan_g and self.submission.tan_g != REDACTED_TAN:
            patterns.append((self.submission.tan_g, "REDACTED_TAN_G"))
        if self.submission.local_case_id:
            patterns.append((self.submission.local_case_id, REDACTED_LOCAL_CASE_ID))
        return patterns

    def get_raw_dict(self) -> dict[str, Any]:
        """
        Return this metadata as the submitter sent it: keys and all.

        Uses the schema's aliases and includes only the keys the submitter actually set,
        so this is the parsed document reproduced, not a canonicalized re-serialization.

        :returns: The submitted metadata document as a dictionary.
        """
        return self.model_dump(mode="json", by_alias=True, exclude_unset=True)

    def to_redacted_dict(self) -> dict[str, Any]:
        """
        Create a redacted dictionary representation suitable for archiving.

        Redacts the fields listed in :func:`redact_metadata_dict`.

        :returns: Redacted metadata dictionary
        """
        return redact_metadata_dict(self.get_raw_dict())

    def restore_redacted_fields(self, *, tan_g: str | None, local_case_id: str | None) -> frozenset[str]:
        """Put authoritative values back into the fields redaction replaced, in place.

        The partial inverse of :meth:`to_redacted_dict`, for a caller that kept the
        submitter's values elsewhere: a metadata.json read back from an archive carries
        placeholders, not what was submitted.

        Redaction replaces a third field, the index donor's pseudonym, which this
        deliberately leaves alone. Nothing that keeps a copy of a submission stores anything
        but ``"index"`` for the index donor, so there is no authoritative value to restore
        it from.

        A field holding something other than a placeholder is left alone and stays
        authoritative, so an unredacted copy is never overwritten.

        :param tan_g: Value to restore ``tanG`` to, or ``None`` if unknown.
        :param local_case_id: Value to restore ``localCaseId`` to, or ``None`` if unknown.
        :returns: The names of the fields still redacted because no value was supplied.
        """
        unrestored = set()

        if self.submission.tan_g == REDACTED_TAN:
            if tan_g:
                self.submission.tan_g = tan_g
            else:
                unrestored.add("tan_g")

        if is_redacted_local_case_id(self.submission.local_case_id):
            if not is_redacted_local_case_id(local_case_id):
                self.submission.local_case_id = cast(str, local_case_id)
            else:
                unrestored.add("local_case_id")

        return frozenset(unrestored)

    @field_validator("donors", mode="after")
    @classmethod
    def ensure_single_index_patient(cls, value: list[Donor]) -> list[Donor]:
        num_index_patients = sum(donor.relation == Relation.index_ for donor in value)
        if num_index_patients == 0:
            raise ValueError("No index donor found! Exactly one index donor required.")
        elif num_index_patients > 1:
            raise ValueError("Multiple index donors found! Exactly one index donor required.")
        return value

    @property
    def index_donor(self) -> Donor:
        """The index patient of the submission."""
        # note: this is valid because the above field_validator ensures only one index patient
        return next(donor for donor in self.donors if donor.relation == Relation.index_)

    @field_validator("donors", mode="after")
    @classmethod
    def ensure_unique_donor_pseudonyms(cls, value: list[Donor]) -> list[Donor]:
        donor_pseudonyms = set()
        for donor in value:
            if donor.donor_pseudonym in donor_pseudonyms:
                raise ValueError(f"Encountered duplicate donor pseudonym: '{donor.donor_pseudonym}'")
            donor_pseudonyms.add(donor.donor_pseudonym)
        return value

    def get_schema_version(self) -> str:
        if match := re.fullmatch(SCHEMA_URL_PATTERN, self.schema_):
            schema_version = ".".join(match.groups(default="0"))
        else:
            raise ValueError("Schema URL should have matched pattern but didn't")
        return schema_version

    @model_validator(mode="after")
    def validate_research_consent_after_minor_version_3(self):  # noqa: C901, PLR0912
        if Version(self.get_schema_version()) >= Version("1.3"):
            for donor in self.donors:
                if len(donor.research_consents) < 1:
                    raise ValueError("Donors must have research consent as of metadata schema v1.3")
                for consent in donor.research_consents:
                    if consent.presentation_date is None:
                        raise ValueError("Research consents must have presentationDate as of metadata schema v1.3")
                    if consent.no_scope_justification is None and not consent.scope:
                        raise ValueError("Either a non-empty scope must be provided or a noScopeJustification")
                    if (consent.scope is not None) and (not isinstance(consent.scope, Consent)):
                        raise ValueError(
                            "scope must be a valid MII Broad Consent as of metadata v1.3: "
                            f"{_why_not_a_consent(consent.scope)}"
                        )
                    if _lacks_root_provision_period(consent):
                        raise ValueError("scope.provision.period is required as of metadata v1.3")
                    if _lacks_patient_reference_and_identifier(consent):
                        raise ValueError(
                            "scope.patient needs a reference or an identifier under researchConsent schemaVersion "
                            f"{consent.schema_version} as of metadata v1.3"
                        )
        else:
            for donor in self.donors:
                for consent in donor.research_consents:
                    if consent.schema_version is None:
                        raise ValueError("schemaVersion is required in researchConsent before metadata schema v1.3")
                    if _lacks_root_provision_period(consent):
                        log.warning(
                            "researchConsents[].scope.provision has no period, which the MII consent profile "
                            "requires. Before metadata schema v1.3 it is read as grz-pydantic-models 2.7.1 read it: "
                            "only the nested provision periods count."
                        )
                    if _lacks_patient_reference_and_identifier(consent):
                        log.warning(
                            "researchConsents[].scope.patient has neither a reference nor an identifier, which the MII "
                            f"consent IG of schemaVersion {consent.schema_version} requires. Before metadata schema v1.3 "
                            "it is accepted, as grz-pydantic-models 2.7.1 accepted it."
                        )
        return self

    @model_validator(mode="after")
    def ensure_supported_schema_version(self):
        schema_version = self.get_schema_version()
        if not is_supported_version(schema_version):
            raise ValueError(f"Unsupported metadata schema version: {schema_version}")
        return self

    @model_validator(mode="after")
    def validate_donor_count(self):
        """
        Check whether the submission has the required number of donors based on the study type.
        """
        study_type = self.submission.genomic_study_type

        match study_type:
            case GenomicStudyType.single:
                # Check if the submission has at least one donor
                if not self.donors:
                    raise ValueError("At least one donor is required for a single study.")
            case GenomicStudyType.duo:
                # Check if the submission has at least two donors
                if len(self.donors) < 2:
                    raise ValueError("At least two donors are required for a duo study.")
            case GenomicStudyType.trio:
                # Check if the submission has at least three donors
                if len(self.donors) < 3:
                    raise ValueError("At least three donors are required for a trio study.")

        return self

    @model_validator(mode="after")
    def ensure_all_donors_mv_consented_if_initial(self):
        all_donors_mv_consented = all(donor.consents_to_mv() for donor in self.donors)
        if (self.submission.submission_type == SubmissionType.initial) and not all_donors_mv_consented:
            raise ValueError("All donors must consent to model project participation for initial submissions.")
        return self

    @model_validator(mode="after")
    def ensure_index_has_correct_sequence_subtype(self):
        # index donors must have sequence subtype depending on genomic study subtype
        # TODO: Should "addition"-type submissions be skipped?

        match self.submission.genomic_study_subtype:
            case GenomicStudySubtype.tumor_only:
                required_sequencing_subtypes = {
                    SequenceSubtype.somatic,
                }
            case GenomicStudySubtype.tumor_germline:
                required_sequencing_subtypes = {
                    SequenceSubtype.somatic,
                    SequenceSubtype.germline,
                }
            case GenomicStudySubtype.germline_only:
                required_sequencing_subtypes = {
                    SequenceSubtype.germline,
                }
            case _:
                # unreachable code due to prior validation
                raise ValueError("Unknown genomic study subtype. This should never happen.")

        for donor in self.donors:
            if donor.relation != Relation.index_:
                # only validate index donor
                continue

            # get donor sequence subtypes
            donor_sequence_subtypes = {datum.sequence_subtype for datum in donor.lab_data}

            missing_subtypes = required_sequencing_subtypes - donor_sequence_subtypes

            if missing_subtypes:
                message = (
                    f"Index donor is missing sequence subtypes for submission type '{self.submission.genomic_study_subtype}': "
                    f"{', '.join(missing_subtypes)}, starting 04.12.2025."
                )
                # This check was published in grz-pydantic-models v2.5.0 (2025-12-04); submissions
                # predating that release were not subject to it, so only warn for them.
                if self.submission.submission_date >= date(2025, 12, 4):
                    raise ValueError(message)
                else:
                    log.warning(message)

            return self

    @model_validator(mode="after")
    def ensure_disease_type_rare_has_matching_library_types(self):
        if self.submission.disease_type == DiseaseType.rare:
            mandatory_index_types: set[LibraryType] = {LibraryType.wgs, LibraryType.wgs_lr}
            index_library_types = {datum.library_type for datum in self.index_donor.lab_data}

            if not (index_library_types & mandatory_index_types):
                message = (
                    f"For diseaseType '{DiseaseType.rare}', the index donor must have at least one lab datum with "
                    f"libraryType 'wgs' or 'wgs_lr', starting 01.06.2026."
                )
                if self.submission.submission_date >= date(2026, 6, 1):
                    raise ValueError(message)
                else:
                    log.warning(message)

        return self

    @model_validator(mode="after")
    def check_for_tumor_cell_count(self):
        """
        Check if oncology samples have tumor cell counts.
        """
        for donor in self.donors:
            pseudonym = donor.donor_pseudonym
            for lab_datum in donor.lab_data:
                if lab_datum.sequence_subtype == SequenceSubtype.somatic and lab_datum.tumor_cell_count is None:
                    raise ValueError(
                        f"Missing tumor cell count for donor '{pseudonym}', lab datum '{lab_datum.lab_data_name}'!"
                    )

        return self

    @model_validator(mode="after")
    def check_duplicate_lab_data_names(self):
        """
        Check if the submission contains lab data with the same name within one donor.
        """
        for donor in self.donors:
            pseudonym = donor.donor_pseudonym
            lab_data_names = set()
            for lab_datum in donor.lab_data:
                if lab_datum.lab_data_name in lab_data_names:
                    raise ValueError(f"Duplicate lab datum '{lab_datum.lab_data_name}' in donor '{pseudonym}'")
                else:
                    lab_data_names.add(lab_datum.lab_data_name)

        return self

    @model_validator(mode="after")
    def check_duplicate_file_checksums(self):
        checksums = set()
        for donor in self.donors:
            for lab_datum in donor.lab_data:
                if sequence_data := lab_datum.sequence_data:
                    for file in sequence_data.files:
                        checksum = file.file_checksum
                        if not checksum in checksums:
                            checksums.add(checksum)
                        else:
                            match file.file_type:
                                case FileType.fastq | FileType.bam:
                                    raise ValueError(
                                        f"Encountered duplicate file checksum '{checksum}' "
                                        f"in '{lab_datum.lab_data_name}' "
                                        f"in donor '{donor.donor_pseudonym}'. "
                                        "Duplicate sequencing files are not allowed."
                                    )
                                case FileType.vcf:
                                    log.warning(
                                        f"Encountered duplicate file checksum '{checksum}' "
                                        f"in '{lab_datum.lab_data_name}' "
                                        f"in donor '{donor.donor_pseudonym}'. "
                                        "This is highly unlikely, "
                                        "please ensure that the submission does not contain duplicate files."
                                    )
                                case FileType.bed:
                                    pass

        return self

    @model_validator(mode="after")
    def check_duplicate_file_paths(self):
        file_paths = set()
        for donor in self.donors:
            for lab_datum in donor.lab_data:
                if sequence_data := lab_datum.sequence_data:
                    for file in sequence_data.files:
                        file_path = file.file_path
                        if not file_path in file_paths:
                            file_paths.add(file_path)
                        else:
                            log.warning(
                                f"Encountered duplicate file path '{file_path}' "
                                f"in '{lab_datum.lab_data_name}' "
                                f"in donor '{donor.donor_pseudonym}'. "
                                "Are you sure you want to add the same file path "
                                "multiple times? "
                            )

        return self

    def determine_thresholds_for(
        self,
        donor: Donor,
        lab_datum: LabDatum,
    ) -> thresholds_model.Thresholds:
        """
        Determine the thresholds for a given donor and lab datum.

        :param donor: The donor for which to determine the thresholds.
        :param lab_datum: The lab datum for which to determine the thresholds.
        :raise MissingThresholdsException: If no thresholds are found for the given combination.
        :return: The thresholds for the given donor and lab datum.
        """
        threshold_definitions = _load_thresholds()

        genomic_study_subtype = self.submission.genomic_study_subtype
        is_oncomine_panel = "oncomine" in lab_datum.kit_name.lower()
        key = (genomic_study_subtype, lab_datum.library_type, lab_datum.sequence_subtype, is_oncomine_panel)

        thresholds = threshold_definitions.get(key)
        if thresholds is None:
            allowed_combinations_list = sorted(list(threshold_definitions.keys()))
            allowed_combinations = "\n".join([f"  - {combination}" for combination in allowed_combinations_list])
            names = (
                "submission.genomicStudySubtype",
                "labData.libraryType",
                "labData.sequenceSubtype",
                "isOncominePanel",
            )

            info = dict(zip(names, key, strict=True))

            raise MissingThresholdsException(
                f"No thresholds for the specified combination {info} found (donor {donor.donor_pseudonym})!\n"
                f"Valid combinations:\n{allowed_combinations}.\n"
                f"See https://www.bfarm.de/SharedDocs/Downloads/DE/Forschung/modellvorhaben-genomsequenzierung/Qs-durch-GRZ.pdf?__blob=publicationFile for more details.\n"
                f"Skipping threshold validation."
            )

        return thresholds

    def get_submission_size(self) -> int:
        submission_size: int = 0
        for donor in self.donors:
            for lab_datum in donor.lab_data:
                if sequence_data := lab_datum.sequence_data:
                    for datafile in sequence_data.files:
                        submission_size += datafile.file_size_in_bytes
        return submission_size

    def get_thresholds(self) -> dict[tuple[str, str], thresholds_model.Thresholds | None]:
        """
        Get the thresholds for all lab data in the submission.

        :return: A dictionary mapping (donor pseudonym, lab data name) to the thresholds,
                 or None if no thresholds are defined for this lab datum.
        """
        thresholds_dict = {}
        for donor in self.donors:
            for lab_datum in donor.lab_data:
                try:
                    thresholds = self.determine_thresholds_for(donor, lab_datum)
                except MissingThresholdsException:
                    # assign None if no thresholds are found
                    thresholds = None

                thresholds_dict[(donor.donor_pseudonym, lab_datum.lab_data_name)] = thresholds

        return thresholds_dict

    @model_validator(mode="after")
    def validate_thresholds(self):
        """
        Check if the submission meets the minimum mean coverage requirements.
        """
        for donor in self.donors:
            for lab_datum in donor.lab_data:
                try:
                    thresholds = self.determine_thresholds_for(donor, lab_datum)
                except MissingThresholdsException as e:
                    log.warning(str(e))
                    continue

                _check_thresholds(donor, lab_datum, thresholds)
        return self

    @model_validator(mode="after")
    def validate_reference_genome_compatibility(self):
        reference_genomes = {
            (donor.donor_pseudonym, lab_datum.lab_data_name): lab_datum.sequence_data.reference_genome
            for donor in self.donors
            for lab_datum in donor.lab_data
            if lab_datum.sequence_data is not None
        }
        unique_reference_genomes = set(reference_genomes.values())
        if len(unique_reference_genomes) > 1:
            raise ValueError(
                f"Incompatible reference genomes found: {unique_reference_genomes}.\n"
                f"Reference genomes must be consistent within a submission.\n"
                f"Reference genomes: {reference_genomes}"
            )

        return self

    @model_validator(mode="after")
    def ensure_no_scope_justification_is_not_technical_or_organizational(self):
        for donor in self.donors:
            for consent in donor.research_consents:
                if consent.no_scope_justification in {
                    ResearchConsentNoScopeJustification.LE_TECH,
                    ResearchConsentNoScopeJustification.LE_ORG,
                }:
                    message = f"Setting noScopeJustification to {consent.no_scope_justification} is no longer allowed starting 01.06.2026."
                    if self.submission.submission_date >= date(2026, 6, 1):
                        raise ValueError(message)
                    else:
                        log.warning(message)
        return self


def _check_thresholds(donor: Donor, lab_datum: LabDatum, thresholds: thresholds_model.Thresholds):  # noqa: C901
    def raise_if_index(message: str) -> None:
        if donor.relation == Relation.index_:
            raise ValueError(message)
        else:
            log.warning(message)

    if lab_datum.sequence_data is None:
        # Skip if no sequence data is present; warning issues in the validator `warn_empty_sequence_data` of `Donor`.
        return
    pseudonym = donor.donor_pseudonym
    lab_data_name = lab_datum.lab_data_name
    sequence_data = lab_datum.sequence_data

    mean_depth_of_coverage_t = thresholds.mean_depth_of_coverage
    mean_depth_of_coverage_v = sequence_data.mean_depth_of_coverage
    if mean_depth_of_coverage_t and mean_depth_of_coverage_v < mean_depth_of_coverage_t:
        raise_if_index(
            f"Mean depth of coverage for donor '{pseudonym}', lab datum '{lab_data_name}' "
            f"below threshold: {mean_depth_of_coverage_v} < {mean_depth_of_coverage_t}"
        )

    if percent_bases_above_quality_threshold_t := thresholds.percent_bases_above_quality_threshold:
        minimum_quality_t = percent_bases_above_quality_threshold_t.quality_threshold
        minimum_quality_v = sequence_data.percent_bases_above_quality_threshold.minimum_quality
        if minimum_quality_t and (minimum_quality_t != minimum_quality_v):
            # TODO also print out genomic study subtype because that determines thresholds, but is defined at submission level
            # this should error regardless of relation because it should match the official threshold
            raise ValueError(
                f"Expected minimumQuality '{minimum_quality_t}' for library type '{lab_datum.library_type}' "
                f"and sequence subtype '{lab_datum.sequence_subtype}'. Got '{minimum_quality_v}' instead."
            )
        percent_t = percent_bases_above_quality_threshold_t.percent_bases_above
        percent_v = sequence_data.percent_bases_above_quality_threshold.percent
        if percent_t and (percent_v < percent_t):
            raise_if_index(
                f"Percentage of bases above quality threshold are below threshold: {percent_v} < {percent_t}"
            )

    if t := thresholds.targeted_regions_above_min_coverage:
        min_coverage_t = t.min_coverage
        min_coverage_v = sequence_data.min_coverage

        fraction_above_t = t.fraction_above
        fraction_above_v = sequence_data.targeted_regions_above_min_coverage

        if min_coverage_t and min_coverage_v != min_coverage_t:
            # this should error regardless of relation because it should match the official threshold
            raise ValueError(
                f"Minimum coverage for donor '{pseudonym}', lab datum '{lab_data_name}' "
                f"not equal to expected threshold: {min_coverage_v} != {min_coverage_t}"
            )
        if fraction_above_t and fraction_above_v < fraction_above_t:
            raise_if_index(
                f"Fraction of targeted regions above minimum coverage for donor '{pseudonym}', "
                f"lab datum '{lab_data_name}' below threshold: "
                f"{fraction_above_v} < {fraction_above_t}"
            )


class MissingThresholdsException(ValueError):
    """Exception raised when no thresholds are found for a given combination."""

    pass


# Dictionary type for thresholds lookup:
# Keys are (GenomicStudySubtype, LibraryType, SequenceSubtype, is_oncomine_panel)
_ThresholdsDict = dict[
    tuple[GenomicStudySubtype, LibraryType, SequenceSubtype, bool],
    thresholds_model.Thresholds,
]


class _ThresholdEntry(StrictBaseModel):
    """Threshold configuration for a particular sequencing setup."""

    model_config = ConfigDict(populate_by_name=True)

    library_type: LibraryType = Field(alias="libraryType")
    sequence_subtype: SequenceSubtype = Field(alias="sequenceSubtype")
    genomic_study_subtype: GenomicStudySubtype = Field(alias="genomicStudySubtype")
    thresholds: thresholds_model.Thresholds


@cache
def _load_thresholds() -> _ThresholdsDict:
    threshold_definitions_json = json.load(
        files("grz_pydantic_models").joinpath("resources", "thresholds.json").open("r", encoding="utf-8")
    )
    try:
        threshold_definitions: list[_ThresholdEntry] = [
            _ThresholdEntry.model_validate(item) for item in threshold_definitions_json
        ]
    except ValidationError as err:
        raise RuntimeError("Invalid threshold definitions JSON") from err

    threshold_definitions_dict = {
        (d.genomic_study_subtype, d.library_type, d.sequence_subtype, False): d.thresholds
        for d in threshold_definitions
    }
    # add thresholds for oncomine panels
    for d in threshold_definitions:
        if d.library_type == LibraryType.panel:
            thresholds = d.thresholds.model_copy(deep=True)
            # we have different thresholds_model.percentBasesAboveQualityThreshold for oncomine panels:
            # percentage of bases ≥ Q20 should be at least 70%
            thresholds.percent_bases_above_quality_threshold = thresholds_model.PercentBasesAboveQualityThreshold(
                qualityThreshold=20,
                percentBasesAbove=70,
            )

            # add new entry for oncomine panels
            threshold_definitions_dict[(d.genomic_study_subtype, d.library_type, d.sequence_subtype, True)] = thresholds

    return threshold_definitions_dict

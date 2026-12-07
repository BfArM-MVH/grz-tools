"""Fetching the RKI pseudonym of a case from the Vertrauensstelle and recording it.

A Vorgangsnummer (a submission's ``tanG``) is redeemed only once at the VST, so this is meant to be
called from one fixed step of the processing workflow, not by hand. Errors are not handled here:
they propagate to the caller, which decides whether to go on with other submissions.
"""

import logging

import grz_common.exceptions as grzexc
from grz_common.models.base import get_secret_value
from grz_db.models.submission import SubmissionDb
from grz_pydantic_models.submission.metadata import REDACTED_TAN

from ..models.config import VstConfig, VstFileSignerConfig
from .client import VstClient
from .signing import CmsSigner, Signer, mock_signer

log = logging.getLogger(__name__)


def build_signer(config: VstConfig) -> Signer:
    """Make the signer *config* describes.

    :raises ConfigurationError: if the key or certificate cannot be used.
    """
    signer_config = config.signer
    if isinstance(signer_config, VstFileSignerConfig):
        try:
            return CmsSigner.from_files(
                signer_config.private_key_path,
                signer_config.certificate_path,
                passphrase=get_secret_value(signer_config.private_key_passphrase),
            )
        except (ValueError, TypeError) as e:
            raise grzexc.ConfigurationError(f"vst.signer: {e}") from e
    log.warning("Signing VST requests with a mock identity; only the RKI test server accepts it.")
    return mock_signer(signer_config.telematik_id)


def build_client(config: VstConfig, signer: Signer | None = None) -> VstClient:
    """Make a :class:`VstClient` from *config*, synchronising the clock when configured.

    :param config: The ``vst`` section of the grzctl configuration.
    :param signer: Signer to use instead of the configured one.
    """
    client = VstClient(
        config.base_url,
        signer or build_signer(config),
        result_path=config.result_path,
        timeout=config.timeout,
        verify=str(config.ca_bundle) if config.ca_bundle else True,
    )
    if config.sync_clock:
        client.sync_clock()
    return client


def fetch_psn(db: SubmissionDb, client: VstClient, submission_id: str) -> str:
    """Redeem the ``tanG`` of *submission_id* at the VST and store the pseudonym on its case.

    The local preconditions are checked before the call, so a Vorgangsnummer is not spent on a
    submission that cannot take the result. The pseudonym is logged before it is stored, so it
    survives a failing database write.

    :param db: The submission database.
    :param client: The VST client.
    :param submission_id: The submission whose ``tanG`` to redeem.
    :returns: The pseudonym, in its Base64 wire form.
    :raises ValueError: if the submission is unknown, not linked to a case, has no ``tanG`` or
        submitter ID, or its case already has a pseudonym. Nothing is sent then.
    :raises VstError: from :meth:`VstClient.fetch_pseudonym`.
    """
    submission = db.get_submission(submission_id)
    if submission is None:
        raise ValueError(f"submission {submission_id} is not in the database")
    case_id = submission.case_id
    if case_id is None:
        raise ValueError(f"submission {submission_id} is not linked to a case")
    case = db.get_case(case_id)
    if case is not None and case.psn is not None:
        raise ValueError(f"case {case_id} of submission {submission_id} already has a pseudonym")
    if submission.tan_g is None or submission.tan_g == REDACTED_TAN:
        raise ValueError(f"submission {submission_id} has no tanG")
    if submission.submitter_id is None:
        raise ValueError(f"submission {submission_id} has no submitter ID")

    fetched = client.fetch_pseudonym(submission.tan_g, submission.submitter_id)
    log.info("Fetched pseudonym %s for submission %s (case %s)", fetched.psn, submission_id, case_id)
    db.modify_case(case_id, "psn", fetched.psn)
    return fetched.psn

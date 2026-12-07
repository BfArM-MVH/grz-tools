from contextvars import ContextVar
from pathlib import Path
from typing import Annotated, Any, Literal

import grz_common.exceptions as grzexc
import yaml
from cryptography.hazmat.primitives.asymmetric.x25519 import X25519PrivateKey, X25519PublicKey
from grz_common.models.base import (
    Crypt4GHPublicKey,
    FilePath,
    IgnoringBaseModel,
    IgnoringBaseSettings,
    get_secret_value,
)
from grz_common.models.identifiers import IdentifiersModel
from grz_common.models.s3 import S3ConnectionBase, S3Options
from grz_common.utils.crypt import Crypt4GH
from pydantic import Field, PrivateAttr, SecretStr, model_validator
from pydantic.fields import FieldInfo
from pydantic_settings import PydanticBaseSettingsSource

from .db import DbModel
from .pruefbericht import PruefberichtModel

_config_ctx: ContextVar[dict[str, Any] | None] = ContextVar("_config_ctx", default=None)


def _check_key_fields(name: str, key: object | None, key_path: Path | None, *, required: bool) -> None:
    """Check that no more than one of the fields ``<name>`` and ``<name>_path`` is set, or with *required* exactly one.

    :param name: Name of the field with the inline key.
    :param key: Value of that field.
    :param key_path: Value of the field ``<name>_path``.
    :param required: Whether one of the two fields must be set.
    :raises ValueError: If both are set, or if neither is set although one is required.
    """
    if required and key is None and key_path is None:
        raise ValueError(f"Either {name} or {name}_path must be set.")
    if key is not None and key_path is not None:
        raise ValueError(f"Only one of {name} or {name}_path must be set.")


def _load_private_key(
    private_key: SecretStr | None,
    private_key_path: Path | None,
    passphrase: SecretStr | None,
    *,
    key_name: str,
) -> X25519PrivateKey:
    """Load a crypt4gh private key in memory, from its inline text or from its file.

    The passphrase is only asked for if the key is encrypted. It is the first of: *passphrase*,
    the ``C4GH_PASSPHRASE`` environment variable, and an interactive prompt.

    :param private_key: The private key, given inline.
    :param private_key_path: Path to the private key.
    :param passphrase: Passphrase of the private key.
    :param key_name: Names the inline key in the passphrase prompt and in errors, as in
        :meth:`Crypt4GH.load_private_key`. A key from *private_key_path* is named by its path instead.
    :returns: The private key.
    :raises ConfigurationError: If the key cannot be loaded.
    """
    if private_key is not None:
        return Crypt4GH.load_private_key(
            private_key.get_secret_value(), passphrase=get_secret_value(passphrase), key_name=key_name
        )
    if private_key_path is not None:
        return Crypt4GH.retrieve_private_key(private_key_path, passphrase=get_secret_value(passphrase))
    raise RuntimeError(f"Validation leaves no {key_name} without its inline text or its path.")


class InboxConfig(S3ConnectionBase):
    """
    Configuration for a specific inbox.
    Includes connection details and the private key needed to decrypt its contents.
    """

    bucket: Annotated[str | None, Field(default=None)] = None
    """S3 bucket name. Defaults to the inbox name key if not set."""

    private_key: SecretStr | None = None
    """The GRZ crypt4gh private key used to decrypt files from this inbox."""

    private_key_path: FilePath | None = None
    """Path to the GRZ crypt4gh private key used to decrypt files from this inbox."""

    private_key_passphrase: SecretStr | None = None
    """Passphrase to the GRZ private key used to decrypt files from this inbox."""

    @model_validator(mode="after")
    def validate_private_key(self) -> "InboxConfig":
        _check_key_fields("private_key", self.private_key, self.private_key_path, required=True)
        return self


class InboxTarget(IgnoringBaseModel):
    """
    Fully resolved source configuration.
    Encapsulates everything needed to read and decrypt from a specific inbox.
    """

    submitter_id: str
    """Submitter (LE) ID whose ``inbox_buckets`` hold this inbox."""

    inbox_name: str
    """Name of this inbox in the submitter's ``inbox_buckets``."""

    s3: S3Options
    """Fully resolved S3 options, including the bucket name."""

    private_key: SecretStr | None = None
    """The GRZ crypt4gh private key used to decrypt files from this inbox."""

    private_key_path: FilePath | None = None
    """Path to the GRZ crypt4gh private key used to decrypt files from this inbox."""

    private_key_passphrase: SecretStr | None = None
    """Passphrase to the GRZ private key used to decrypt files from this inbox."""

    @model_validator(mode="after")
    def validate_private_key(self) -> "InboxTarget":
        _check_key_fields("private_key", self.private_key, self.private_key_path, required=True)
        return self

    def load_private_key(self) -> X25519PrivateKey:
        """Load the private key of this inbox in memory, from its inline text or from its file.

        The passphrase prompt and errors name an inline key by its config location,
        ``leistungserbringer.<submitter_id>.inbox_buckets.<inbox_name>.private_key``.
        They name a key file by its path.

        :returns: The private key.
        :raises ConfigurationError: If the key cannot be loaded.
        """
        return _load_private_key(
            self.private_key,
            self.private_key_path,
            self.private_key_passphrase,
            key_name=f"leistungserbringer.{self.submitter_id}.inbox_buckets.{self.inbox_name}.private_key",
        )


class LeistungserbringerEntry(IgnoringBaseModel):
    """A single Leistungserbringer (submitter) with its inbox configurations."""

    alias: Annotated[str | None, Field(default=None)] = None
    """Human-friendly alias. Defaults to the LE id (dict key) if not set."""

    inbox_buckets: Annotated[dict[str, InboxConfig], Field(min_length=1)]
    """Mapping: InboxName -> InboxConfig."""


class ArchiveTarget(IgnoringBaseModel):
    """Encapsulates everything needed to write to a specific archive."""

    s3: S3Options
    """S3 connection details and bucket for this archive."""

    public_key: Crypt4GHPublicKey | None = None
    """The crypt4gh public key for re-encryption of files destined for this archive."""

    public_key_path: FilePath | None = None
    """Path to the crypt4gh public key for re-encryption of files destined for this archive."""

    private_key: SecretStr | None = None
    """The archive's crypt4gh private key (optional). Only ``grzctl decrypt --archive`` uses it."""

    private_key_path: FilePath | None = None
    """Path to the archive's crypt4gh private key (optional). Only ``grzctl decrypt --archive`` uses it."""

    private_key_passphrase: SecretStr | None = None
    """Passphrase to the archive's crypt4gh private key."""

    @model_validator(mode="after")
    def validate_public_key(self) -> "ArchiveTarget":
        _check_key_fields("public_key", self.public_key, self.public_key_path, required=True)
        return self

    @model_validator(mode="after")
    def validate_private_key(self) -> "ArchiveTarget":
        _check_key_fields("private_key", self.private_key, self.private_key_path, required=False)
        return self

    def load_public_key(self) -> X25519PublicKey:
        """Load the crypt4gh public key, from its inline text or from its file.

        :returns: The public key.
        :raises ConfigurationError: If the key cannot be loaded.
        """
        if self.public_key is not None:
            return Crypt4GH.load_public_key(self.public_key, key_name=f"of the archive with bucket {self.s3.bucket}")
        if self.public_key_path is not None:
            return Crypt4GH.retrieve_public_key(self.public_key_path)
        raise grzexc.ConfigurationError("Neither public_key nor public_key_path is set.")


class ArchivesConfig(IgnoringBaseModel):
    """Configuration for consented and non-consented archives."""

    consented: ArchiveTarget
    """Target definition for consented submissions."""

    non_consented: ArchiveTarget
    """Target definition for non-consented submissions."""

    @model_validator(mode="after")
    def check_buckets_are_unique(self) -> "ArchivesConfig":
        if self.consented.s3.bucket == self.non_consented.s3.bucket:
            raise ValueError("consented and non-consented buckets must be distinct.")
        return self

    def load_private_key(self, archive: Literal["consented", "non_consented"]) -> X25519PrivateKey:
        """Load the private key of an archive in memory, from its inline text or from its file.

        The passphrase prompt and errors name an inline key by its config location,
        ``archives.<archive>.private_key``. They name a key file by its path.

        :param archive: Name of the archive, as in this config.
        :returns: The private key.
        :raises ConfigurationError: If the archive has no private key, or the key cannot be loaded.
        """
        target = self.consented if archive == "consented" else self.non_consented
        if target.private_key is None and target.private_key_path is None:
            raise grzexc.ConfigurationError(
                f"Archive '{archive}' has no private key. "
                f"Pass --private-key-path, or set archives.{archive}.private_key_path."
            )
        return _load_private_key(
            target.private_key,
            target.private_key_path,
            target.private_key_passphrase,
            key_name=f"archives.{archive}.private_key",
        )


class VstFileSignerConfig(IgnoringBaseModel):
    """Sign VST requests with an EC private key and certificate held in files."""

    kind: Literal["file"]

    private_key_path: FilePath
    """PEM file with the private key."""

    private_key_passphrase: SecretStr | None = None
    """Passphrase of an encrypted private key."""

    certificate_path: FilePath
    """PEM or DER file with the certificate, carrying the Telematik-ID in its Admission extension."""


class VstMockSignerConfig(IgnoringBaseModel):
    """Sign VST requests with a fresh self-signed identity, as the RKI test server accepts.

    For the test server only, which has no TI connection; the production VST rejects it.
    """

    kind: Literal["mock"]

    telematik_id: str
    """Telematik-ID to put into the self-signed certificate, e.g. ``5-2-424242424``."""


class VstConfig(IgnoringBaseModel):
    """Connection to the pseudonym interface of the RKI Vertrauensstelle."""

    base_url: str
    """Scheme and host of the VST, e.g. ``https://vst-genom-test.rki.de``."""

    result_path: str = "/psn/api/v1/pseudonym/result"
    """Path of the pseudonym retrieval."""

    signer: Annotated[VstFileSignerConfig | VstMockSignerConfig, Field(discriminator="kind")]
    """How the data node signs its requests."""

    timeout: float = 30.0
    """Seconds to wait for an answer."""

    ca_bundle: FilePath | None = None
    """CA bundle to verify the VST's TLS certificate with, instead of the system one."""

    sync_clock: bool = False
    """Measure the VST's clock before signing, for hosts whose clock is more than 10 s off."""


class VstRecordingConfig(IgnoringBaseModel):
    """Bodies exchanged with the RKI test server, which the VST tests check the models and signatures against.

    They carry test Vorgangsnummern handed out by the RKI and the submitter ID of the run, so they are kept
    here rather than in the repository. Each body is the JSON as sent, with the field names of the wire.
    """

    telematik_id: str
    """Telematik-ID the recorded requests were signed with, e.g. ``5-2-424242424``."""

    migrate_request: dict[str, Any]
    """A migrate request that the test server accepted."""

    result_request: dict[str, Any]
    """A pseudonym result request that the test server accepted."""

    result_responses: list[dict[str, Any]]
    """Pseudonym results the test server answered with, signatures included."""


class VstServerFixturesConfig(IgnoringBaseModel):
    """Identities for live tests against the RKI test server, as its test handout lists them.

    The live tests report a fresh Vorgangsnummer as a Leistungserbringer and fetch its pseudonym as a
    data node, both with self-signed identities, which only the test server accepts.
    """

    base_url: str
    """Scheme and host of the test server."""

    le_telematik_id: str
    """Telematik-ID of the Leistungserbringer that reports the Vorgangsnummer."""

    submitter_id: str
    """TID of that Leistungserbringer."""

    data_node_telematik_id: str
    """Telematik-ID of the data node that fetches the pseudonym."""

    data_node_id: str
    """TID of that data node."""

    kvnr: str
    """KVNR from the test range."""

    an: str
    """Made-up Arbeitsnummer that names no real case."""


class FixturesConfig(IgnoringBaseModel):
    """Data that tests need but that must not be in the repository. Unused by the commands."""

    vst: VstRecordingConfig | None = None
    """A recorded exchange with the RKI test server."""

    vst_server: VstServerFixturesConfig | None = None
    """Identities for live tests against the RKI test server."""


class DictConfigSettingsSource(PydanticBaseSettingsSource):
    """A settings source that loads values from a dict (e.g. merged YAML config).

    This source has lower priority than env vars, so environment variables
    can override config file values.
    """

    def __init__(self, settings_cls: type, config_dict: dict[str, Any]):
        super().__init__(settings_cls)
        self.config_dict = config_dict

    def get_field_value(self, field: FieldInfo, field_name: str) -> tuple[Any, str, bool]:
        field_value = self.config_dict.get(field_name)
        return field_value, field_name, False

    def __call__(self) -> dict[str, Any]:
        d: dict[str, Any] = {}
        for field_name, field in self.settings_cls.model_fields.items():
            field_value, field_key, _value_is_complex = self.get_field_value(field, field_name)
            if field_value is not None:
                d[field_key] = field_value
        return d


class GrzctlConfig(IgnoringBaseSettings):
    """Unified configuration for all grzctl commands."""

    leistungserbringer: Annotated[dict[str, LeistungserbringerEntry], Field(min_length=1)]
    """Mapping: LE-Id -> LeistungserbringerEntry."""

    _le_by_id: dict[str, LeistungserbringerEntry] = PrivateAttr(default_factory=dict)
    _le_by_alias: dict[str, LeistungserbringerEntry] = PrivateAttr(default_factory=dict)

    archives: ArchivesConfig
    """Configuration for consented and non-consented archives."""

    db: DbModel
    """Database configuration for submission tracking."""

    pruefbericht: PruefberichtModel
    """Configuration for Prüfbericht submission."""

    identifiers: IdentifiersModel
    """Identifiers for the GRZ and LE."""

    vst: VstConfig | None = None
    """Connection to the RKI Vertrauensstelle, for fetching pseudonyms. Optional."""

    test_fixtures: FixturesConfig | None = None
    """Data for the tests that must not be in the repository. Optional."""

    @model_validator(mode="after")
    def build_le_lookups(self) -> "GrzctlConfig":
        for le_id, entry in self.leistungserbringer.items():
            if entry.alias is None:
                entry.alias = le_id
            if le_id in self._le_by_id:
                raise ValueError(f"Duplicate LE id: '{le_id}'")
            if entry.alias in self._le_by_alias:
                raise ValueError(f"Duplicate LE alias: '{entry.alias}'")
            self._le_by_id[le_id] = entry
            self._le_by_alias[entry.alias] = entry
        return self

    @staticmethod
    def _describe_le(le_id: str, entry: LeistungserbringerEntry) -> str:
        """Return a human-readable description with both id and alias."""
        if entry.alias == le_id:
            return f"'{le_id}'"
        return f"'{le_id}' (alias '{entry.alias}')"

    @classmethod
    def settings_customise_sources(
        cls,
        settings_cls: type,
        init_settings: PydanticBaseSettingsSource,
        env_settings: PydanticBaseSettingsSource,
        dotenv_settings: PydanticBaseSettingsSource,
        file_secret_settings: PydanticBaseSettingsSource,
    ) -> tuple[PydanticBaseSettingsSource, ...]:
        config_dict = _config_ctx.get()
        if config_dict is not None:
            return (
                init_settings,
                env_settings,
                DictConfigSettingsSource(settings_cls, config_dict),
                dotenv_settings,
                file_secret_settings,
            )
        return (init_settings, env_settings, dotenv_settings, file_secret_settings)

    @classmethod
    def from_path(cls, path: str | Path) -> "GrzctlConfig":  # type: ignore[override]
        """Load config from a single YAML file, letting env vars override file values."""
        with open(path) as fd:
            config_dict = yaml.safe_load(fd)
        return cls.from_configuration(config_dict)

    @classmethod
    def from_configuration(cls, configuration: dict[str, Any]) -> "GrzctlConfig":
        """Load config from a dict, letting env vars override dict values."""
        token = _config_ctx.set(configuration)
        try:
            return cls()
        finally:
            _config_ctx.reset(token)

    def inbox_target(self, submitter_id: str, inbox_name: str) -> InboxTarget:
        """Retrieve a specific inbox target by exact submitter (LE) ID and inbox name.

        No auto-guessing, fallback, or alias lookup.

        :param submitter_id: Submitter (LE) ID, the key in ``leistungserbringer``.
        :param inbox_name: Inbox name, the key in the submitter's ``inbox_buckets``.
        :returns: The inbox target.
        :raises ConfigurationError: If the config lacks the submitter, or the submitter lacks the inbox.
        """
        entry = self._le_by_id.get(submitter_id)
        if entry is None:
            available = ", ".join(self._describe_le(le_id, e) for le_id, e in self.leistungserbringer.items())
            raise grzexc.ConfigurationError(f"Submitter '{submitter_id}' not found. Available: {available}")

        if inbox_name not in entry.inbox_buckets:
            available = ", ".join(entry.inbox_buckets.keys())
            raise grzexc.ConfigurationError(
                f"Inbox '{inbox_name}' not configured for submitter {self._describe_le(submitter_id, entry)}. "
                f"Available: {available}"
            )

        inbox_cfg = entry.inbox_buckets[inbox_name]
        bucket = inbox_cfg.bucket or inbox_name
        return InboxTarget(
            submitter_id=submitter_id,
            inbox_name=inbox_name,
            s3=S3Options(bucket=bucket, **inbox_cfg.model_dump(exclude={"bucket"})),
            **inbox_cfg.model_dump(include={"private_key", "private_key_path", "private_key_passphrase"}),
        )

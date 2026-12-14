import importlib.resources
import json
import logging
from datetime import datetime
from typing import Any, Self

import grz_common.exceptions as grzexc
from botocore.exceptions import ClientError
from grz_pydantic_models.common import as_aware_datetime
from packaging.version import Version
from pydantic import BaseModel, Field, ValidationError, field_validator, model_validator
from pydantic_core import core_schema

from ..transfer import init_s3_client, s3_errors
from .s3 import S3Options

logger = logging.getLogger(__name__)

BUNDLED_VERSION_FILE_PACKAGE = "grz_common.version_file"

VERSION_FILE_KEY = "version.json"
"""Canonical name of the version-compatibility policy, both as the bundled package
resource filename and as the object key it is published under in an inbox bucket."""


class PydanticVersion(Version):
    """Wrapper around packaging.Version that Pydantic can serialize."""

    @classmethod
    def __get_pydantic_core_schema__(cls, source_type: Any, handler):
        """Define how Pydantic should validate and serialize Version objects."""

        def validate_version(value: Any) -> Version:
            """Convert input to Version object."""
            if isinstance(value, Version):
                return value
            return Version(str(value))

        def serialize_version(value: Version) -> str:
            """Convert Version to string for serialization."""
            return str(value)

        python_schema = core_schema.with_info_plain_validator_function(lambda v, _: validate_version(v))

        return core_schema.json_or_python_schema(
            json_schema=core_schema.str_schema(),
            python_schema=python_schema,
            serialization=core_schema.plain_serializer_function_ser_schema(
                serialize_version,
                return_schema=core_schema.str_schema(),
            ),
        )


class VersionInfo(BaseModel):
    """Version constraint definition for a specific enforcement window."""

    minimal_version: PydanticVersion = Field(..., description="Minimum supported version")
    enforced_from: datetime = Field(..., description="Datetime after which minimal_version becomes compulsory")
    recommended_version: PydanticVersion | None = Field(None, description="Recommended version")
    max_version: PydanticVersion | None = Field(None, description="Highest version tested")

    @field_validator("enforced_from", mode="before")
    @classmethod
    def parse_datetime(cls, v):
        # Naive values, whether constructed programmatically (e.g. in tests) or parsed from a string
        # without an offset (e.g. "2026-03-01T00:00:00"), are treated as UTC so that comparisons
        # against datetime.now(UTC) stay unambiguous across environments.
        return as_aware_datetime(v if isinstance(v, datetime) else datetime.fromisoformat(str(v)))

    @model_validator(mode="after")
    def check_version_order(self):
        if self.recommended_version is not None and self.recommended_version < self.minimal_version:
            raise ValueError("recommended_version must be >= minimal_version")

        if (
            self.max_version is not None
            and self.recommended_version is not None
            and self.max_version < self.recommended_version
        ):
            raise ValueError("max_version must be >= recommended_version")

        return self


class VersionFile(BaseModel):
    """Version policy definition retrieved from S3."""

    schema_version: int = Field(1, description="Version of this schema")

    # List allows staged future policies (empty list disables version checking)
    grzcli_version: list[VersionInfo] = Field(default_factory=list, description="List of version policies for grz-cli")
    metadata_version: list[VersionInfo] = Field(
        default_factory=list, description="List of version policies for metadata schema"
    )

    @classmethod
    def from_s3(cls, s3_options: S3Options, version_file_key: str) -> Self:
        """Download and validate the version file from S3.

        :param s3_options: Configuration options used to access S3.
        :param version_file_key: Object key of the version file in S3.
        :returns: The validated version file.
        :raises VersionFileNotFoundError: If the version file does not exist in S3.
        :raises VersionFileValidationError: If the version file contents are invalid.
        :raises ConfigurationError: If only a faulty setup causes the error of the S3 client, see :func:`s3_errors`.
        :raises DownloadError: For any other error of the S3 client.
        """
        location = f"s3://{s3_options.bucket}/{version_file_key}"
        with s3_errors(f"Reading {location}", grzexc.DownloadError):
            try:
                s3_client = init_s3_client(s3_options)
                logger.debug(f"Fetching version file: {location}")
                with s3_client.get_object(Bucket=s3_options.bucket, Key=version_file_key)["Body"] as body:
                    raw = body.read()
            except ClientError as e:
                if e.response["Error"]["Code"] != "NoSuchKey":
                    raise
                raise grzexc.VersionFileNotFoundError(
                    f"Version file not found at {location}. The GDC must publish it with `grzctl inbox push-version`."
                ) from e

        try:
            version_file = cls(**json.loads(raw.decode("utf-8").strip()))
        except (ValidationError, ValueError) as e:  # a JSONDecodeError and a UnicodeDecodeError are ValueErrors
            raise grzexc.VersionFileValidationError(f"Invalid version file format or content: {e}") from e

        logger.info("Version file retrieved and validated successfully.")
        return version_file

    @classmethod
    def read_bundled_text(cls) -> str:
        """Return the raw JSON text of the canonical version.json policy bundled with grz-common.

        Shipped as package data (rather than fetched over the network) so the policy a given
        grz-common release publishes always matches the schema that release understands.

        :raises VersionFileValidationError: If the bundled version file is invalid.
        """
        content = (
            importlib.resources.files(BUNDLED_VERSION_FILE_PACKAGE)
            .joinpath(VERSION_FILE_KEY)
            .read_text(encoding="utf-8")
        )
        try:
            # Validate only - the parsed model is discarded. The exact bundled bytes are
            # returned as-is, rather than cls(**data).model_dump_json(), so what gets
            # published to S3 always matches what's actually committed and reviewed here.
            cls.model_validate_json(content)
        except ValidationError as e:
            msg = f"Invalid bundled version file: {e}"
            logger.error(msg, exc_info=e)
            raise grzexc.VersionFileValidationError(msg) from e
        return content

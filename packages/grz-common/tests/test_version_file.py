"""Reading the version policy from the inbox: a failure is an expected one, reported in a single line."""

import logging
from unittest.mock import patch

import boto3
import grz_common.exceptions as grzexc
import pytest
from botocore.exceptions import ClientError, EndpointConnectionError
from grz_common.models.s3 import S3Options
from grz_common.models.version import VERSION_FILE_KEY, VersionFile
from grz_common.utils.version_check import check_metadata_version_and_exit_if_needed
from moto import mock_aws

BUCKET = "inbox"


@pytest.fixture
def s3_options() -> S3Options:
    # the client is patched in, so the connection settings are never used
    return S3Options.model_construct(bucket=BUCKET)


@pytest.fixture
def inbox(s3_options):
    """An empty inbox bucket, and the S3 client that ``VersionFile.from_s3`` reads it with."""
    with mock_aws():
        client = boto3.client("s3", region_name="us-east-1", aws_access_key_id="k", aws_secret_access_key="s")
        client.create_bucket(Bucket=BUCKET)
        with patch("grz_common.models.version.init_s3_client", return_value=client):
            yield client


def test_a_missing_version_file_is_a_grz_error_with_a_single_line_message(inbox, s3_options, caplog):
    """The message says what to do. It is the only report, so the CLI prints it once, without a traceback."""
    with caplog.at_level(logging.DEBUG), pytest.raises(grzexc.VersionFileNotFoundError) as excinfo:
        VersionFile.from_s3(s3_options, VERSION_FILE_KEY)

    assert isinstance(excinfo.value, grzexc.GrzError)
    message = str(excinfo.value)
    assert "\n" not in message
    assert f"s3://{BUCKET}/{VERSION_FILE_KEY}" in message
    assert "grzctl inbox push-version" in message
    assert [r for r in caplog.records if r.levelno >= logging.WARNING] == []


class _FailingClient:
    def __init__(self, error: Exception):
        self.error = error

    def get_object(self, **_kwargs):
        raise self.error


def _client_error(code: str) -> ClientError:
    return ClientError({"Error": {"Code": code, "Message": code}}, "GetObject")


@pytest.mark.parametrize(
    ("error", "expected"),
    [
        (_client_error("InvalidAccessKeyId"), grzexc.ConfigurationError),
        (_client_error("NoSuchBucket"), grzexc.ConfigurationError),
        # S3 also answers AccessDenied for a missing object if the credentials may not list the bucket
        (_client_error("AccessDenied"), grzexc.DownloadError),
        (_client_error("InternalError"), grzexc.DownloadError),
        (EndpointConnectionError(endpoint_url="https://example.invalid"), grzexc.DownloadError),
    ],
)
def test_a_failed_read_is_the_failure_of_the_s3_client_not_a_missing_version_file(s3_options, caplog, error, expected):
    """Only NoSuchKey means that the file is missing. Any other S3 error is classified as elsewhere."""
    with (
        patch("grz_common.models.version.init_s3_client", return_value=_FailingClient(error)),
        caplog.at_level(logging.DEBUG),
        pytest.raises(grzexc.GrzError) as excinfo,
    ):
        VersionFile.from_s3(s3_options, VERSION_FILE_KEY)

    assert isinstance(excinfo.value, expected)
    assert not isinstance(excinfo.value, grzexc.VersionFileError)
    assert f"s3://{BUCKET}/{VERSION_FILE_KEY}" in str(excinfo.value)
    assert "\n" not in str(excinfo.value)
    assert [r for r in caplog.records if r.levelno >= logging.WARNING] == []


def test_an_invalid_version_file_is_a_grz_error_that_logs_nothing_itself(inbox, s3_options, caplog):
    inbox.put_object(Bucket=BUCKET, Key=VERSION_FILE_KEY, Body=b"not json")

    with caplog.at_level(logging.DEBUG), pytest.raises(grzexc.VersionFileValidationError) as excinfo:
        VersionFile.from_s3(s3_options, VERSION_FILE_KEY)

    assert isinstance(excinfo.value, grzexc.GrzError)
    assert "Invalid version file" in str(excinfo.value)
    assert [r for r in caplog.records if r.levelno >= logging.WARNING] == []


def test_a_version_file_without_a_policy_does_not_stop_the_check(inbox, s3_options):
    """What is skipped is an empty policy, not a missing file."""
    inbox.put_object(Bucket=BUCKET, Key=VERSION_FILE_KEY, Body=b'{"schema_version": 1}')

    check_metadata_version_and_exit_if_needed(s3_options, "1.3.0")

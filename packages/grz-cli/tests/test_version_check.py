"""``grz-cli upload`` and ``submit`` need the version policy in the inbox: without it they stop with one line."""

import logging
import sys
from pathlib import Path
from unittest.mock import patch

import pytest
from botocore.exceptions import ClientError
from grz_cli.cli import main
from grz_common.models.version import VERSION_FILE_KEY


class _InboxWithoutVersionFile:
    def get_object(self, **_kwargs):
        raise ClientError({"Error": {"Code": "NoSuchKey", "Message": "missing"}}, "GetObject")


@pytest.mark.parametrize("command", ["upload", "submit"])
def test_a_missing_version_file_stops_with_a_short_error(
    command: str,
    s3_config_path: Path,
    submission_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
) -> None:
    """The error names the file, says who publishes it and how, and has no traceback."""
    monkeypatch.setattr(
        sys,
        "argv",
        ["grz-cli", command, "--submission-dir", str(submission_dir), "--config-file", str(s3_config_path)],
    )

    with (
        patch("grz_common.models.version.init_s3_client", return_value=_InboxWithoutVersionFile()),
        caplog.at_level(logging.INFO),
        pytest.raises(SystemExit) as excinfo,
    ):
        main()

    assert excinfo.value.code == 1
    errors = [r for r in caplog.records if r.levelno >= logging.ERROR]
    assert len(errors) == 1, [r.getMessage() for r in errors]
    (error,) = errors
    message = error.getMessage()
    assert "\n" not in message
    assert f"s3://test-bucket/{VERSION_FILE_KEY}" in message
    assert "grzctl inbox push-version" in message
    assert error.exc_info is None, "no traceback"

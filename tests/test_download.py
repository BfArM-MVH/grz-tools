"""Tests for the download module"""

import io
import ssl
import threading
import time
from concurrent.futures import wait
from pathlib import Path
from unittest.mock import MagicMock

import botocore.client
import grz_common.exceptions as grzexc
import pytest
from botocore.exceptions import EndpointConnectionError
from botocore.response import StreamingBody
from grz_common.progress.progress_logging import FileProgressLogger
from grz_common.progress.states import DownloadState
from grz_common.utils.checksums import calculate_sha256
from grz_common.workers.download import S3BotoDownloadWorker
from grz_common.workers.submission import EncryptedSubmission
from grz_common.workers.worker import Worker
from urllib3.response import HTTPResponse


class _BreakingBody(io.RawIOBase):
    """An S3 response body that hands out one chunk and then breaks, like a dropped connection."""

    def __init__(self, first_chunk: bytes, error: Exception | None = None):
        super().__init__()
        self._first_chunk = first_chunk
        self._error = error or ConnectionError("connection reset by peer")

    def readable(self) -> bool:
        return True

    def read(self, size: int | None = -1) -> bytes:
        if not self._first_chunk:
            raise self._error
        chunk = self._first_chunk
        self._first_chunk = b""
        return chunk


class _WatchedBody(io.RawIOBase):
    """An S3 response body that calls ``on_read`` before each read of *body*."""

    def __init__(self, body, on_read):
        super().__init__()
        self._body = body
        self._on_read = on_read

    def readable(self) -> bool:
        return True

    def read(self, size: int | None = -1) -> bytes:
        self._on_read()
        return self._body.read(size)


@pytest.fixture(scope="module")
def temp_log_dir(tmpdir_factory: pytest.TempdirFactory):
    """Create temporary log folder for this pytest module"""
    datadir = tmpdir_factory.mktemp("logs")
    return datadir


@pytest.fixture
def temp_download_log_file_path(temp_log_dir) -> Path:
    log_file = Path(temp_log_dir) / "progress_download.cjson"
    return log_file


def upload_file(remote_bucket, local_file_path, s3_key):
    """Upload file to the remote S3 bucket with the specified key."""
    remote_bucket.upload_file(local_file_path, s3_key)


def test_boto_download(
    s3_config_model,
    remote_bucket,
    temp_small_file_path,
    temp_small_file_sha256sum,
    temp_fastq_file_path,
    temp_fastq_file_sha256sum,
    temp_download_log_file_path,
    tmpdir_factory,
):
    # Prepare directories
    submission_id = "submission123"  # Use the same submission ID as in the download method

    files_dir = Path(tmpdir_factory.mktemp(submission_id))

    # Upload metadata and file using the correct submission ID
    upload_file(remote_bucket, temp_fastq_file_path, f"{submission_id}/large_test_file.fastq")
    upload_file(remote_bucket, temp_small_file_path, f"{submission_id}/small_test_file.txt")

    # Create a mock S3 bucket
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=temp_download_log_file_path,
    )

    mock_meta = MagicMock()

    # Execute download
    local_file_path = files_dir / "large_test_file.fastq"
    mock_meta.file_size_in_bytes = 1000
    s3_object_id = f"{submission_id}/large_test_file.fastq"
    download_worker._download_with_progress(str(local_file_path), s3_object_id, mock_meta)

    local_file_path = files_dir / "small_test_file.txt"
    mock_meta.file_size_in_bytes = 100
    s3_object_id = f"{submission_id}/small_test_file.txt"
    download_worker._download_with_progress(str(local_file_path), s3_object_id, mock_meta)

    # Assert that the files have been downloaded correctly
    assert (files_dir / "large_test_file.fastq").exists(), "Fastq file was not downloaded."
    assert (files_dir / "small_test_file.txt").exists(), "Text file was not downloaded."

    # Further assertions can be made here as necessary
    assert calculate_sha256(files_dir / "large_test_file.fastq") == temp_fastq_file_sha256sum, "Fastq SHA256 mismatch."
    assert calculate_sha256(files_dir / "small_test_file.txt") == temp_small_file_sha256sum, (
        "Text file SHA256 mismatch."
    )


def test_download_file_leaves_no_file_behind_for_a_missing_key(
    s3_config_model,
    remote_bucket,
    encrypted_submission,
    tmp_path,
):
    """A key that is not in the bucket leaves no local file behind."""
    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    file_path, file_metadata = next(iter(encrypted_submission.encrypted_files.items()))
    local_file_path = tmp_path / "files" / file_path.name

    with pytest.raises(grzexc.MissingSubmissionFileError):
        download_worker.download_file(
            local_file_path,
            f"{encrypted_submission.submission_id}/files/missing.c4gh",
            progress_logger,
            file_metadata,
            encrypted_submission.submission_id,
        )

    assert not local_file_path.exists(), "a failed download should leave no local file behind"


def test_download_file_leaves_no_partial_file_when_the_stream_breaks(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """A download that breaks part way through leaves no partial file behind."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call

    def break_the_body(self, operation_name, kwargs):
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            # the first body breaks after one chunk, and every resumed one at once
            response["Body"] = _BreakingBody(b"" if "Range" in kwargs else b"encrypted ")
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", break_the_body)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    with pytest.raises(grzexc.NetworkError):
        download_worker.download_file(
            local_file_path,
            f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
            progress_logger,
            file_metadata,
            submission.submission_id,
        )

    assert not local_file_path.exists(), "a broken download should leave no partial file behind"
    assert not any(local_file_path.parent.iterdir()), "nor a temporary file"


def test_download_file_writes_the_final_path_only_when_complete(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """A download killed part way through, such as by SIGKILL, leaves no truncated file at the final path."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))
    original_call = botocore.client.BaseClient._make_api_call
    final_path_seen = []

    def watch_the_final_path(self, operation_name, kwargs):
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            response["Body"] = _WatchedBody(response["Body"], lambda: final_path_seen.append(local_file_path.exists()))
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", watch_the_final_path)
    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(s3_options=s3_config_model.s3, status_file_path=download_log_path)

    download_worker.download_file(
        local_file_path,
        f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
        FileProgressLogger[DownloadState](download_log_path),
        file_metadata,
        submission.submission_id,
    )

    assert final_path_seen, "the body should have been read"
    assert not any(final_path_seen), "the final path should stay empty while the download runs"
    assert list(local_file_path.parent.iterdir()) == [local_file_path], "no temporary file should stay behind"
    assert local_file_path.read_bytes() == b"encrypted payload"


def test_download_skips_file_already_downloaded_for_same_submission(
    s3_config_model,
    remote_bucket,
    temp_download_log_file_path,
    encrypted_submission,
    mocker,
):
    """Files with download_successful=True and matching submission_id should be skipped."""
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=temp_download_log_file_path,
    )

    progress_logger = FileProgressLogger[DownloadState](temp_download_log_file_path)
    for file_path, file_metadata in encrypted_submission.encrypted_files.items():
        progress_logger.set_state(
            file_path,
            file_metadata,
            state=DownloadState(download_successful=True, submission_id=encrypted_submission.submission_id),
        )

    download_spy = mocker.spy(download_worker, "download_file")
    download_worker.download(encrypted_submission.submission_id, encrypted_submission)

    assert download_spy.call_count == 0, (
        f"Expected all files to be skipped, but {download_spy.call_count} were downloaded"
    )


def test_download_redownloads_file_with_different_submission_id(
    s3_config_model,
    remote_bucket,
    temp_download_log_file_path,
    encrypted_submission,
    mocker,
):
    """Files logged as download_successful=True for a different submission_id must be re-downloaded."""
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=temp_download_log_file_path,
    )

    progress_logger = FileProgressLogger[DownloadState](temp_download_log_file_path)
    for file_path, file_metadata in encrypted_submission.encrypted_files.items():
        progress_logger.set_state(
            file_path,
            file_metadata,
            state=DownloadState(download_successful=True, submission_id="different-submission-id-9999"),
        )

    mock_download = mocker.patch.object(download_worker, "download_file")
    download_worker.download(encrypted_submission.submission_id, encrypted_submission)

    expected = len(encrypted_submission.encrypted_files)
    assert mock_download.call_count == expected, (
        f"Expected {expected} files to be re-downloaded for a different submission_id, "
        f"but only {mock_download.call_count} were downloaded"
    )


def test_download_redownloads_file_after_failed_download(
    s3_config_model,
    remote_bucket,
    temp_download_log_file_path,
    encrypted_submission,
    mocker,
):
    """Files logged as download_successful=False must be retried even with matching submission_id."""
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=temp_download_log_file_path,
    )

    progress_logger = FileProgressLogger[DownloadState](temp_download_log_file_path)
    for file_path, file_metadata in encrypted_submission.encrypted_files.items():
        progress_logger.set_state(
            file_path,
            file_metadata,
            state=DownloadState(download_successful=False, submission_id=encrypted_submission.submission_id),
        )

    mock_download = mocker.patch.object(download_worker, "download_file")
    download_worker.download(encrypted_submission.submission_id, encrypted_submission)

    expected = len(encrypted_submission.encrypted_files)
    assert mock_download.call_count == expected, (
        f"Expected {expected} failed files to be retried, but only {mock_download.call_count} were downloaded"
    )


def test_worker_download_checks_metadata_version_before_files(
    s3_config_model,
    remote_bucket,
    encrypted_submission,
    tmp_path,
):
    """A failing metadata version check aborts before encrypted files are downloaded."""
    metadata_path, metadata_key = encrypted_submission.get_metadata_file_path_and_object_id()
    upload_file(remote_bucket, metadata_path, metadata_key)
    for local_file_path, s3_key in encrypted_submission.get_encrypted_files_and_object_id().items():
        upload_file(remote_bucket, local_file_path, s3_key)

    worker = Worker(
        metadata_dir=tmp_path / "metadata",
        files_dir=tmp_path / "files",
        log_dir=tmp_path / "logs",
        encrypted_files_dir=tmp_path / "encrypted_files",
    )

    checked_versions = []

    def fail_metadata_version_check(metadata_schema_version: str) -> None:
        checked_versions.append(metadata_schema_version)
        raise SystemExit(1)

    with pytest.raises(SystemExit):
        worker.download(
            s3_config_model.s3,
            encrypted_submission.submission_id,
            metadata_version_check=fail_metadata_version_check,
        )

    assert checked_versions == [encrypted_submission.metadata.content.get_schema_version()]
    assert (tmp_path / "metadata" / "metadata.json").exists()
    assert not list((tmp_path / "encrypted_files").rglob("*.c4gh"))


def test_worker_download_runs_on_metadata_before_files(
    s3_config_model,
    remote_bucket,
    encrypted_submission,
    tmp_path,
):
    """The metadata check sees the parsed metadata, and the files are downloaded after it passed."""
    metadata_path, metadata_key = encrypted_submission.get_metadata_file_path_and_object_id()
    upload_file(remote_bucket, metadata_path, metadata_key)
    for local_file_path, s3_key in encrypted_submission.get_encrypted_files_and_object_id().items():
        upload_file(remote_bucket, local_file_path, s3_key)

    worker = Worker(
        metadata_dir=tmp_path / "metadata",
        files_dir=tmp_path / "files",
        log_dir=tmp_path / "logs",
        encrypted_files_dir=tmp_path / "encrypted_files",
    )

    checked = []

    def on_metadata(metadata) -> None:
        checked.append(metadata.submission_id)
        assert not list((tmp_path / "encrypted_files").rglob("*.c4gh")), "files were downloaded before the check"

    worker.download(s3_config_model.s3, encrypted_submission.submission_id, on_metadata=on_metadata)

    assert checked == [encrypted_submission.metadata.content.submission_id]
    assert list((tmp_path / "encrypted_files").rglob("*.c4gh"))


def test_worker_download_aborts_before_files_when_the_on_metadata_fails(
    s3_config_model,
    remote_bucket,
    encrypted_submission,
    tmp_path,
):
    """An exception of the metadata check ends the download with the metadata in place and no file transferred."""
    metadata_path, metadata_key = encrypted_submission.get_metadata_file_path_and_object_id()
    upload_file(remote_bucket, metadata_path, metadata_key)
    for local_file_path, s3_key in encrypted_submission.get_encrypted_files_and_object_id().items():
        upload_file(remote_bucket, local_file_path, s3_key)

    worker = Worker(
        metadata_dir=tmp_path / "metadata",
        files_dir=tmp_path / "files",
        log_dir=tmp_path / "logs",
        encrypted_files_dir=tmp_path / "encrypted_files",
    )

    class Rejected(Exception):
        pass

    def reject(metadata) -> None:
        raise Rejected

    with pytest.raises(Rejected):
        worker.download(s3_config_model.s3, encrypted_submission.submission_id, on_metadata=reject)

    assert (tmp_path / "metadata" / "metadata.json").exists()
    assert not list((tmp_path / "encrypted_files").rglob("*.c4gh"))


def test_download_file_fails_for_missing_key(
    s3_config_model,
    remote_bucket,
    encrypted_submission,
    tmp_path,
):
    """A key that is not in the bucket fails as the submitter's missing file."""
    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    file_path, file_metadata = next(iter(encrypted_submission.encrypted_files.items()))

    with pytest.raises(grzexc.MissingSubmissionFileError):
        download_worker.download_file(
            tmp_path / "files" / file_path.name,
            f"{encrypted_submission.submission_id}/files/missing.c4gh",
            progress_logger,
            file_metadata,
            encrypted_submission.submission_id,
        )


def test_download_metadata_fails_for_missing_metadata(s3_config_model, remote_bucket, tmp_path):
    """A submission without metadata.json in the bucket fails as the submitter's missing file."""
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=tmp_path / "progress_download.cjson",
    )

    with pytest.raises(grzexc.MissingSubmissionFileError):
        download_worker.download_metadata("missing_submission", tmp_path / "metadata")


def test_download_metadata_refuses_a_cleaned_submission(s3_config_model, remote_bucket, tmp_path):
    """``grzctl clean`` empties metadata.json, which would otherwise fail its parsing as the submitter's fault."""
    remote_bucket.put_object(Key="cleaned_submission/metadata/metadata.json", Body=b"")
    remote_bucket.put_object(Key="cleaned_submission/cleaned", Body=b"")
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=tmp_path / "progress_download.cjson",
    )

    with pytest.raises(grzexc.SubmissionCleanedError):
        download_worker.download_metadata("cleaned_submission", tmp_path / "metadata")


def test_download_file_reports_a_connection_that_keeps_breaking_as_a_failed_download(
    s3_config_model,
    remote_bucket,
    encrypted_submission,
    temp_small_file_path,
    monkeypatch,
    tmp_path,
):
    """After its retries, botocore gives up with an EndpointConnectionError, which is a failed download."""
    s3_object_id = f"{encrypted_submission.submission_id}/files/small_test_file.txt"
    upload_file(remote_bucket, temp_small_file_path, s3_object_id)
    original_call = botocore.client.BaseClient._make_api_call

    def break_the_connection(self, operation_name, kwargs):
        if operation_name == "GetObject":
            raise EndpointConnectionError(endpoint_url="http://s3.example")
        return original_call(self, operation_name, kwargs)

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", break_the_connection)
    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    file_path, file_metadata = next(iter(encrypted_submission.encrypted_files.items()))

    with pytest.raises(grzexc.DownloadError) as excinfo:
        download_worker.download_file(
            tmp_path / "files" / file_path.name,
            s3_object_id,
            progress_logger,
            file_metadata,
            encrypted_submission.submission_id,
        )

    assert isinstance(excinfo.value.__cause__, EndpointConnectionError)


def test_download_metadata_reports_a_faulty_setup_as_a_configuration_error(s3_config_model, faulty_s3_setup, tmp_path):
    """A faulty setup does not look like a missing metadata.json, which would blame the submitter."""
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=tmp_path / "progress_download.cjson",
    )

    with pytest.raises(grzexc.ConfigurationError):
        download_worker.download_metadata("submission", tmp_path / "metadata")


def test_download_file_reports_a_faulty_setup_as_a_configuration_error(
    s3_config_model, faulty_s3_setup, encrypted_submission, tmp_path
):
    """A faulty setup does not look like a missing file, which would blame the submitter."""
    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    file_path, file_metadata = next(iter(encrypted_submission.encrypted_files.items()))

    with pytest.raises(grzexc.ConfigurationError):
        download_worker.download_file(
            tmp_path / "files" / file_path.name,
            f"{encrypted_submission.submission_id}/files/{file_path.name}",
            progress_logger,
            file_metadata,
            encrypted_submission.submission_id,
        )


def test_download_file_resumes_when_the_stream_breaks(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """A download that breaks part way through requests the rest of the object and completes."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call
    requested_ranges = []

    def break_the_first_body(self, operation_name, kwargs):
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            requested_ranges.append(kwargs.get("Range"))
            if len(requested_ranges) == 1:
                response["Body"] = _BreakingBody(response["Body"].read(len(b"encrypted ")))
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", break_the_first_body)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    download_worker.download_file(
        local_file_path,
        f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
        progress_logger,
        file_metadata,
        submission.submission_id,
    )

    assert requested_ranges == [None, "bytes=10-"]
    assert local_file_path.read_bytes() == b"encrypted payload"


def test_download_file_resumes_when_tls_breaks(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """A TLS error of the body reaches the read as urllib3's ``SSLError``, which botocore does not wrap, and resumes."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call
    requested_ranges = []

    def break_tls_in_the_first_body(self, operation_name, kwargs):
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            requested_ranges.append(kwargs.get("Range"))
            if len(requested_ranges) == 1:
                tls_error = ssl.SSLError(1, "[SSL: DECRYPTION_FAILED_OR_BAD_RECORD_MAC] decryption failed")
                # urllib3 turns the ssl error into its own, and botocore passes that on
                raw = HTTPResponse(
                    body=_BreakingBody(response["Body"].read(len(b"encrypted ")), tls_error), preload_content=False
                )
                response["Body"] = StreamingBody(raw, response["ContentLength"])
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", break_tls_in_the_first_body)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    download_worker.download_file(
        local_file_path,
        f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
        progress_logger,
        file_metadata,
        submission.submission_id,
    )

    # urllib3 fills a read before it returns, so the bytes before the break never reached the downloader
    assert requested_ranges == [None, "bytes=0-"]
    assert local_file_path.read_bytes() == b"encrypted payload"


def test_download_file_fails_when_the_resumed_read_ignores_the_range(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """A server that ignores Range sends the whole object again, which must not be appended to the bytes read."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call

    def ignore_the_range(self, operation_name, kwargs):
        if operation_name == "GetObject" and "Range" in kwargs:
            # status 200 and the whole object
            return original_call(self, operation_name, {k: v for k, v in kwargs.items() if k != "Range"})
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            response["Body"] = _BreakingBody(response["Body"].read(len(b"encrypted ")))
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", ignore_the_range)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    with pytest.raises(grzexc.DownloadError):
        download_worker.download_file(
            local_file_path,
            f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
            progress_logger,
            file_metadata,
            submission.submission_id,
        )

    assert not local_file_path.exists(), "a failed download should leave no partial file behind"


def test_download_file_fails_when_the_resumed_read_gets_another_object(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """A server that ignores If-Match sends the rest of a newer object, which must not complete the old one."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call

    def replace_the_object_and_ignore_if_match(self, operation_name, kwargs):
        if operation_name == "GetObject" and "Range" in kwargs:
            # as long as the old object, so that only its ETag tells it apart
            remote_bucket.put_object(Key=kwargs["Key"], Body=b"newer object body")
            return original_call(self, operation_name, {k: v for k, v in kwargs.items() if k != "IfMatch"})
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            response["Body"] = _BreakingBody(response["Body"].read(len(b"encrypted ")))
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", replace_the_object_and_ignore_if_match)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    with pytest.raises(grzexc.DownloadError):
        download_worker.download_file(
            local_file_path,
            f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
            progress_logger,
            file_metadata,
            submission.submission_id,
        )

    assert not local_file_path.exists(), "a failed download should leave no partial file behind"


def test_download_file_fails_as_a_failed_download_when_the_object_vanishes_before_the_resume(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """The object existed at the first request, so its absence at the resume is no file the submitter left out."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call

    def delete_the_object_before_the_resume(self, operation_name, kwargs):
        if operation_name == "GetObject" and "Range" in kwargs:
            # such as a concurrent grzctl clean
            remote_bucket.Object(kwargs["Key"]).delete()
            return original_call(self, operation_name, kwargs)
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            response["Body"] = _BreakingBody(response["Body"].read(len(b"encrypted ")))
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", delete_the_object_before_the_resume)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    # a MissingSubmissionFileError is no DownloadError
    with pytest.raises(grzexc.DownloadError):
        download_worker.download_file(
            local_file_path,
            f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
            progress_logger,
            file_metadata,
            submission.submission_id,
        )

    assert not local_file_path.exists(), "a failed download should leave no partial file behind"


def test_download_file_fails_when_the_resumed_read_ends_early(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """A proxy that caps ranges sends only part of the rest, which must not pass for the whole object."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call

    def cap_the_range(self, operation_name, kwargs):
        if operation_name == "GetObject" and "Range" in kwargs:
            # status 206 for bytes 10 to 12 of 17, with a matching ContentLength
            return original_call(self, operation_name, {**kwargs, "Range": "bytes=10-12"})
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            response["Body"] = _BreakingBody(response["Body"].read(len(b"encrypted ")))
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", cap_the_range)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    with pytest.raises(grzexc.DownloadError):
        download_worker.download_file(
            local_file_path,
            f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
            progress_logger,
            file_metadata,
            submission.submission_id,
        )

    assert not local_file_path.exists(), "a failed download should leave no partial file behind"


def test_download_file_fails_to_resume_an_object_without_an_etag(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """Without an ETag, If-Match cannot make sure that the rest comes from the same object."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call

    def drop_the_etag_and_break_the_body(self, operation_name, kwargs):
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            del response["ETag"]
            response["Body"] = _BreakingBody(response["Body"].read(len(b"encrypted ")))
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", drop_the_etag_and_break_the_body)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    with pytest.raises(grzexc.NetworkError):
        download_worker.download_file(
            local_file_path,
            f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
            progress_logger,
            file_metadata,
            submission.submission_id,
        )

    assert not local_file_path.exists(), "a failed download should leave no partial file behind"


def test_download_file_accepts_the_whole_object_when_it_resumes_at_the_start(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """Before the first byte, the whole object is the rest, so an answer that ignores Range is right."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call

    def break_at_once_and_ignore_the_range(self, operation_name, kwargs):
        if operation_name == "GetObject" and "Range" in kwargs:
            # status 200 and the whole object
            return original_call(self, operation_name, {k: v for k, v in kwargs.items() if k != "Range"})
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            response["Body"] = _BreakingBody(b"")
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", break_at_once_and_ignore_the_range)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    download_worker.download_file(
        local_file_path,
        f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
        progress_logger,
        file_metadata,
        submission.submission_id,
    )

    assert local_file_path.read_bytes() == b"encrypted payload"


def test_download_file_resumes_more_often_than_max_resumes_while_it_progresses(
    s3_config_model,
    remote_bucket,
    submission_metadata_dir,
    monkeypatch,
    tmp_path,
):
    """The limit counts breaks in a row without data, so a long download may break more often."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    original_call = botocore.client.BaseClient._make_api_call
    requested_ranges = []

    def break_every_body_after_two_bytes(self, operation_name, kwargs):
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            requested_ranges.append(kwargs.get("Range"))
            chunk = response["Body"].read(2)
            # the last body ends normally, since a resume from the end of the object is no valid range
            response["Body"] = _BreakingBody(chunk) if response["Body"].read() else io.BytesIO(chunk)
        return response

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", break_every_body_after_two_bytes)

    download_log_path = tmp_path / "progress_download.cjson"
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3,
        status_file_path=download_log_path,
    )
    progress_logger = FileProgressLogger[DownloadState](download_log_path)
    local_file_path, file_metadata = next(iter(submission.encrypted_files.items()))

    download_worker.download_file(
        local_file_path,
        f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}",
        progress_logger,
        file_metadata,
        submission.submission_id,
    )

    # every body but the last breaks, more often in total than max_resumes allows in a row
    assert requested_ranges == [None, *(f"bytes={offset}-" for offset in range(2, 17, 2))]
    assert local_file_path.read_bytes() == b"encrypted payload"


class _SlowBody(io.RawIOBase):
    """An S3 response body that hands out one byte every 10 ms, and sets ``reading`` on the first read."""

    def __init__(self, reading: threading.Event, size: int):
        super().__init__()
        self._reading = reading
        self._left = size

    def readable(self) -> bool:
        return True

    def read(self, size: int | None = -1) -> bytes:
        self._reading.set()
        if not self._left:
            return b""
        time.sleep(0.01)
        self._left -= 1
        return b"x"


def _submission_in_the_bucket(remote_bucket, submission_metadata_dir: Path, tmp_path: Path) -> EncryptedSubmission:
    """Put every encrypted file of the example submission into the bucket, to be downloaded to *tmp_path*."""
    submission = EncryptedSubmission(submission_metadata_dir, tmp_path / "encrypted_files")
    for file_metadata in submission.encrypted_files.values():
        key = f"{submission.submission_id}/files/{file_metadata.encrypted_file_path()}"
        remote_bucket.put_object(Key=key, Body=b"encrypted payload")
    return submission


def test_download_downloads_files_in_parallel(
    s3_config_model, remote_bucket, submission_metadata_dir, temp_download_log_file_path, overlapping_s3_calls, tmp_path
):
    """With two threads, two files of a submission are downloaded at the same time."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    overlapped = overlapping_s3_calls("GetObject", timeout=10)
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3, status_file_path=temp_download_log_file_path, threads=2
    )

    download_worker.download(submission.submission_id, submission)

    assert overlapped(), "two files should have been downloaded at the same time"
    assert all(path.exists() for path in submission.encrypted_files)


def test_download_starts_no_queued_file_after_an_interrupt(
    s3_config_model, remote_bucket, submission_metadata_dir, temp_download_log_file_path, monkeypatch, tmp_path
):
    """Ctrl-C cancels the queued files, and the one already downloading finishes.

    The interrupt reaches the main thread while it waits for the downloads, which is where
    ``as_completed`` raises it here.
    """
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    assert len(submission.encrypted_files) > 1
    started = []
    first_started = threading.Event()

    def slow_download_file(self, local_file_path, *args):
        started.append(local_file_path)
        first_started.set()
        # stay busy while the main thread cancels the queue
        time.sleep(0.2)

    def interrupted(futures):
        first_started.wait(timeout=10)
        raise KeyboardInterrupt

    monkeypatch.setattr(S3BotoDownloadWorker, "download_file", slow_download_file)
    monkeypatch.setattr("grz_common.interrupt.as_completed", interrupted)
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3, status_file_path=temp_download_log_file_path, threads=1
    )

    with pytest.raises(KeyboardInterrupt):
        download_worker.download(submission.submission_id, submission)

    assert len(started) == 1


def test_download_stops_the_running_file_after_a_second_interrupt(
    s3_config_model, remote_bucket, submission_metadata_dir, temp_download_log_file_path, monkeypatch, tmp_path
):
    """A second Ctrl-C, while the first one waits, stops the running download at its next chunk."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    reading = threading.Event()
    original_call = botocore.client.BaseClient._make_api_call

    def slow_body(self, operation_name, kwargs):
        response = original_call(self, operation_name, kwargs)
        if operation_name == "GetObject":
            # a download that does not stop takes 10 s
            response["Body"] = _SlowBody(reading, size=1000)
        return response

    def interrupted(futures):
        reading.wait(timeout=10)
        raise KeyboardInterrupt

    waits = []

    def ctrl_c_while_waiting(futures):
        """The second Ctrl-C arrives while the first one waits for the running files."""
        waits.append(futures)
        if len(waits) == 1:
            raise KeyboardInterrupt
        return wait(futures)

    monkeypatch.setattr(botocore.client.BaseClient, "_make_api_call", slow_body)
    monkeypatch.setattr("grz_common.interrupt.as_completed", interrupted)
    monkeypatch.setattr("grz_common.interrupt.wait", ctrl_c_while_waiting)
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3, status_file_path=temp_download_log_file_path, threads=1
    )

    with pytest.raises(KeyboardInterrupt):
        download_worker.download(submission.submission_id, submission)

    assert reading.is_set()
    assert not any(path.exists() for path in submission.encrypted_files), "a stopped download leaves no file"


def test_download_downloads_one_file_at_a_time_with_one_thread(
    s3_config_model, remote_bucket, submission_metadata_dir, temp_download_log_file_path, overlapping_s3_calls, tmp_path
):
    """With one thread, no two files of a submission are downloaded at the same time."""
    submission = _submission_in_the_bucket(remote_bucket, submission_metadata_dir, tmp_path)
    overlapped = overlapping_s3_calls("GetObject", timeout=0.5)
    download_worker = S3BotoDownloadWorker(
        s3_options=s3_config_model.s3, status_file_path=temp_download_log_file_path, threads=1
    )

    download_worker.download(submission.submission_id, submission)

    assert not overlapped(), "one thread should download one file after the other"
    assert all(path.exists() for path in submission.encrypted_files)

"""Worker class for handling submission processing."""

from __future__ import annotations

import logging
from collections.abc import Callable
from os import PathLike
from pathlib import Path
from typing import TYPE_CHECKING

import grz_common.exceptions as grzexc
from cryptography.hazmat.primitives.asymmetric.x25519 import X25519PrivateKey, X25519PublicKey

from ..models.identifiers import IdentifiersModel
from ..models.s3 import S3Options
from ..progress import DownloadState, EncryptionState, FileProgressLogger, ValidationState
from ..transfer import s3_errors
from .download import S3BotoDownloadWorker
from .submission import EncryptedSubmission, Submission
from .upload import S3BotoUploadWorker

if TYPE_CHECKING:
    from grz_pydantic_models.submission.metadata import GrzSubmissionMetadata

log = logging.getLogger(__name__)


class Worker:
    """Worker class for handling submission processing"""

    __log = log.getChild("Worker")

    def __init__(
        self,
        metadata_dir: str | PathLike,
        files_dir: str | PathLike,
        log_dir: str | PathLike,
        encrypted_files_dir: str | PathLike,
        threads: int = 1,
    ):
        """
        Initialize the worker object.

        :param metadata_dir: Path to the metadata directory
        :param files_dir: Path to the files directory
        :param log_dir: Path to the log directory
        :param encrypted_files_dir: Path to the encrypted files directory
        :param threads: Number of threads to use
        """
        self._threads = threads
        self.__log.debug("Threads: %s", self._threads)

        # metadata dir
        self.metadata_dir = Path(metadata_dir)
        self.__log.debug("Metadata directory: %s", self.metadata_dir)

        # files dir
        self.files_dir = Path(files_dir)
        self.__log.debug("Files directory: %s", self.files_dir)

        # encrypted files dir
        self.encrypted_files_dir = Path(encrypted_files_dir) if encrypted_files_dir is not None else Path()

        self.__log.info("Encrypted files directory: %s", self.encrypted_files_dir)

        # log dir
        self.log_dir = Path(log_dir)
        self.__log.info("Log directory: %s", self.log_dir)

        # create log dir if non-existent
        if not self.log_dir.is_dir():
            self.__log.debug("Creating log directory...")
            self.log_dir.mkdir(mode=0o770, parents=False, exist_ok=False)

        self.progress_file_checksum_validation = self.log_dir / "progress_checksum_validation.cjson"
        self.progress_file_sequencing_data_validation = self.log_dir / "progress_sequencing_data_validation.cjson"
        self.progress_file_encrypt = self.log_dir / "progress_encrypt.cjson"
        self.progress_file_decrypt = self.log_dir / "progress_decrypt.cjson"
        self.progress_file_upload = self.log_dir / "progress_upload.cjson"
        self.progress_file_download = self.log_dir / "progress_download.cjson"

    def parse_submission(self) -> Submission:
        """
        Reads the submission metadata and returns a Submission instance
        """
        submission = Submission(
            metadata_dir=self.metadata_dir,
            files_dir=self.files_dir,
        )
        return submission

    def parse_encrypted_submission(self) -> EncryptedSubmission:
        """
        Reads the submission metadata and returns an EncryptedSubmission instance
        """
        encrypted_submission = EncryptedSubmission(
            metadata_dir=self.metadata_dir, encrypted_files_dir=str(self.encrypted_files_dir), log_dir=self.log_dir
        )
        return encrypted_submission

    def validate(self, identifiers: IdentifiersModel, force: bool = False, no_mmap: bool = False):
        """
        Validate this submission

        :param identifiers: IdentifiersModel containing GRZ and LE identifiers.
        :param force: Force validation of already validated files
        :param no_mmap: If True, use the streaming python reader instead of zero-copy mmap.
        :raises SubmissionValidationError: if the validation fails
        """
        submission = self.parse_submission()

        self.__log.info("Starting metadata validation...")
        if errors := list(submission.metadata.validate(identifiers)):
            error_msg = "\n".join(["Metadata validation failed! Errors:", *errors])
            self.__log.error(error_msg)

            raise grzexc.SubmissionValidationError(error_msg)
        else:
            self.__log.info("Metadata validation successful!")

        if force:
            # delete the log files if they exist
            self.progress_file_checksum_validation.unlink(missing_ok=True)
            self.progress_file_sequencing_data_validation.unlink(missing_ok=True)

        self.__log.info("Starting file validation with `grz-check`...")
        # grz-check reports a broken file as a failed validation. Any other error, such as a full
        # disk, is no fault of the submitter, so it passes unwrapped and records ``unknown``.
        errors = list(
            submission.validate_files(
                checksum_progress_file=self.progress_file_checksum_validation,
                seq_data_progress_file=self.progress_file_sequencing_data_validation,
                threads=self._threads,
                no_mmap=no_mmap,
            )
        )
        if errors:
            error_msg = "\n".join(["File validation failed! Errors:", *errors])
            self.__log.error(error_msg)
            raise grzexc.SubmissionValidationError(error_msg)
        else:
            self.__log.info("File validation successful!")

    def encrypt(
        self,
        recipient_public_key: X25519PublicKey,
        submitter_private_key: X25519PrivateKey | None = None,
        force: bool = False,
        check_validation_logs: bool = True,
    ) -> EncryptedSubmission:
        """
        Encrypt this submission with a public key using Crypt4Gh.
        :param recipient_public_key: The public key of the recipient.
        :param submitter_private_key: The private key of the submitter, which signs the encryption.
        :param force: Force encryption of already encrypted files
        :param check_validation_logs: Check validation logs before encrypting.
        :return: EncryptedSubmission instance
        """
        submission = self.parse_submission()

        if check_validation_logs:
            checksum_progress_logger = FileProgressLogger[ValidationState](self.progress_file_checksum_validation)
            seq_data_progress_logger = FileProgressLogger[ValidationState](
                self.progress_file_sequencing_data_validation
            )
            unvalidated_files = []

            self.__log.info("Verifying validation status of all submission files…")
            for file_path, file_metadata in submission.files.items():
                checksum_state = checksum_progress_logger.get_state(file_path, file_metadata)
                checksum_passed = checksum_state and checksum_state.get("validation_passed", False)

                seq_data_passed = True  # assume true for non-sequence files
                if file_metadata.file_type in {"fastq", "bam"}:
                    seq_data_state = seq_data_progress_logger.get_state(file_path, file_metadata)
                    seq_data_passed = seq_data_state is not None and seq_data_state.get("validation_passed", False)

                if not (checksum_passed and seq_data_passed):
                    unvalidated_files.append(str(file_path))

            if unvalidated_files:
                failed_files = "\n - ".join(unvalidated_files)
                error_msg = (
                    "Will not encrypt, as the following files were not successfully validated:\n"
                    f"{failed_files}\n"
                    "Please re-run the 'validate' command and try again."
                )
                self.__log.error(error_msg)
                raise grzexc.IncompleteSubmissionError(error_msg)

            self.__log.info("All files verified as successfully validated.")

        if force:
            # delete the log file if it exists
            self.progress_file_encrypt.unlink(missing_ok=True)

        try:
            encrypted_submission = submission.encrypt(
                encrypted_files_dir=str(self.encrypted_files_dir),
                progress_log_file=self.progress_file_encrypt,
                recipient_public_key=recipient_public_key,
                submitter_private_key=submitter_private_key,
                force=force,
            )
        except grzexc.GrzError:
            raise
        except Exception as e:
            raise grzexc.EncryptionError(str(e)) from e

        return encrypted_submission

    def decrypt(
        self, recipient_private_key: X25519PrivateKey, force: bool = False, check_download_logs: bool = True
    ) -> Submission:
        """
        Decrypt this submission with a private key using Crypt4Gh.

        A file that the download did not complete would fail to decrypt as if the submitter had sent it broken.
        So with ``check_download_logs``, the download log has to record each encrypted file as downloaded.
        The log is keyed on the size and modification time of each file, so a file changed since has no record.

        :param recipient_private_key: The private key of the recipient.
        :param force: Force decryption of already decrypted files
        :param check_download_logs: Check the download log before decrypting.
        :return: Submission instance
        :raises IncompleteSubmissionError: If ``check_download_logs`` is set and the download log does not record
            every encrypted file as downloaded.
        """
        encrypted_submission = self.parse_encrypted_submission()

        if check_download_logs:
            download_progress_logger = FileProgressLogger[DownloadState](self.progress_file_download)
            undownloaded_files = []

            self.__log.info("Verifying download status of all submission files…")
            for file_path, file_metadata in encrypted_submission.encrypted_files.items():
                state = download_progress_logger.get_state(file_path, file_metadata)
                if (
                    not state
                    or not state.get("download_successful", False)
                    or state.get("submission_id") != encrypted_submission.submission_id
                ):
                    undownloaded_files.append(str(file_path))

            if undownloaded_files:
                failed_files = "\n - ".join(undownloaded_files)
                error_msg = (
                    f"Will not decrypt, as the download log '{self.progress_file_download}' does not record "
                    "the following files as downloaded, or they changed since:\n"
                    f"{failed_files}\n"
                    "Please re-run the 'download' command and try again. "
                    "For files that the 'download' command did not fetch, pass --no-check-download-logs."
                )
                self.__log.error(error_msg)
                raise grzexc.IncompleteSubmissionError(error_msg)

            self.__log.info("All files verified as successfully downloaded.")

        if force:
            # delete the log file if it exists
            self.progress_file_decrypt.unlink(missing_ok=True)

        submission = encrypted_submission.decrypt(
            files_dir=self.files_dir,
            progress_log_file=self.progress_file_decrypt,
            recipient_private_key=recipient_private_key,
        )

        return submission

    def upload(self, s3_options: S3Options) -> str:
        """
        Upload an encrypted submission and return the generated submission ID.

        Verifies that all files were successfully encrypted.
        """
        submission = self.parse_submission()
        encryption_progress_logger = FileProgressLogger[EncryptionState](self.progress_file_encrypt)

        incompletely_encrypted_files = []

        self.__log.info("Verifying encryption status of all submission files…")
        for file_path, file_metadata in submission.files.items():
            state = encryption_progress_logger.get_state(file_path, file_metadata)
            if not state or not state.get("encryption_successful", False):
                incompletely_encrypted_files.append(str(file_path))

        if incompletely_encrypted_files:
            failed_files = "\n - ".join(incompletely_encrypted_files)
            error_msg = (
                "Will not upload, as the following files were not successfully encrypted:\n"
                f"{failed_files}\n"
                "Please re-run the 'encrypt' command and try again."
            )
            self.__log.error(error_msg)
            raise grzexc.IncompleteSubmissionError(error_msg)

        self.__log.info("All files verified as successfully encrypted.")

        upload_worker = S3BotoUploadWorker(
            s3_options, status_file_path=self.progress_file_upload, threads=self._threads
        )

        encrypted_submission = self.parse_encrypted_submission()

        with s3_errors(f"Upload of {encrypted_submission.submission_id}", grzexc.UploadError):
            upload_worker.upload(encrypted_submission)

        return encrypted_submission.submission_id

    def archive(self, s3_options: S3Options):
        """
        Archive an encrypted submission at a GRZ.
        """
        upload_worker = S3BotoUploadWorker(
            s3_options, status_file_path=self.progress_file_upload, threads=self._threads
        )

        encrypted_submission = self.parse_encrypted_submission()

        with s3_errors(f"Archiving {encrypted_submission.submission_id}", grzexc.UploadError):
            upload_worker.archive(encrypted_submission)

    def download(
        self,
        s3_options: S3Options,
        submission_id: str,
        force: bool = False,
        metadata_version_check: Callable[[str], None] | None = None,
        on_metadata: Callable[[GrzSubmissionMetadata], None] | None = None,
    ):
        """
        Download an encrypted submission

        The metadata is downloaded first, and the encrypted files only after the checks have passed.

        :param s3_options: S3 options of the inbox to download from
        :param submission_id: ID of the submission to download
        :param force: Delete the download progress log and download everything again
        :param metadata_version_check: Called with the metadata schema version, before any file is downloaded
        :param on_metadata: Called with the parsed metadata, after the version check and before any file
            is downloaded. An exception it raises aborts the download, so a submission can be stored and
            checked from its metadata alone and rejected before its large files are transferred.
        """
        if force:
            # delete the log file if it exists
            self.progress_file_download.unlink(missing_ok=True)

        download_worker = S3BotoDownloadWorker(
            s3_options, status_file_path=self.progress_file_download, threads=self._threads
        )

        self.__log.info("Preparing output directories...")
        download_worker.prepare_download(self.metadata_dir, self.encrypted_files_dir, self.log_dir)

        self.__log.info("Downloading metadata...")
        download_worker.download_metadata(submission_id, self.metadata_dir, metadata_file_name="metadata.json")

        encrypted_submission = EncryptedSubmission(self.metadata_dir, self.encrypted_files_dir)
        if metadata_version_check is not None:
            metadata_schema_version = encrypted_submission.metadata.content.get_schema_version()
            metadata_version_check(metadata_schema_version)
        if on_metadata is not None:
            on_metadata(encrypted_submission.metadata.content)

        self.__log.info("Downloading encrypted files...")
        download_worker.download(submission_id, encrypted_submission)

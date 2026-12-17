"""Classes for parsing and validating submission metadata and files."""

from __future__ import annotations

import concurrent.futures
import json
import logging
import mmap
from collections.abc import Generator
from contextlib import ExitStack
from itertools import groupby
from os import PathLike
from pathlib import Path

import grz_check
import grz_common.exceptions as grzexc
from cryptography.hazmat.primitives.asymmetric.x25519 import X25519PrivateKey, X25519PublicKey
from grz_pydantic_models.mii.consent import Consent
from grz_pydantic_models.submission.metadata import get_accepted_versions
from grz_pydantic_models.submission.metadata.v1 import (
    ChecksumType,
    Donor,
    FileType,
    GrzSubmissionMetadata,
    LabDatum,
    ReadOrder,
    SequencingLayout,
)
from grz_pydantic_models.submission.metadata.v1 import File as SubmissionFileMetadata
from grz_pydantic_models.submission.thresholds import Thresholds
from pydantic import ValidationError
from tqdm.auto import tqdm

from ..constants import TQDM_DEFAULTS
from ..models.identifiers import IdentifiersModel
from ..progress import DecryptionState, EncryptionState, FileProgressLogger, ValidationState
from ..utils.checksums import calculate_sha256
from ..utils.crypt import Crypt4GH

log = logging.getLogger(__name__)

S3_MAX_KEY_LENGTH = 1024
# length of uploaded prefix before LE-specified filepath
# e.g. len("123456789_2025-04-01_a70eb6ce/files/") == 36
UPLOADED_FILE_PREFIX_LENGTH = 36


class SubmissionMetadata:
    """Class for reading and validating submission metadata"""

    __log = log.getChild("SubmissionMetadata")

    def __init__(self, metadata_file: Path):
        """
        Load, parse and validate the metadata file.

        :param metadata_file: path to the metadata.json file
        :raises SubmissionValidationError: if the file is no JSON, or the metadata breaks the specification
        """
        self.file_path = metadata_file
        self.content = self._read_metadata(self.file_path)
        self._checksum = calculate_sha256(self.file_path, progress=False)

        self._files: dict | None = None

    @classmethod
    def _read_metadata(cls, file_path: Path) -> GrzSubmissionMetadata:
        """
        Load and parse the metadata file in JSON format.

        :param file_path: Path to the metadata JSON file
        :return: Parsed metadata as a dictionary
        :raises SubmissionValidationError: if the file is no JSON, or the metadata breaks the specification
        """
        try:
            with open(file_path, encoding="utf-8") as jsonfile:
                metadata = json.load(jsonfile)
        except (json.JSONDecodeError, UnicodeDecodeError) as e:
            raise grzexc.SubmissionValidationError(f"Invalid JSON in metadata file {file_path}: {e}") from e
        try:
            return GrzSubmissionMetadata.model_validate(metadata)
        except ValidationError as ve:
            raise grzexc.SubmissionValidationError(f"Invalid metadata in {file_path}: {ve}") from ve

    @property
    def transaction_id(self) -> str:
        """
        The index case ID of this submission
        """
        return self.content.submission.tan_g

    @property
    def files(self) -> dict[Path, SubmissionFileMetadata]:
        """
        The files linked in the metadata.

        :return: Dictionary of `file_path` -> `SubmissionFileMetadata` pairs.
            Each `file_path` refers to the relative file path from the metadata.
        """
        if self._files is not None:
            return self._files

        submission_files = {}
        for donor in self.content.donors:
            for lab_data in donor.lab_data:
                if not lab_data.sequence_data:
                    continue
                for file_data in lab_data.sequence_data.files:
                    file_path = Path(file_data.file_path)
                    submission_files[file_path] = file_data

        self._files = submission_files
        return self._files

    @staticmethod
    def pair_files(
        files: list[SubmissionFileMetadata],
    ) -> Generator[tuple[SubmissionFileMetadata, SubmissionFileMetadata], None, None]:
        """
        Groups a list of FASTQ files by Flowcell and Lane, yielding (R1, R2) pairs.
        """
        key_func = lambda f: (f.flowcell_id, f.lane_id)
        files.sort(key=key_func)

        for _, group in groupby(files, key_func):
            group_files = list(group)

            r1_files = [f for f in group_files if f.read_order == ReadOrder.r1]
            r2_files = [f for f in group_files if f.read_order == ReadOrder.r2]

            if r1_files and r2_files:
                yield from zip(r1_files, r2_files, strict=True)

    def iter_paired_end_fastqs(
        self,
    ) -> Generator[
        tuple[Donor, LabDatum, list[tuple[SubmissionFileMetadata, SubmissionFileMetadata]], Thresholds], None, None
    ]:
        """
        Yields (Donor, LabDatum, List of R1/R2 Pairs, Threshold) for every Paired-End unit.
        """
        for donor in self.content.donors:
            for lab_datum in donor.lab_data:
                if lab_datum.sequencing_layout != SequencingLayout.paired_end:
                    continue
                if not lab_datum.sequence_data:
                    continue

                files = [f for f in lab_datum.sequence_data.files if f.file_type == FileType.fastq]
                thresholds = self.content.determine_thresholds_for(donor, lab_datum)
                pairs = list(self.pair_files(files))

                if pairs:
                    yield donor, lab_datum, pairs, thresholds

    def iter_single_end_fastqs(
        self,
    ) -> Generator[tuple[Donor, LabDatum, list[SubmissionFileMetadata], Thresholds], None, None]:
        """
        Yields (Donor, LabDatum, List of Files, Threshold) for every Single-End unit.
        """
        for donor in self.content.donors:
            for lab_datum in donor.lab_data:
                # Handle Single, Reverse, Other, etc.
                if lab_datum.sequencing_layout == SequencingLayout.paired_end:
                    continue
                if not lab_datum.sequence_data:
                    continue

                files = [f for f in lab_datum.sequence_data.files if f.file_type == FileType.fastq]
                thresholds = self.content.determine_thresholds_for(donor, lab_datum)

                if files:
                    yield donor, lab_datum, files, thresholds

    def iter_bams(self) -> Generator[tuple[Donor, LabDatum, SubmissionFileMetadata], None, None]:
        """
        Yields every BAM file in the submission.
        """
        for donor in self.content.donors:
            for lab_datum in donor.lab_data:
                if not lab_datum.sequence_data:
                    continue
                for f in lab_datum.sequence_data.files:
                    if f.file_type == FileType.bam:
                        yield donor, lab_datum, f

    # Iterate over metadata leafs and return all strings (for sensitive info check)
    def _iter_metadata_values(self, node, path_to_node: str = "") -> Generator[tuple[str, str]]:
        if isinstance(node, dict):
            for k, v in node.items():
                yield from self._iter_metadata_values(v, f"{path_to_node}.{k}" if path_to_node else k)
        elif isinstance(node, list):
            for i, value in enumerate(node):
                yield from self._iter_metadata_values(value, f"{path_to_node}.[{i}]")
        elif isinstance(node, str):
            yield path_to_node, node
        else:
            return

    # Check to see if localCaseId or tanG appear anywhere in metadata they should not
    # If you want this to throw an error, call using "yield from"
    # For a warning, save outputs and loop over with self.__log.warning()
    def _check_for_misplaced_sensitive_info_in_metadata(
        self, sensitive_key: str, raw_sensitive_value: str, case_sensitive: bool
    ) -> Generator[str]:
        for location_of_value, value in self._iter_metadata_values(self.content.get_raw_dict()):
            if not case_sensitive:
                if location_of_value != sensitive_key and raw_sensitive_value.lower() in value.lower():
                    yield f"[PrivacyViolation]: {location_of_value} contains the value of {sensitive_key} (case-insensitive), which must not appear outside of {sensitive_key}"
            elif location_of_value != sensitive_key and raw_sensitive_value in value:
                yield f"[PrivacyViolation]: {location_of_value} contains the value of {sensitive_key} (case-sensitive), which must not appear outside of {sensitive_key}"

    def validate(self, identifiers: IdentifiersModel) -> Generator[str]:  # noqa: C901, PLR0912
        """
        Validates this submission's metadata (content).

        :return: Generator of errors
        """
        metadata_schema_version = self.content.get_schema_version()
        accepted_versions = get_accepted_versions()
        if metadata_schema_version not in accepted_versions:
            yield f"Metadata schema version {metadata_schema_version} is outdated. Currently accepting the following versions: {', '.join(accepted_versions)}"

        expected_grz_id, expected_le_id = identifiers.grz, identifiers.le
        if (submitted_grz_id := self.content.submission.genomic_data_center_id) != expected_grz_id:
            yield (
                f"Genomic data center identifier specified in the metadata.json ({submitted_grz_id}) "
                f"does not match genomic data center identifier in config ({expected_grz_id})"
            )

        if (submitted_le_id := self.content.submission.submitter_id) != expected_le_id:
            yield (
                f"Submitter (LE) identifier specified in the metadata.json ({submitted_le_id}) "
                f"does not match submitter (LE) identifier in config ({expected_le_id})"
            )

        # Check if localCaseId appears in any unexpected fields in metadata
        # Warn if so
        # Skip if localCaseId == ""
        if self.content.submission.local_case_id != "":
            for warning in self._check_for_misplaced_sensitive_info_in_metadata(
                "submission.localCaseId", self.content.submission.local_case_id, case_sensitive=True
            ):
                self.__log.warning(f"[Warning]{warning}")

        # Check if tanG appears in any unexpected fields in metadata
        # Error if so
        yield from self._check_for_misplaced_sensitive_info_in_metadata(
            "submission.tanG", self.content.submission.tan_g, case_sensitive=False
        )

        # The models keep a consent dateTime as submitted, so a document written before FHIR's
        # timezone requirement was enforced still parses and stays readable. Holding submitters to
        # the specification is a submission-time rule, so it lives here rather than in the model.
        for donor in self.content.donors:
            for research_consent in donor.research_consents:
                if not isinstance(research_consent.scope, Consent):
                    continue
                for offending in research_consent.scope.datetimes_fhir_does_not_permit():
                    yield (
                        f"Consent dateTime '{offending}' states a time without a timezone. "
                        f"FHIR requires one, e.g. '{offending}Z' or '{offending}+02:00'."
                    )

        submission_files: dict[str | PathLike, SubmissionFileMetadata] = {}
        for donor in self.content.donors:
            for lab_data in donor.lab_data:
                if not lab_data.sequence_data:
                    log.info(f"Skipping validation of empty sequence data for donor {donor}.")
                    continue
                for file_data in lab_data.sequence_data.files:
                    # check if file is already registered
                    file_path = Path(file_data.file_path)
                    if len(str(file_path)) > (S3_MAX_KEY_LENGTH - UPLOADED_FILE_PREFIX_LENGTH):
                        yield f"{file_data.file_path}: File path is too long for the inbox!"
                    if other_metadata := submission_files.get(file_path):
                        # check if metadata matches
                        if file_data != other_metadata:
                            yield f"{file_data.file_path}: Different metadata for the same path observed!"

                        # check if FASTQ data was already linked in another submission
                        if file_data.file_type == "fastq":
                            yield f"{file_data.file_path}: FASTQ file already linked in another submission!"
                        if file_data.file_type == "bam":
                            yield f"{file_data.file_path}: BAM file already linked in another submission!"
                    else:
                        submission_files[file_path] = file_data

    @property
    def checksum(self) -> str:
        """
        Checksum of the metadata file
        """
        return self._checksum


class Submission:
    """Class for handling submission data"""

    __log = log.getChild("Submission")

    def __init__(self, metadata_dir: str | PathLike, files_dir: str | PathLike):
        """
        Initialize the submission object.

        :param metadata_dir: Path to the metadata directory
        :param files_dir: Path to the files directory
        """
        self.metadata_dir = Path(metadata_dir)
        self.files_dir = Path(files_dir)

        self.metadata = SubmissionMetadata(self.metadata_dir / "metadata.json")

    @property
    def submission_id(self) -> str:
        return self.metadata.content.submission_id

    @property
    def files(self) -> dict[Path, SubmissionFileMetadata]:
        """
        The files liked in the metadata.

        :return: Dictionary of `local_file_path` -> `SubmissionFileMetadata` pairs.
        """
        retval = {}
        for file_path, file_metadata in self.metadata.files.items():
            local_file_path = self.files_dir / file_path

            retval[local_file_path] = file_metadata

        return retval

    def _aggregate_validation_errors(
        self, checksum_progress_logger: FileProgressLogger, seq_data_progress_logger: FileProgressLogger
    ) -> Generator[str, None, None]:
        """Aggregates all errors from both progress loggers into a flat generator."""
        all_errors = set()
        for local_file_path, file_metadata in self.files.items():
            checksum_state = checksum_progress_logger.get_state(local_file_path, file_metadata)
            if checksum_state and not checksum_state.get("validation_passed"):
                for error in checksum_state.get("errors", []):
                    all_errors.add(f"{local_file_path.relative_to(self.files_dir)}: {error}")

            if file_metadata.file_type in ("fastq", "bam"):
                seq_data_state = seq_data_progress_logger.get_state(local_file_path, file_metadata)
                if seq_data_state and not seq_data_state.get("validation_passed"):
                    for error in seq_data_state.get("errors", []):
                        all_errors.add(f"{local_file_path.relative_to(self.files_dir)}: {error}")
        yield from all_errors

    def validate_files(  # noqa: C901, PLR0912, PLR0915
        self,
        checksum_progress_file: str | PathLike,
        seq_data_progress_file: str | PathLike,
        threads: int | None,
        no_mmap: bool = False,
    ) -> Generator[str, None, None]:
        """
        Validates submission files using native `grz-check` PyO3 bindings and populates progress logs.
        """
        checksum_progress_logger = FileProgressLogger[ValidationState](log_file_path=checksum_progress_file)
        checksum_progress_logger.cleanup(keep=[(fp, fm) for fp, fm in self.files.items()])

        seq_data_progress_logger = FileProgressLogger[ValidationState](log_file_path=seq_data_progress_file)
        seq_data_progress_logger.cleanup(keep=[(fp, fm) for fp, fm in self.files.items()])

        checked_files = set()
        tasks = []

        def should_check_file(file_path: Path, file_metadata: SubmissionFileMetadata) -> bool:
            checksum_state = checksum_progress_logger.get_state(file_path, file_metadata)
            seq_data_state = seq_data_progress_logger.get_state(file_path, file_metadata)
            is_seq_file = file_metadata.file_type in ("fastq", "bam")
            checksum_passed = (
                checksum_state
                and checksum_state.get("validation_passed")
                and checksum_state.get("submission_id") == self.submission_id
            )
            seq_data_passed = (
                seq_data_state
                and seq_data_state.get("validation_passed")
                and seq_data_state.get("submission_id") == self.submission_id
            )
            if is_seq_file:
                return not (checksum_passed and seq_data_passed)
            return not checksum_passed

        for _donor, _lab_datum, pairs, thresholds in self.metadata.iter_paired_end_fastqs():
            mean_read_length_threshold = thresholds.mean_read_length
            for r1_meta, r2_meta in pairs:
                r1_path = self.files_dir / r1_meta.file_path
                r2_path = self.files_dir / r2_meta.file_path

                if should_check_file(r1_path, r1_meta) or should_check_file(r2_path, r2_meta):
                    tasks.append(
                        (
                            "fastq_paired",
                            [r1_path, r2_path],
                            [r1_meta, r2_meta],
                            {"min_mean_read_length": mean_read_length_threshold},
                        )
                    )
                checked_files.update({r1_path, r2_path})

        for _donor, _lab_datum, fastq_files, thresholds in self.metadata.iter_single_end_fastqs():
            mean_read_length_threshold = thresholds.mean_read_length
            for f_meta in fastq_files:
                f_path = self.files_dir / f_meta.file_path
                if f_path not in checked_files and should_check_file(f_path, f_meta):
                    tasks.append(
                        ("fastq_single", [f_path], [f_meta], {"min_mean_read_length": mean_read_length_threshold})
                    )
                checked_files.add(f_path)

        for _donor, _lab_datum, bam_meta in self.metadata.iter_bams():
            bam_path = self.files_dir / bam_meta.file_path
            if bam_path not in checked_files and should_check_file(bam_path, bam_meta):
                tasks.append(("bam", [bam_path], [bam_meta], {}))
            checked_files.add(bam_path)

        for file_path, file_metadata in self.files.items():
            if file_path not in checked_files and should_check_file(file_path, file_metadata):
                tasks.append(("raw", [file_path], [file_metadata], {}))

        if not tasks:
            self.__log.info("All files are already validated. Skipping `grz-check`.")
            yield from self._aggregate_validation_errors(checksum_progress_logger, seq_data_progress_logger)
            return

        total_bytes_to_process = sum(
            meta.file_size_in_bytes for task in tasks for meta in task[2] if meta.file_size_in_bytes
        )

        class TqdmFileReader:
            def __init__(self, file_obj, pbar):
                self._file = file_obj
                self._pbar = pbar

            def read(self, size=-1):
                data = self._file.read(size)
                if data:
                    self._pbar.update(len(data))
                return data

        def _execute_task(task_type, paths, metas, kwargs, pbar):
            reports = []
            with ExitStack() as stack:
                # grz_check reports a missing or empty file only when it gets its path. It takes the
                # files of a pair either all as paths or all as open files, so the mate goes as a path too.
                if any(not p.exists() or p.stat().st_size == 0 for p in paths):
                    sources = [str(p) for p in paths]
                else:
                    sources = []
                    for p in paths:
                        f = stack.enter_context(open(p, "rb"))
                        if no_mmap:
                            sources.append(TqdmFileReader(f, pbar))
                        else:
                            mm = stack.enter_context(mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ))
                            sources.append(mm)

                try:
                    if task_type == "fastq_paired":
                        reports = grz_check.validate_fastq_paired(sources[0], sources[1], **kwargs)
                    elif task_type == "fastq_single":
                        reports = [grz_check.validate_fastq(sources[0], **kwargs)]
                    elif task_type == "bam":
                        reports = [grz_check.validate_bam(sources[0])]
                    elif task_type == "raw":
                        reports = [grz_check.validate_raw(sources[0])]
                except OSError as e:
                    # grz_check raises an OSError for a stream it cannot decode, which is a failed validation.
                    # A failed read of the source is not the data's fault and passes. A Rust panic arrives
                    # as a PanicException, which is no Exception, so it still stops the run
                    if "Failed to read from Python file-like object" in str(e):
                        raise
                    reports = [
                        grz_check.ValidationReport(
                            path=str(p), is_valid=False, errors=[f"Validation runtime error: {str(e)}"]
                        )
                        for p in paths
                    ]

            return paths, metas, reports

        with (
            concurrent.futures.ThreadPoolExecutor(max_workers=threads or 1) as executor,
            tqdm(total=total_bytes_to_process, desc="VALIDATE", leave=False, **TQDM_DEFAULTS) as pbar,  # type: ignore[call-overload]
        ):
            try:
                futures = [executor.submit(_execute_task, *t, pbar) for t in tasks]

                for future in concurrent.futures.as_completed(futures):
                    paths, metas, reports = future.result()

                    pbar.set_postfix({"finished": ", ".join(p.name for p in paths)})

                    for file_path, file_metadata, report in zip(paths, metas, reports, strict=True):
                        checksum_issues: list[str] = []

                        for w in report.warnings:
                            self.__log.warning(f"{file_path.name}: {w}")

                        if not report.sha256:
                            raw_errors = report.errors if file_metadata.file_type not in ("fastq", "bam") else []
                            checksum_issues.extend(raw_errors or ["No checksum found."])

                        if (
                            report.sha256
                            and file_metadata.checksum_type == ChecksumType.sha256
                            and file_metadata.file_checksum != report.sha256
                        ):
                            checksum_issues.append(
                                f"Checksum mismatch! Expected: '{file_metadata.file_checksum}', calculated: '{report.sha256}'"
                            )

                        if file_path.exists() and file_path.is_file():
                            if file_metadata.file_size_in_bytes != file_path.stat().st_size:
                                checksum_issues.append(
                                    f"File size mismatch! Expected: '{file_metadata.file_size_in_bytes}', observed: '{file_path.stat().st_size}'."
                                )
                        else:
                            checksum_issues.append("File not found for size check.")

                        checksum_passed = not checksum_issues
                        checksum_state = ValidationState(
                            errors=checksum_issues, validation_passed=checksum_passed, submission_id=self.submission_id
                        )
                        checksum_progress_logger.set_state(file_path, file_metadata, checksum_state)

                        if file_metadata.file_type in ("fastq", "bam"):
                            seq_data_state = ValidationState(
                                errors=report.errors,
                                validation_passed=report.is_valid,
                                submission_id=self.submission_id,
                            )
                            seq_data_progress_logger.set_state(file_path, file_metadata, seq_data_state)

                    if not no_mmap:
                        task_bytes = sum(m.file_size_in_bytes for m in metas if m.file_size_in_bytes)
                        pbar.update(task_bytes)
            except BaseException:
                # the with block would otherwise run every queued task before it lets the error through
                executor.shutdown(wait=False, cancel_futures=True)
                raise

        yield from self._aggregate_validation_errors(checksum_progress_logger, seq_data_progress_logger)

    def encrypt(
        self,
        encrypted_files_dir: str | PathLike,
        progress_log_file: str | PathLike,
        recipient_public_key: X25519PublicKey,
        submitter_private_key: X25519PrivateKey | None = None,
        force: bool = False,
    ) -> EncryptedSubmission:
        """
        Encrypt this submission with a public key using Crypt4Gh

        :param encrypted_files_dir: Output directory of the encrypted files
        :param progress_log_file: Path to a log file to store the progress of the encryption process
        :param recipient_public_key: The public key which will be used for encryption
        :param submitter_private_key: The private key which will be used to sign the encryption
        :param force: Force encryption even if target files already exist
        :return: EncryptedSubmission instance
        """
        # Import here to avoid circular import issues
        from ..progress import FileProgressLogger  # noqa: PLC0415

        encrypted_files_dir = Path(encrypted_files_dir)

        if submitter_private_key is None:
            self.__log.warning("No submitter private key provided, so the files are signed with a random key.")

        public_keys = Crypt4GH.prepare_c4gh_keys(recipient_public_key, submitter_private_key)

        if not encrypted_files_dir.is_dir():
            self.__log.debug(
                "Creating encrypted submission files directory: %s...",
                encrypted_files_dir,
            )
            encrypted_files_dir.mkdir(mode=0o770, parents=False, exist_ok=False)

        progress_logger = FileProgressLogger[EncryptionState](log_file_path=progress_log_file)

        for file_path, file_metadata in self.files.items():
            # encryption_successful = True
            logged_state = progress_logger.get_state(file_path, file_metadata)
            self.__log.debug("state for %s: %s", file_path, logged_state)

            encrypted_file_path = encrypted_files_dir / EncryptedSubmission.get_encrypted_file_path(
                file_metadata.file_path
            )
            encrypted_file_path.parent.mkdir(mode=0o770, parents=True, exist_ok=True)

            if (
                (logged_state is None)
                or not logged_state.get("encryption_successful", False)
                or not encrypted_file_path.is_file()
                or logged_state.get("submission_id") != self.submission_id
            ):
                self.__log.info(
                    "Encrypting file: '%s' -> '%s'",
                    str(file_path),
                    str(encrypted_file_path),
                )

                if encrypted_file_path.exists() and not force:
                    raise RuntimeError(
                        f"'{encrypted_file_path}' already exists. Delete it or use --force to overwrite it."
                    )

                try:
                    Crypt4GH.encrypt_file(file_path, encrypted_file_path, public_keys)

                    self.__log.info(f"Encryption complete for {str(file_path)}. ")
                    progress_logger.set_state(
                        file_path,
                        file_metadata,
                        state=EncryptionState(encryption_successful=True, submission_id=self.submission_id),
                    )
                except Exception as e:
                    self.__log.error("Encryption failed for '%s'", str(file_path))

                    progress_logger.set_state(
                        file_path,
                        file_metadata,
                        state=EncryptionState(
                            encryption_successful=False, errors=[str(e)], submission_id=self.submission_id
                        ),
                    )

                    raise e
            else:
                self.__log.info(
                    "File '%s' already encrypted in '%s'",
                    str(file_path),
                    str(encrypted_file_path),
                )

        self.__log.info("File encryption completed.")

        return EncryptedSubmission(
            metadata_dir=self.metadata_dir,
            encrypted_files_dir=encrypted_files_dir,
        )


class EncryptedSubmission:
    """The encrypted counterpart to `Submission`. Handles encrypted submission data."""

    __log = log.getChild("EncryptedSubmission")

    def __init__(
        self, metadata_dir: str | PathLike, encrypted_files_dir: str | PathLike, log_dir: str | PathLike | None = None
    ):
        """
        Initialize the encrypted submission object.

        :param metadata_dir: Path to the metadata directory
        :param encrypted_files_dir: Path to the encrypted files directory
        """
        self.metadata_dir = Path(metadata_dir)
        self.encrypted_files_dir = Path(encrypted_files_dir)
        self.log_dir = Path(log_dir) if log_dir is not None else None

        self.metadata = SubmissionMetadata(self.metadata_dir / "metadata.json")

    @property
    def encrypted_files(self) -> dict[Path, SubmissionFileMetadata]:
        """
        The encrypted files linked in the metadata.

        :return: Dictionary of `local_file_path` -> `SubmissionFileMetadata` pairs.
        """
        retval = {}
        for file_path, file_metadata in self.metadata.files.items():
            encrypted_file_path = self.get_encrypted_file_path(self.encrypted_files_dir / file_path)

            retval[encrypted_file_path] = file_metadata

        return retval

    @property
    def submission_id(self) -> str:
        return self.metadata.content.submission_id

    def get_metadata_file_path_and_object_id(self) -> tuple[Path, str]:
        """
        :return: tuple with the `local_file_path` and s3_object_id of the metadata file
        """
        return Path(self.metadata.file_path), str(Path(self.submission_id) / "metadata" / self.metadata.file_path.name)

    def get_encrypted_files_and_object_id(self) -> dict[Path, str]:
        """
        :return Dictionary of `local_file_path` -> s3_object_id
        """
        retval = {}
        for local_file_path, file_metadata in self.encrypted_files.items():
            retval[local_file_path] = str(
                Path(self.submission_id) / "files" / self.get_encrypted_file_path(file_metadata.file_path)
            )
        return retval

    def get_log_files_and_object_id(self) -> dict[Path, str]:
        """
        :return Dictionary of `local_file_path` -> s3_object_id
        """
        retval = {}
        if self.log_dir is not None:
            log_dir = self.log_dir
            for dirpath, _dirnames, filenames in log_dir.walk():
                for filename in filenames:
                    local_file_path = dirpath / filename
                    retval[local_file_path] = str(
                        Path(self.submission_id) / "logs" / local_file_path.relative_to(log_dir)
                    )
        return retval

    @staticmethod
    def get_encrypted_file_path(file_path: str | PathLike) -> Path:
        """
        Return the path to the encrypted file based on the original file path,
        with additional extension'.c4gh'.
        """
        p = Path(file_path)
        return p.with_suffix(p.suffix + ".c4gh")

    @staticmethod
    def get_encryption_header_path(file_path: str | PathLike) -> Path:
        """
        Return the path to the encryption header file based on the original file path,
        with additional extension'.c4gh_header'.
        """
        p = Path(file_path)
        return p.with_suffix(p.suffix + ".c4gh_header")

    def decrypt(
        self,
        files_dir: str | PathLike,
        progress_log_file: str | PathLike,
        recipient_private_key: X25519PrivateKey,
    ) -> Submission:
        """
        Decrypt this encrypted submission with a private key using Crypt4Gh

        :param files_dir: Output directory of the decrypted files
        :param progress_log_file: Path to a log file to store the progress of the decryption process
        :param recipient_private_key: The private key which will be used for decryption
        :return: Submission instance
        """
        # Import here to avoid circular import issues
        from ..progress import FileProgressLogger  # noqa: PLC0415

        files_dir = Path(files_dir)

        if not files_dir.is_dir():
            self.__log.debug(
                "Creating decrypted submission files directory: %s...",
                files_dir,
            )
            files_dir.mkdir(mode=0o770, parents=False, exist_ok=False)

        progress_logger = FileProgressLogger[DecryptionState](log_file_path=progress_log_file)

        for encrypted_file_path, file_metadata in self.encrypted_files.items():
            logged_state = progress_logger.get_state(encrypted_file_path, file_metadata)
            self.__log.debug("state for %s: %s", encrypted_file_path, logged_state)

            decrypted_file_path = files_dir / file_metadata.file_path
            if not decrypted_file_path.parent.is_dir():
                decrypted_file_path.parent.mkdir(mode=0o770, parents=True, exist_ok=False)

            if (
                (logged_state is None)
                or not logged_state.get("decryption_successful", False)
                or logged_state.get("submission_id") != self.submission_id
                or not decrypted_file_path.is_file()
            ):
                self.__log.info(
                    "Decrypting file: '%s' -> '%s'",
                    str(encrypted_file_path),
                    str(decrypted_file_path),
                )

                try:
                    Crypt4GH.decrypt_file(encrypted_file_path, decrypted_file_path, recipient_private_key)

                    self.__log.info(f"Decryption complete for {str(encrypted_file_path)}. ")
                    progress_logger.set_state(
                        encrypted_file_path,
                        file_metadata,
                        state=DecryptionState(decryption_successful=True, submission_id=self.submission_id),
                    )
                except Exception as e:
                    self.__log.error("Decryption failed for '%s'", str(encrypted_file_path))

                    progress_logger.set_state(
                        encrypted_file_path,
                        file_metadata,
                        state=DecryptionState(
                            decryption_successful=False, errors=[str(e)], submission_id=self.submission_id
                        ),
                    )

                    raise e
            else:
                self.__log.info(
                    "File '%s' already decrypted in '%s'",
                    str(encrypted_file_path),
                    str(decrypted_file_path),
                )

        self.__log.info("File decryption completed.")

        return Submission(
            metadata_dir=self.metadata_dir,
            files_dir=files_dir,
        )

"""Command for downloading a submission."""

import logging
from functools import partial
from pathlib import Path
from typing import TYPE_CHECKING, Any

import click
import grz_common.cli as grzcli
from grz_common.models.s3 import S3Options
from grz_common.transfer import (
    ERROR_GRZ_CLI_VERSION,
    get_grzcli_version,
    get_metadata_upload_timestamp,
    get_upload_timing,
    init_s3_client,
)
from grz_common.utils.version_check import check_metadata_version_and_exit_if_needed
from grz_common.workers.worker import Worker
from grz_db.errors import AmbiguousCaseError, DuplicateInitialSubmissionError
from grz_db.models.submission import SubmissionDb, SubmissionStateEnum
from grz_pydantic_models.submission.metadata import GrzSubmissionMetadata

from ..commands import grzctl_configuration, inbox_option
from ..dbcontext import STEP_TRANSITIONS, DbContext
from ..models.config import GrzctlConfig
from .db.cli import get_submission_db_instance
from .inbox_resolution import require_inbox

if TYPE_CHECKING:
    from types_boto3_s3.client import S3Client
else:
    S3Client = Any

log = logging.getLogger(__name__)


def _reject_duplicate_initial(db: SubmissionDb, submission_id: str, metadata: GrzSubmissionMetadata) -> None:
    """Fail a submission whose case already has a QC-passed initial submission.

    Asking now only spares the download of the files of a submission that validation would reject
    anyway. Validation asks again, and the database indices stay the final authority: a competing
    initial submission can still pass basic QC in between.

    A duplicate is recorded as failing basic QC, as validation does. Recording that is best-effort,
    so that a failure to do so cannot replace the duplicate error, which is what the failure reason of
    the submission is taken from.

    A case that cannot be resolved does not stop the download, as it does not stop populate: the
    submission stays unlinked, and validation raises the error if it is still there.

    :raises DuplicateInitialSubmissionError: if the case already has a QC-passed initial submission.
    """
    submission = metadata.submission
    try:
        db.assert_no_duplicate_initial(
            submission_id,
            submitter_id=submission.submitter_id,
            local_case_id=submission.local_case_id,
            submission_type=submission.submission_type,
        )
    except AmbiguousCaseError as e:
        log.warning(f"{e} Could not check for a duplicate initial submission; continuing, validation asks again.")
    except DuplicateInitialSubmissionError as e:
        log.warning(f"{e} Failing basic QC for submission '{submission_id}' before downloading its files.")
        try:
            _ = db.modify_submission(submission_id, "basic_qc_passed", "false")
        except Exception:
            log.exception(f"Could not record the failed basic QC of submission '{submission_id}'.")
        raise


def _store_and_check_metadata(  # noqa: PLR0913
    db: SubmissionDb,
    submission_id: str,
    s3_options: S3Options,
    metadata: GrzSubmissionMetadata,
    *,
    populate: bool,
    force: bool,
) -> None:
    """Store the metadata and check it against the database, before any file is downloaded.

    Populating first stores what is known about the submission, so that a submission rejected
    here keeps its metadata, donors and case. A tanG that another submission holds fails while
    populating, because the database refuses it.
    """
    if populate:
        s3_client = init_s3_client(s3_options)
        submission_date = get_metadata_upload_timestamp(s3_client, s3_options.bucket, submission_id).date()
        db.populate(
            submission_id,
            metadata,
            submission_date,
            force=force,
            on_missing="create",
            keep_case_link=True,
        )
    _reject_duplicate_initial(db, submission_id, metadata)


def _record_upload_timing(db: SubmissionDb, s3_client: S3Client, bucket: str, submission_id: str) -> None:
    """Record the upload timing of a submission from the inbox's object listing.

    The timing lives only in that listing, which ``grzctl clean`` erases. It is auxiliary, so no error
    in getting or storing it fails the command: it is logged as a warning.

    :param db: Database that holds the submission.
    :param s3_client: boto3 S3 client pointed at the inbox bucket.
    :param bucket: Name of the inbox bucket.
    :param submission_id: Submission identifier.
    """
    try:
        timing = get_upload_timing(s3_client, bucket, submission_id)
        if timing is None:
            log.warning(f"The inbox lists no object of {submission_id}; its upload timing is not recorded.")
        else:
            with db.transaction() as session:
                for column, value in timing._asdict().items():
                    db.modify_submission(submission_id, column, value, session=session)
    except Exception as e:
        log.warning(f"Upload timing of {submission_id} not recorded: {e}")


def _record_grzcli_version(db: SubmissionDb, s3_client: S3Client, bucket: str, submission_id: str) -> None:
    """Record the grz-cli version that uploaded a submission, as the inbox's version file names it.

    Informational, so a failed read or write must not fail the command: it is logged as a warning and
    ``ERROR_GRZ_CLI_VERSION`` is recorded where the write still works.

    :param db: Database that holds the submission.
    :param s3_client: boto3 S3 client pointed at the inbox bucket.
    :param bucket: Name of the inbox bucket.
    :param submission_id: Submission identifier.
    """
    try:
        try:
            grz_cli_version = get_grzcli_version(s3_client, bucket, submission_id)
        except Exception as e:
            grz_cli_version = ERROR_GRZ_CLI_VERSION
            log.warning(f"Could not read the grz-cli version of {submission_id}: {e}")
        db.modify_submission(submission_id, "grz_cli_version", grz_cli_version)
    except Exception as e:
        log.warning(f"grz-cli version of {submission_id} not recorded: {e}")


@click.command()
@grzctl_configuration
@grzcli.submission_id
@grzcli.output_dir
@grzcli.threads
@grzcli.force
@grzcli.update_db
@inbox_option
@click.option(
    "--populate/--no-populate",
    default=True,
    help="Update the submission metadata with information from metadata.json and S3.",
)
def download(  # noqa: PLR0913, PLR0917
    configuration: GrzctlConfig,
    submission_id: str,
    output_dir: str,
    threads: int,
    force: bool,
    update_db: bool,
    inbox_name: str,
    populate: bool,
    **kwargs,
):
    """
    Download a submission from a GRZ.

    Downloaded metadata is stored within the `metadata` sub-folder of the submission output directory.
    Downloaded files are stored within the `encrypted_files` sub-folder of the submission output directory.

    With --update-db (the default), download records the inbox of the submission in the database.
    With --populate (also the default), it also fills the submission metadata in the database and
    records when the upload started and finished, which only the inbox knows until `grzctl clean` runs.
    It keeps a case link that exists, even with --force, so a link set with `db case relink` stays.
    If that timing cannot be read or stored, download logs a warning and carries on.
    With --no-update-db, download touches no database, and --populate only logs a warning.

    With --update-db, the metadata is stored (--populate) and checked before any file is downloaded:
    a submission whose tanG is already used, or whose case already has a QC-passed initial submission,
    fails right away, as it would later in validation.
    """
    submitter_id = submission_id.split("_", maxsplit=1)[0]
    resolved_inbox = require_inbox(
        configuration,
        submitter_id=submitter_id,
        submission_id=submission_id,
        inbox_name=inbox_name,
        db_service=get_submission_db_instance(db_url=configuration.db.database_url) if update_db else None,
        scan=True,
    )
    s3_options = configuration.inbox_target(submitter_id=submitter_id, inbox_name=resolved_inbox).s3
    bucket_name = s3_options.bucket
    inbox_desc = f"'{resolved_inbox}' (bucket '{bucket_name}')" if resolved_inbox != bucket_name else f"'{bucket_name}'"

    log.info(f"Starting download from inbox {inbox_desc}...")

    submission_dir_path = Path(output_dir)
    if not submission_dir_path.is_dir():
        log.debug("Creating submission directory %s", submission_dir_path)
        submission_dir_path.mkdir(mode=0o770, parents=False, exist_ok=False)

    worker_inst = Worker(
        metadata_dir=submission_dir_path / "metadata",
        files_dir=submission_dir_path / "files",
        log_dir=submission_dir_path / "logs",
        encrypted_files_dir=submission_dir_path / "encrypted_files",
        threads=threads,
    )

    with DbContext(
        configuration=configuration,
        submission_id=submission_id,
        start_state=SubmissionStateEnum.DOWNLOADING,
        end_state=SubmissionStateEnum.DOWNLOADED,
        transitions=STEP_TRANSITIONS,
        enabled=update_db,
    ) as db_context:
        db = db_context.db
        if update_db and db is None:
            raise RuntimeError("A DbContext that update_db enables holds the database.")

        worker_inst.download(
            s3_options,
            submission_id,
            force=force,
            metadata_version_check=lambda metadata_schema_version: check_metadata_version_and_exit_if_needed(
                s3_options,
                metadata_schema_version,
            ),
            on_metadata=(
                partial(_store_and_check_metadata, db, submission_id, s3_options, populate=populate, force=force)
                if db is not None
                else None
            ),
        )
        if db is not None:
            # Init S3 client
            s3_client = init_s3_client(s3_options)
            _record_grzcli_version(db, s3_client, s3_options.bucket, submission_id)
            if populate:
                submission_date = get_metadata_upload_timestamp(s3_client, s3_options.bucket, submission_id).date()
                metadata = worker_inst.parse_submission().metadata.content
                db.populate(
                    submission_id,
                    metadata,
                    submission_date,
                    force=force,
                    on_missing="create",
                    keep_case_link=True,
                )
                _record_upload_timing(db, s3_client, s3_options.bucket, submission_id)
            # The download knows the inbox, so record it.
            # Commands and the decryption key lookup can then find the submission without
            # being told the inbox again.
            # The DbContext has already refused a submission that the database lacks.
            log.info(f"Recording inbox {resolved_inbox} for submission {submission_id}...")
            db.set_submission_inbox(submission_id, resolved_inbox)
        elif populate:
            log.warning("Not populating the submission metadata in the database, because of --no-update-db.")

    log.info("Download finished!")

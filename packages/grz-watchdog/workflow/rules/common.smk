import datetime
import math
import os
import shutil
import sys
import tempfile
from operator import itemgetter
from os import PathLike
from typing import Literal

import humanfriendly
import yaml
from grz_common.models.base import get_secret_value
from grz_db.models.submission import SubmissionDb
from grz_pydantic_models.submission.metadata import GrzSubmissionMetadata
from snakemake.iocontainers import InputFiles, Wildcards

# the helpers that the scripts of the workflow share
sys.path.append(os.path.join(workflow.basedir, "scripts"))
import shared

WORKFLOW_START = datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds")


def get_inbox_s3_details(submitter_id, inbox):
    """Get S3 details for a specific inbox from the parsed grzctl config."""
    entry = _grzctl_cfg.leistungserbringer[str(submitter_id)]
    bucket_cfg = entry.inbox_buckets[inbox]
    endpoint_url = (
        str(bucket_cfg.endpoint_url).rstrip("/") if bucket_cfg.endpoint_url else ""
    )
    bucket = bucket_cfg.bucket or inbox
    access_key = bucket_cfg.access_key or ""
    secret = get_secret_value(bucket_cfg.secret) or ""
    return endpoint_url, bucket, access_key, secret


def secret_envvars_missing_from_file(grzctl_config_path) -> list[str]:
    """
    Name the environment variables that must provide the secrets that the grzctl config file leaves out.

    This covers the S3 credentials of every inbox, archive and the interrogation bucket,
    and the Prüfbericht client secret.
    grzctl reads each config field from an environment variable as well, whose name pydantic-settings
    derives from the field's path, e.g. GRZ_LEISTUNGSERBRINGER__<LE>__INBOX_BUCKETS__<INBOX>__SECRET.
    Passphrases are not covered, since a key without a passphrase needs none.
    """
    with open(grzctl_config_path) as f:
        file_config = yaml.safe_load(f)

    secret_paths = [
        ("leistungserbringer", submitter_id, "inbox_buckets", inbox, field)
        for submitter_id, inbox in ALL_INBOX_PAIRS
        for field in ("access_key", "secret")
    ]
    secret_paths += [
        ("archives", archive, "s3", field)
        for archive in ("consented", "non_consented", "interrogation")
        for field in ("access_key", "secret")
    ]
    secret_paths.append(("pruefbericht", "client_secret"))

    def in_file(path):
        value = file_config
        for key in path:
            if not isinstance(value, dict):
                return False
            # YAML reads an unquoted LE id as an int
            value = {str(k): v for k, v in value.items()}.get(key)
        return value not in (None, "")

    return [
        "GRZ_" + "__".join(path).upper() for path in secret_paths if not in_file(path)
    ]


def cleanup_stale_temp_outputs():
    """
    For use with the `onerror` hook: Make sure to remove relevant temp files (scan_inbox and sync_db_from_inbox outputs),
    so subsequent runs are forced to re-run scan_inbox and sync_db_from_inbox (if they need their outputs).

    For example, this covers the following case where:
     - invalid submission A is processed, the workflow fails, is terminated (but the temp files aren't removed automatically)
     - a subsequent valid submission B is processed, which needs to re-run scan_inbox and sync_db_from_inbox, otherwise submission B can't be found because the old scan_inbox / sync_db_from_inbox outputs may only include submission A.
    """
    from snakemake.logging import logger

    logger.info("Checking for stale temporary state files...")
    relevant_temp_outputs = [
        str(rules.scan_inbox.output.submissions),
        str(rules.sync_db_from_inbox.output.marker),
        # Snakemake keeps this checkpoint output, so the next batch run would reuse the old batch.
        str(rules.select_submissions.output.submissions_batch),
    ]
    if hasattr(rules, "daemon_keepalive"):
        relevant_temp_outputs.append(str(rules.daemon_keepalive.output.marker))

    paths_to_check = set()

    for template in relevant_temp_outputs:
        for submitter_id, inbox in ALL_INBOX_PAIRS:
            path = template.format(submitter_id=submitter_id, inbox=inbox)
            paths_to_check.add(path)

    for path in paths_to_check:
        path = Path(path)
        if path.exists():
            logger.info(f"Removing stale file: {path}")
            try:
                if path.is_dir():
                    shutil.rmtree(path)
                else:
                    path.unlink()
            except OSError as e:
                logger.error(f"Failed to remove {path}: {e}")
    logger.debug("Cleanup stale temp outputs done")


def read_outcome(outcome_file) -> list[str]:
    """
    Read the outcome of `grzctl process`, see the checkpoint process:
    'with_qc', 'without_qc', or 'rejected' followed by the failure reason.
    """
    return Path(outcome_file).read_text().split()


def report_rejected_submissions():
    """
    For use with the `onsuccess` and `onerror` hooks: name the submissions that this run rejected.
    A rejection does not fail the run, so the end of the log is where an operator finds it.
    The hooks also run after a failed run, which does not reach the rule rejections.
    """
    from snakemake.logging import logger

    for rejected_at, _, _, submission_id, failure_reason, log in shared.rejections(
        str(rules.process.output.outcome), str(rules.process.log.stderr)
    ):
        # both are UTC timestamps in ISO 8601, which sort by time
        if rejected_at >= WORKFLOW_START:
            logger.warning(
                f"REJECTED: submission {submission_id} ({failure_reason}), see {log}"
            )


## RULE INPUT FUNCTIONS


def all_pending_submissions(wildcards: Wildcards):
    batch_file = checkpoints.select_submissions.get().output["submissions_batch"]
    with open(batch_file) as f:
        targets = [line.strip() for line in f if line.strip()]
    return targets


def monitoring_targets(wildcards=None):
    """
    The marker of today's monitoring report, or nothing if no monitoring sheet is configured.
    The date is in UTC, like the month ends of the report.
    """
    if not MONITORING_URL:
        return []
    today = datetime.datetime.now(datetime.UTC).date().isoformat()
    return [rules.report_monitoring.output.marker.format(date=today)]


def get_cleanup_prerequisite(wildcards: Wildcards):
    """
    Determines the prerequisite for the 'clean' rule.
    - If the submission was selected for detailed QC, it depends on the processed QC results.
    - Otherwise, also for a rejected submission, it depends directly on the outcome of `grzctl process`.
    """
    if wildcards.qc_status == "with_qc":
        return rules.process_qc_results.output.marker.format(**wildcards)
    return rules.process.output.outcome.format(**wildcards)


def get_final_submission_target(wildcards: Wildcards):
    """
    Pick the target of a submission from the outcome of `grzctl process`.
    Asking the checkpoint for it makes Snakemake run `grzctl process` first.
    """
    outcome_file = checkpoints.process.get(
        submitter_id=wildcards.submitter_id,
        inbox=wildcards.inbox,
        submission_id=wildcards.submission_id,
    ).output.outcome
    outcome = read_outcome(outcome_file)[0]

    if outcome == "rejected":
        return rules.finalize_fail.output.target.format(
            submitter_id=wildcards.submitter_id,
            inbox=wildcards.inbox,
            submission_id=wildcards.submission_id,
            qc_status="without_qc",
        )

    # "with_qc" or "without_qc"
    return rules.finalize_success.output.target.format(
        submitter_id=wildcards.submitter_id,
        inbox=wildcards.inbox,
        submission_id=wildcards.submission_id,
        qc_status=outcome,
    )


def get_failed_finalize_inputs(wildcards: Wildcards):
    """Input function for the failure endpoint to conditionally add cleanup."""
    inputs = {
        "grzctl_config_path": ancient(GRZCTL_CONFIG_PATH),
        "outcome": rules.process.output.outcome,
    }
    if config.get("on-failed-validation", "do-nothing") == "cleanup":
        inputs["clean_results"] = rules.clean.output.clean_results
    return inputs


## PARAMETER / HELPER FUNCTIONS


def get_endpoint_url(wildcards: Wildcards, input: InputFiles) -> str:
    """
    Get the endpoint URL for the inbox from the unified grzctl config.
    """
    submitter_id = wildcards.submitter_id
    inbox = wildcards.inbox
    endpoint_url, _, _, _ = get_inbox_s3_details(submitter_id, inbox)
    return endpoint_url


def get_s3_bucket(wildcards: Wildcards, input: InputFiles) -> str:
    """
    Get the S3 bucket name for the inbox from the unified grzctl config.
    """
    submitter_id = wildcards.submitter_id
    inbox = wildcards.inbox
    _, bucket, _, _ = get_inbox_s3_details(submitter_id, inbox)
    return bucket


def get_s3_metadata_key(wildcards: Wildcards) -> str:
    """
    Get the key pointing to the metadata.json file in S3.

    Args:
        wildcards: Wildcards with attributes `inbox` and `submission_id`

    Returns:
        A string with the S3 key pointing to the metadata.json file,
        i.e., "{submission_id}/metadata/metadata.json"
    """
    return f"{wildcards.submission_id}/metadata/metadata.json"


def register_s3_access_key(
    wildcards: Wildcards, input: InputFiles
) -> Literal["success"]:
    """
    Export the S3 access key in the environment as AWS_ACCESS_KEY_ID.

    The access key comes from the grzctl config, where environment variables can override it.

    Args:
        wildcards: Wildcards with submitter_id and inbox attributes.
        input: Unused.

    Returns:
        "success" if the access key was registered, else raises ValueError.

    Raises:
        ValueError: If no S3 access key is found.
    """
    _, _, access_key, _ = get_inbox_s3_details(wildcards.submitter_id, wildcards.inbox)
    if not access_key:
        raise ValueError("No S3 access_key found.")
    os.environ["AWS_ACCESS_KEY_ID"] = access_key
    return "success"


def register_s3_secret(wildcards: Wildcards, input: InputFiles) -> Literal["success"]:
    """
    Export the S3 secret in the environment as AWS_SECRET_ACCESS_KEY.

    The secret comes from the grzctl config, where environment variables can override it.

    Args:
        wildcards: Wildcards with submitter_id and inbox attributes.
        input: Unused.

    Returns:
        "success" if the access key was registered, else raises ValueError.

    Raises:
        ValueError: If no S3 secret is found.
    """
    _, _, _, secret = get_inbox_s3_details(wildcards.submitter_id, wildcards.inbox)
    if not secret:
        raise ValueError("No S3 secret found.")
    os.environ["AWS_SECRET_ACCESS_KEY"] = secret
    return "success"


def get_qc_workflow_revision(wildcards: Wildcards) -> str:
    return config["qc"]["revision"]


def get_qc_workflow_references_directory() -> str:
    return directory(config["qc"].get("reference_directory", "<resources>/references"))


def get_qc_submission_basepath(wildcards: Wildcards) -> str:
    """
    Get the directory that `grzctl process` writes the decrypted files and the metadata of a submission to,
    if the submission is selected for detailed QC.
    """
    return os.path.join(_grzctl_cfg.detailed_qc.local_storage, wildcards.submission_id)


def get_prepare_qc_nextflow_extra_params(wildcards: Wildcards, input, output):
    extra = config.get("qc", {}).get("prepare-qc", {}).get("extra", "")
    return f"-resume {extra}"


def get_run_qc_nextflow_extra_params(wildcards: Wildcards, input, output):
    extra = config.get("qc", {}).get("run-qc", {}).get("extra", "")
    return f"-resume {extra}"


def get_prepare_qc_nextflow_configs(wildcards: Wildcards):
    config_paths = config.get("qc", {}).get("prepare-qc", {}).get("configs", [])
    if not config_paths:
        return ""
    return " ".join([f"-c {os.path.abspath(p)}" for p in config_paths])


def get_prepare_qc_nextflow_profiles(wildcards: Wildcards):
    profiles = config.get("qc", {}).get("prepare-qc", {}).get("profiles", ["conda"])
    return ",".join(profiles)


def get_run_qc_nextflow_configs(wildcards: Wildcards):
    config_paths = config.get("qc", {}).get("run-qc", {}).get("configs", [])
    if not config_paths:
        return ""
    return " ".join([f"-c {os.path.abspath(p)}" for p in config_paths])


def get_run_qc_nextflow_profiles(wildcards: Wildcards):
    profiles = config.get("qc", {}).get("run-qc", {}).get("profiles", ["conda"])
    return ",".join(profiles)


def get_nextflow_tmpdir(wildcards: Wildcards) -> str:
    return config.get("qc", {}).get("tmpdir", tempfile.gettempdir())


## RESOURCE ESTIMATION FUNCTIONS


def parse_metadata(metadata_path: PathLike | str) -> GrzSubmissionMetadata:
    with open(metadata_path) as f:
        json_str = f.read()
        metadata: GrzSubmissionMetadata = GrzSubmissionMetadata.model_validate_json(
            json_str
        )
    return metadata


def dataset_size(metadata: GrzSubmissionMetadata) -> int:
    bytes = 0
    for donor in metadata.donors:
        for lab_datum in donor.lab_data:
            if sequence_data := lab_datum.sequence_data:
                for file in sequence_data.files:
                    bytes += file.file_size_in_bytes
    return bytes


def estimate_process_disk(wildcards: Wildcards, input: InputFiles) -> str:
    """
    Estimate the disk space that `grzctl process` needs.

    It streams the files and only writes a decrypted copy to `detailed_qc.local_storage`
    while it expects the submission to be selected for detailed QC.
    Without a selection, it writes none.

    Args:
        wildcards: Unused.
        input: InputFiles with attribute `metadata` pointing to the metadata.json file.

    Returns:
        A humanfriendly string to be used with snakemake's "disk"
        resource (not "disk_mb"!)
    """
    if _grzctl_cfg.detailed_qc.target_percentage <= 0:
        return humanfriendly.format_size(0)
    bytes = dataset_size(parse_metadata(input.metadata))
    return humanfriendly.format_size(bytes)


# if snakemake runtime is given as an int, will be interpreted as _minutes_
def estimated_processing_time_in_minutes(
    data_size_in_bytes: int, processing_speed_in_mb_per_s: int
) -> int:
    if processing_speed_in_mb_per_s <= 0:
        raise ValueError("processing_speed_in_mb_per_s must be positive")
    bytes_per_second = processing_speed_in_mb_per_s * 1024**2
    bytes_per_minute = float(bytes_per_second) * 60
    minutes = int(math.ceil(data_size_in_bytes / bytes_per_minute))
    return minutes


def estimate_process_runtime(wildcards: Wildcards, input: InputFiles) -> int:
    return estimated_processing_time_in_minutes(
        dataset_size(parse_metadata(input.metadata)),
        config["estimates"]["speed"]["process"],
    )


def qc_dataset_size(wildcards: Wildcards) -> int:
    """
    Sum the file sizes of a submission selected for detailed QC.
    The metadata comes from `grzctl process`, so it is not an input file of the workflow.
    """
    metadata_path = os.path.join(
        get_qc_submission_basepath(wildcards), "metadata", "metadata.json"
    )
    return dataset_size(parse_metadata(metadata_path))


def estimate_qc_runtime(wildcards: Wildcards) -> int:
    return estimated_processing_time_in_minutes(
        qc_dataset_size(wildcards), config["estimates"]["speed"]["qc"]
    )


def estimate_qc_disk(wildcards: Wildcards) -> str:
    return humanfriendly.format_size(qc_dataset_size(wildcards) * 6)


def estimate_qc_memory(wildcards: Wildcards) -> str:
    return "60G"

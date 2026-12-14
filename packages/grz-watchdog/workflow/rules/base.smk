import os
from snakemake.io import temp, directory, touch


rule init_db:
    """
    Initialize the submission database if it doesn't yet exist.
    """
    input:
        grzctl_config_path=GRZCTL_CONFIG_PATH,
    output:
        marker=touch("<results>/db/init.marker"),
    log:
        stdout="<logs>/db/init.stdout.log",
        stderr="<logs>/db/init.stderr.log",
    priority: 2
    resources:
        db_handles=1,
    script:
        "../scripts/init_db.sh"


rule scan_inbox:
    """
    Scan an inbox for new submissions.
    """
    input:
        grzctl_config_path=GRZCTL_CONFIG_PATH,
    output:
        submissions=temp("<results>/scan_inbox/{submitter_id}/{inbox}/submissions.json"),
    log:
        stdout="<logs>/scan_inbox/{submitter_id}/{inbox}.stdout.log",
        stderr="<logs>/scan_inbox/{submitter_id}/{inbox}.stderr.log",
    benchmark:
        "<benchmarks>/scan_inbox/{submitter_id}/{inbox}/benchmark.tsv"
    priority: 2
    script:
        "../scripts/scan_inbox.py"


rule sync_db_from_inbox:
    """
    Scan an inbox and register all new/updated submissions in the database.
    Sets state to 'uploading' or 'uploaded' mirroring S3 status, and transitions
    'uploading' → 'uploaded' when an upload completes.
    Runs once per inbox per workflow cycle (temp output is cleaned up on completion).
    """
    input:
        grzctl_config_path=GRZCTL_CONFIG_PATH,
        db_initialized=ancient(rules.init_db.output.marker),
    output:
        marker=touch(
            temp("<results>/sync_db_from_inbox/{submitter_id}/{inbox}/synced.marker")
        ),
    log:
        stdout="<logs>/{submitter_id}/{inbox}/sync_db_from_inbox.stdout.log",
        stderr="<logs>/{submitter_id}/{inbox}/sync_db_from_inbox.stderr.log",
    priority: 2
    resources:
        db_handles=1,
    script:
        "../scripts/sync_db_from_inbox.sh"


checkpoint select_submissions:
    """
    Determine which submissions are to be processed.
    """
    input:
        scans=expand(
            "<results>/scan_inbox/{submitter}/{inbox}/submissions.json",
            zip,
            submitter=map(itemgetter(0), ALL_INBOX_PAIRS),
            inbox=map(itemgetter(1), ALL_INBOX_PAIRS),
        ),
        synced=expand(
            rules.sync_db_from_inbox.output.marker,
            zip,
            submitter_id=map(itemgetter(0), ALL_INBOX_PAIRS),
            inbox=map(itemgetter(1), ALL_INBOX_PAIRS),
        ),
        grzctl_config_path=GRZCTL_CONFIG_PATH,
    output:
        submissions_batch=temp("<results>/select_submissions/pending_batch.txt"),
    log:
        stdout="<logs>/select_submissions.stdout.log",
        stderr="<logs>/select_submissions.stderr.log",
    priority: 2
    params:
        batch_limit=config["batch"].get("limit", None),
    script:
        "../scripts/select_submissions.py"


rule report_monitoring:
    """
    Send the per-LE numbers of the running month and the one before to the GRZ monitoring sheet,
    at most once a day. Sending a month again replaces its numbers in the sheet.
    Best effort: an unreachable intake must not stop the processing, so a failed report only
    logs a warning. The numbers are cumulative, so the next report carries them.
    """
    input:
        grzctl_config_path=GRZCTL_CONFIG_PATH,
    output:
        marker=touch("<results>/monitoring/{date}.reported"),
    log:
        stdout="<logs>/monitoring/{date}.stdout.log",
        stderr="<logs>/monitoring/{date}.stderr.log",
    resources:
        db_handles=1,
    params:
        url=MONITORING_URL,
    shell:
        """
        if ! grzctl --config {input.grzctl_config_path} report monitoring --url {params.url:q} >{log.stdout} 2>{log.stderr}; then
            echo "The monitoring report of {wildcards.date} failed, see {log.stderr}" >&2
        fi
        """


rule rejections:
    """
    Keep a table of the submissions that `grzctl process` rejected, see the checkpoint process.
    Long format: one row per rejection. A row that the table already has is not added again.
    The rule reads the outcomes of all submissions, not only those of this batch.
    So the table also gains the rejections of runs that do not update it, such as the run of a single submission.
    """
    input:
        submissions=all_pending_submissions,
    output:
        table=update("<results>/rejected.tsv"),
    log:
        stdout="<logs>/rejections.stdout.log",
        stderr="<logs>/rejections.stderr.log",
    priority: 3
    params:
        outcome=lambda wildcards: str(rules.process.output.outcome),
        process_log=lambda wildcards: str(rules.process.log.stderr),
    script:
        "../scripts/rejections.py"


rule pending:
    default_target: True
    input:
        all_pending_submissions,
        monitoring_targets,
        rules.rejections.output.table,
    priority: 3


rule metadata:
    """
    Fetch a submission's metadata from the target S3 bucket.
    Useful for estimating resource usage.
    """
    input:
        grzctl_config_path=GRZCTL_CONFIG_PATH,
    output:
        metadata=temp(
            "<results>/{submitter_id}/{inbox}/{submission_id}/metadata/metadata.json"
        ),
    log:
        stdout="<logs>/{submitter_id}/{inbox}/{submission_id}/download.metadata.stdout.log",
        stderr="<logs>/{submitter_id}/{inbox}/{submission_id}/download.metadata.stderr.log",
    priority: 1
    params:
        s3_access_key=register_s3_access_key,
        s3_secret=register_s3_secret,
        s3_bucket=get_s3_bucket,
        s3_metadata_key=get_s3_metadata_key,
        s3_endpoint_url=get_endpoint_url,
    shell:
        """
        (
            s5cmd --endpoint-url {params.s3_endpoint_url} cp s3://{params.s3_bucket}/{params.s3_metadata_key} {output.metadata}
        ) >{log.stdout} 2>{log.stderr}
        """


checkpoint process:
    """
    Run a submission through `grzctl process`:
    validate, re-encrypt and archive it in one streaming pass, then submit its Prüfbericht.
    The outcome tells how the workflow goes on:
    - 'rejected' and the failure reason if `grzctl process` failed for a reason that the LE has to act on,
    - 'with_qc' if the submission was selected for detailed QC,
    - 'without_qc' otherwise.
    Any other failure fails the rule, and a rerun resumes the submission.
    """
    input:
        grzctl_config_path=ancient(GRZCTL_CONFIG_PATH),
        metadata=rules.metadata.output.metadata,
    output:
        outcome="<results>/{submitter_id}/{inbox}/{submission_id}/outcome",
    log:
        stdout="<logs>/{submitter_id}/{inbox}/{submission_id}/process.stdout.log",
        stderr="<logs>/{submitter_id}/{inbox}/{submission_id}/process.stderr.log",
    benchmark:
        "<benchmarks>/process/{submitter_id}/{inbox}/{submission_id}/benchmark.tsv"
    priority: 1
    threads: 4
    resources:
        disk=estimate_process_disk,
        runtime=estimate_process_runtime,
        db_handles=1,
    params:
        # Not an output: Snakemake would delete the progress logs of a failed run, which a rerun resumes from.
        output_dir=lambda wildcards, output: Path(output.outcome).parent / "process",
        custom_ca_cert=lambda _: (
            "/workdir/config/cert.pem"
            if os.environ.get("GRZ_PRUEFBERICHT_MOCK", False)
            else ""
        ),
    script:
        "../scripts/process.sh"


rule setup_qc_workflow:
    output:
        workflow_dir=directory("<resources>/GRZ_QC_Workflow/"),
        pipeline="<resources>/GRZ_QC_Workflow/main.nf",
    log:
        stdout="<logs>/qc/setup_qc_workflow.stdout.log",
        stderr="<logs>/qc/setup_qc_workflow.stderr.log",
    priority: 0
    params:
        revision=get_qc_workflow_revision,
    shell:
        """
        (
            git clone https://github.com/BfArM-MVH/GRZ_QC_Workflow.git {output.workflow_dir}
            pushd {output.workflow_dir}
            git reset --hard {params.revision}
            popd
        ) >{log.stdout} 2>{log.stderr}
        """


qc_prepare_references_mode = (
    config.get("qc", {}).get("prepare-qc", {}).get("mode", "download")
)
if qc_prepare_references_mode == "download":

    rule download_qc_workflow_references:
        output:
            references_dir=get_qc_workflow_references_directory(),
            launch_dir=directory("<resources>/shared_qc_launchdir"),
        priority: 0
        resources:
            disk="50G",
        shell:
            """
            mkdir -p {output.references_dir}
            pushd {output.references_dir}
            wget --recursive --no-parent -nH --cut-dirs=3 -R "index.html*" https://www.cmm.in.tum.de/public/grz/reference/
            popd
            mkdir -p {output.launch_dir}
            """

else:

    rule prepare_qc_workflow_references:
        input:
            # marked as ancient so as not to re-generate references if not needed
            # if you need to re-generate references, you can delete the references directory manually
            workflow_dir=ancient(rules.setup_qc_workflow.output.workflow_dir),
            pipeline=ancient(rules.setup_qc_workflow.output.pipeline),
            custom_configs=lambda wc: config.get("qc", {})
            .get("prepare-qc", {})
            .get("configs", []),
        output:
            references_dir=get_qc_workflow_references_directory(),
            launch_dir=directory("<resources>/shared_qc_launchdir"),
            work_dir=temp(directory("<resources>/prepare_qc_workflow/work")),
        log:
            stdout="<logs>/qc/prepare_qc_workflow_references.stdout.log",
            stderr="<logs>/qc/prepare_qc_workflow_references.stderr.log",
        benchmark:
            "<benchmarks>/prepare_qc_workflow_references/benchmark.tsv"
        priority: 0
        handover: True
        threads: 1
        resources:
            mem="90G",
            disk="60G",
            runtime="3h",
            tmpdir=get_nextflow_tmpdir,
        params:
            profiles=get_prepare_qc_nextflow_profiles,
            configs=get_prepare_qc_nextflow_configs,
            extra=get_prepare_qc_nextflow_extra_params,
        script:
            "../scripts/prepare_qc.sh"


rule qc:
    """
    Perform QC on a submission using the QC nextflow pipeline.
    It reads the decrypted files that `grzctl process` wrote for a submission selected for detailed QC.
    """
    input:
        outcome=rules.process.output.outcome,
        grzctl_config_path=ancient(GRZCTL_CONFIG_PATH),
        workflow_dir=ancient(rules.setup_qc_workflow.output.workflow_dir),
        pipeline=ancient(rules.setup_qc_workflow.output.pipeline),
        reference_path=get_qc_workflow_references_directory(),
        custom_configs=lambda wc: config.get("qc", {})
        .get("run-qc", {})
        .get("configs", []),
    output:
        out_dir=temp(
            directory("<results>/{submitter_id}/{inbox}/{submission_id}/qc/out")
        ),
        work_dir=temp(
            directory("<results>/{submitter_id}/{inbox}/{submission_id}/qc/work")
        ),
        marker=touch(
            "<results>/{submitter_id}/{inbox}/{submission_id}/qc/success.marker"
        ),
    log:
        stdout="<logs>/{submitter_id}/{inbox}/{submission_id}/qc.stdout.log",
        stderr="<logs>/{submitter_id}/{inbox}/{submission_id}/qc.stderr.log",
    benchmark:
        "<benchmarks>/qc/{submitter_id}/{inbox}/{submission_id}/benchmark.tsv"
    priority: 0
    handover: True
    resources:
        runtime=estimate_qc_runtime,
        mem=estimate_qc_memory,
        disk=estimate_qc_disk,
        tmpdir=get_nextflow_tmpdir,
        db_handles=1,
    params:
        submission_basepath=get_qc_submission_basepath,
        profiles=get_run_qc_nextflow_profiles,
        configs=get_run_qc_nextflow_configs,
        extra=get_run_qc_nextflow_extra_params,
    script:
        "../scripts/run_qc.sh"


rule process_qc_results:
    """
    Store the results of the detailed QC in the database.
    Then remove the decrypted files of the submission, which only the detailed QC needs.
    """
    input:
        qc_results=rules.qc.output.out_dir,
        qc_done=rules.qc.output.marker,
        grzctl_config_path=ancient(GRZCTL_CONFIG_PATH),
    output:
        marker=touch(
            "<results>/{submitter_id}/{inbox}/{submission_id}/qc/processed.marker"
        ),
    log:
        stdout="<logs>/{submitter_id}/{inbox}/{submission_id}/process_qc_results/stdout.log",
        stderr="<logs>/{submitter_id}/{inbox}/{submission_id}/process_qc_results/stderr.log",
    priority: 1
    params:
        report_csv=lambda wildcards, input: Path(input.qc_results) / "report.csv",
        qc_workflow_version=lambda wildcards: config["qc"]["revision"],
        submission_basepath=get_qc_submission_basepath,
    script:
        "../scripts/process_qc_results.sh"


rule clean:
    """
    Clean up a submission once `grzctl process` and, if selected, the detailed QC are done, or after a rejection.
    This entails removing the data from the inbox S3 bucket.
    It will, however, leave the respective metadata.json in place to prevent an LE from uploading the same
    submission_id multiple times.
    """
    input:
        grzctl_config_path=ancient(GRZCTL_CONFIG_PATH),
        ready_marker=get_cleanup_prerequisite,
    output:
        clean_results="<results>/{submitter_id}/{inbox}/{submission_id}/clean/{qc_status}",
    log:
        stdout="<logs>/{submitter_id}/{inbox}/{submission_id}/clean/{qc_status}.stdout.log",
        stderr="<logs>/{submitter_id}/{inbox}/{submission_id}/clean/{qc_status}.stderr.log",
    benchmark:
        "<benchmarks>/clean/{submitter_id}/{inbox}/{submission_id}/{qc_status}/benchmark.tsv"
    priority: 2
    resources:
        db_handles=1,
    params:
        mode=config.get("auto-cleanup", "none"),
    script:
        "../scripts/clean.sh"


rule finalize_fail:
    """
    Target rule for each _rejected_ submission.
    """
    input:
        unpack(get_failed_finalize_inputs),
    output:
        target=touch(
            "<results>/{submitter_id}/{inbox}/{submission_id}/target/failed_validation.{qc_status}"
        ),
    log:
        stdout="<logs>/{submitter_id}/{inbox}/{submission_id}/finalize_fail/{qc_status}.stdout.log",
        stderr="<logs>/{submitter_id}/{inbox}/{submission_id}/finalize_fail/{qc_status}.stderr.log",
    priority: 1
    resources:
        db_handles=1,
    script:
        "../scripts/finalize_fail.sh"


rule finalize_success:
    """
    Target rule for each _valid_ submission.
    This explicitly states what needs to happen (which inputs are required)
    in order for a submission to be considered "finished".
    Will update the submission status in the database accordingly.
    """
    input:
        clean_results=rules.clean.output.clean_results,
        grzctl_config_path=ancient(GRZCTL_CONFIG_PATH),
    output:
        target="<results>/{submitter_id}/{inbox}/{submission_id}/target/{qc_status}",
    log:
        stdout="<logs>/{submitter_id}/{inbox}/{submission_id}/finalize_success/{qc_status}.stdout.log",
        stderr="<logs>/{submitter_id}/{inbox}/{submission_id}/finalize_success/{qc_status}.stderr.log",
    priority: 1
    resources:
        db_handles=1,
    shell:
        """
        (
            CLEANED=$(cat {input.clean_results})
            if [[ "$CLEANED" == "true" ]]; then
                echo "Submission {wildcards.submission_id} successfully finalized ({wildcards.qc_status})." >{output.target}
            else
                echo "Submission {wildcards.submission_id} failed to finalize ({wildcards.qc_status})." >{output.target}
                exit 1
            fi
            grzctl --config {input.grzctl_config_path} db submission update {wildcards.submission_id} finished
        ) >{log.stdout} 2>{log.stderr}
        """


rule process_submission:
    input:
        get_final_submission_target,
        grzctl_config_path=GRZCTL_CONFIG_PATH,
    output:
        touch("<results>/{submitter_id}/{inbox}/{submission_id}/processed"),
    priority: 3

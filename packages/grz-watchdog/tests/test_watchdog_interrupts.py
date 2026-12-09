# packages/grz-watchdog/tests/test_watchdog_interrupts.py

import queue
import subprocess
import threading
import time
from pathlib import Path

import pytest

from .conftest import (
    BUCKET_NONCONSENTED,
    CONTAINER_RUNTIME,
    FORCE_QC_ENV,
    GRZ_WATCHDOG_CONTAINER_NAME,
    INBOX,
    QC_LOCAL_STORAGE,
    REJECTING_PRUEFBERICHT_API_ENV,
    SUBMITTER_ID,
    BaseTest,
    _create_variant_submission,
    run_in_container,
)


def log_consumer(process_stdout, log_queue, stop_event):
    """Utility to consume log lines from a process in a separate thread."""
    try:
        for line in iter(process_stdout.readline, ""):
            if stop_event.is_set():
                break
            log_queue.put(line)
    finally:
        process_stdout.close()


@pytest.mark.usefixtures("container_test_env")
class TestWorkflowResumption(BaseTest):
    """Tests for workflow resumability after interruptions."""

    def test_resumability_after_qc_interrupt(self, test_data_dir: Path, tmp_path: Path, project_root: Path):
        """
        Tests that a workflow interrupted during QC resumes from QC, without processing the submission again.
        """
        test_data_dir = Path(test_data_dir) / "wgs_lr"
        submission_dir, submission_id = _create_variant_submission(
            test_data_dir, "interrupt-qc-test", tmp_path, initial=True
        )
        self._submit_data(submission_dir)

        # to have a more reliable interrupt window, try to delay nextflow scripts by inserting `sleep` pre-script execution
        slow_qc_params_host = project_root / "packages/grz-watchdog/tests/config/slow_qc.nextflow_params.yaml"
        slow_qc_params_container = "/tmp/slow_qc.nextflow_params.yaml"
        subprocess.run(
            [
                CONTAINER_RUNTIME,
                "cp",
                str(slow_qc_params_host),
                f"{GRZ_WATCHDOG_CONTAINER_NAME}:{slow_qc_params_container}",
            ],
            check=True,
        )

        config_overrides = {
            "auto-cleanup": "inbox",
            "qc": {"run-qc": {"extra": f"-params-file {slow_qc_params_container}"}},
        }

        final_target = f"results/{SUBMITTER_ID}/{INBOX}/{submission_id}/processed"
        snakemake_cmd = self._build_snakemake_cmd(final_target, cores=2, config_overrides=config_overrides)

        process_to_interrupt = None
        log_thread = None
        stop_log_thread = threading.Event()

        try:
            # run workflow until we see QC is running, then interrupt
            print(f"\nStarting workflow for {submission_id}, will interrupt during QC")
            process_to_interrupt = self.start_background_process(snakemake_cmd, env=FORCE_QC_ENV)
            log_queue = queue.Queue()
            log_thread = threading.Thread(
                target=log_consumer, args=(process_to_interrupt.stdout, log_queue, stop_log_thread)
            )
            log_thread.start()

            qc_started = False
            timeout = 180
            start_time = time.time()
            while time.time() - start_time < timeout:
                try:
                    line = log_queue.get(timeout=2)
                    print(line, end="")
                    if "rule qc:" in line:
                        print("\nQC started. Trying forceful interrupt.")
                        self.stop_background_process(process_to_interrupt, force=True)
                        qc_started = True
                        break
                except queue.Empty:
                    if process_to_interrupt.poll() is not None:
                        while not log_queue.empty():
                            print(log_queue.get_nowait(), end="")
                        pytest.fail("Snakemake process exited prematurely before QC started.")

            assert qc_started, f"QC did not start within {timeout} seconds."

            # make sure post-interrupt state is as expected
            print("\nVerifying state after interruption")
            run_in_container("test", "-d", f"{QC_LOCAL_STORAGE}/{submission_id}/files")
            print("OK: The decrypted files for the detailed QC were preserved.")
            try:
                self._verify_db_state(submission_id, expected_state="QCing")
                print("OK: Database state is 'QCing'.")
            except AssertionError:
                self._verify_db_state(submission_id, expected_state="Error")
                print("OK: Database state is 'Error' after interruption.")

            # after interruption, to unlock/reset snakemake and nextflow
            print("\nUnlocking workflow directory")
            unlock_cmd = self._build_snakemake_cmd(final_target, config_overrides=config_overrides, extra=["--unlock"])
            run_in_container(*unlock_cmd)
            print("OK: Directory unlocked.")

            print("\nCleaning up stale Nextflow work directory")
            nextflow_work_dir = f"/workdir/results/{SUBMITTER_ID}/{INBOX}/{submission_id}/qc/work"
            run_in_container("rm", "-rf", nextflow_work_dir)
            print(f"OK: Removed {nextflow_work_dir}.")

            print(f"\nResuming workflow for {submission_id}")
            resume_config_overrides = config_overrides.copy()
            resume_config_overrides["qc"]["run-qc"].pop("extra", None)

            resume_result = self._run_watchdog(final_target, config_overrides=resume_config_overrides, env=FORCE_QC_ENV)
            resume_log_output = resume_result.stderr

            # now, verify that we resumed successfully and did not re-do any unnecessary work
            print("\nVerifying logs from resumed run")
            assert "checkpoint process:" not in resume_log_output, "Checkpoint 'process' was unexpectedly re-run."
            assert "rule qc:" in resume_log_output
            print("OK: Logs confirm workflow resumed correctly from the QC step.")

            # as usual, verify final outcome as well
            print("\nVerifying final state of submission")
            self._verify_db_state(submission_id, expected_state="Finished")
            self._verify_qc_results_populated(submission_id)
            self._verify_inbox_cleaned(submission_id)
            self._verify_archived(submission_id, bucket=BUCKET_NONCONSENTED)

        finally:
            if process_to_interrupt and process_to_interrupt.poll() is None:
                self.stop_background_process(process_to_interrupt)
            if log_thread:
                stop_log_thread.set()
                log_thread.join(timeout=5)

    def test_resumability_after_pruefbericht_failure(self, test_data_dir: Path, tmp_path: Path):
        """
        Tests that a workflow failing while reporting the Prüfbericht resumes correctly from that step.
        """
        submission_dir, submission_id = _create_variant_submission(
            test_data_dir / "panel", "failed-pruefbericht-test", tmp_path
        )
        self._submit_data(submission_dir)

        final_target = f"results/{SUBMITTER_ID}/{INBOX}/{submission_id}/processed"

        # grzctl reads the Prüfbericht API from the environment instead of from the config file.
        # The config file stays the same, so that the resumed run finds no changed inputs.
        print(f"\nRunning workflow for {submission_id}, expecting failure at the Prüfbericht")
        self._run_watchdog_expect_fail(final_target, env=REJECTING_PRUEFBERICHT_API_ENV)

        # verify state after the expected failure
        print("\nVerifying state after failure")
        self._verify_db_state(submission_id, expected_state="Error")
        self._verify_archived(submission_id, bucket=BUCKET_NONCONSENTED)
        self._verify_inbox_kept(submission_id)
        print("OK: DB state is 'Error', data is archived and the inbox is kept, as expected.")

        # resume the workflow using the default (i.e., correct) pruefbericht config
        print(f"\nResuming workflow for {submission_id}")
        resume_result = self._run_watchdog(final_target)

        # grzctl process runs again, but only submits the Prüfbericht
        print("\nVerifying logs from resumed run")
        assert "checkpoint process:" in resume_result.stderr, "Checkpoint 'process' was not re-run as expected."
        process_log = run_in_container(
            "cat", f"/workdir/logs/{SUBMITTER_ID}/{INBOX}/{submission_id}/process.stderr.log"
        ).stdout
        assert "is already processed" in process_log, "The submission was unexpectedly processed again."
        print("OK: Logs confirm workflow resumed correctly from the Prüfbericht.")

        # verify final state
        print("\nVerifying final state of submission")
        self._verify_db_state(submission_id, expected_state="Finished")
        self._verify_inbox_cleaned(submission_id)
        print("OK: Submission successfully processed and cleaned after resumption.")

    def test_resumability_after_omit_from(self, test_data_dir: Path, tmp_path: Path):
        """
        Tests that a workflow run with `--omit-from clean` resumes correctly.
        1. Runs the workflow without the rule 'clean' and everything after it.
        2. Re-runs the workflow to completion.
        3. Verifies that the submission was not processed again on the second run.
        """
        submission_dir, submission_id = _create_variant_submission(test_data_dir / "panel", "omit-from-test", tmp_path)
        self._submit_data(submission_dir)

        final_target = f"results/{SUBMITTER_ID}/{INBOX}/{submission_id}/processed"

        print("\nRunning to final target, but omitting rule 'clean' and everything after it")
        result = self._run_watchdog(final_target, extra=["--omit-from", "clean"])
        snakemake_log_output = result.stderr

        # verify which rules ran and which did not
        print("\nVerifying state of partial run")
        assert "checkpoint process:" in snakemake_log_output, (
            f"Checkpoint 'process' was expected to run but did not. {snakemake_log_output}"
        )
        for rule in ["clean", "finalize_success"]:
            assert f"rule {rule}:" not in snakemake_log_output, (
                f"Rule '{rule}' ran but should have been stopped by --omit-from."
            )

        # verify that the submission is archived and reported, and that the inbox still holds it
        self._verify_db_state(submission_id, expected_state="Reported")
        self._verify_archived(submission_id, bucket=BUCKET_NONCONSENTED)
        self._verify_inbox_kept(submission_id)
        print("OK: Submission is archived and reported, and the inbox is kept.")

        print(f"\nResuming run to final target: {final_target}")
        resume_result = self._run_watchdog(final_target)
        resume_log_output = resume_result.stderr

        # verify that we did not process the submission again
        print("\nVerifying logs from resumed run")
        assert "checkpoint process:" not in resume_log_output, "Checkpoint 'process' was unexpectedly re-run."
        assert "rule clean:" in resume_log_output, "Rule 'clean' was not run on resume as expected."
        print("OK: Logs confirm workflow resumed correctly and skipped the processing.")

        # verify the final state
        print("\nVerifying final state of submission")
        self._verify_db_state(submission_id, expected_state="Finished")
        self._verify_inbox_cleaned(submission_id)
        print("OK: Submission successfully processed and cleaned after resumption.")

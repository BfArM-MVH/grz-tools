from pathlib import Path

import pytest

from .conftest import (
    BUCKET_NONCONSENTED,
    FORCE_QC_ENV,
    INBOX,
    QC_LOCAL_STORAGE,
    REJECTING_PRUEFBERICHT_API_ENV,
    SUBMITTER_ID,
    BaseTest,
    _create_variant_submission,
    run_in_container,
)

TEST_CASES = [
    ("panel", "123456789_2024-11-08_d0f805c5"),
    # ("wgs", "123456789_2024-10-28_e1bab61b"),
    ("wgs_lr", "123456789_2024-10-28_e1bab61b"),
]


@pytest.mark.usefixtures("container_test_env")
class TestProcessSingle(BaseTest):
    """Testing setup for the process-single branch of grz-watchdog"""

    @pytest.mark.parametrize("submission_type, submission_id", TEST_CASES)
    def test_single_valid_submission(
        self, test_data_dir: Path, tmp_path: Path, submission_type: str, submission_id: str
    ):
        """
        Test the successful end-to-end processing of a single valid submission.
        """
        test_data_dir = Path(test_data_dir) / submission_type
        valid_dir, submission_id = _create_variant_submission(test_data_dir, "initial", tmp_path)
        self._submit_data(valid_dir)

        target_file = f"results/{SUBMITTER_ID}/{INBOX}/{submission_id}/processed"
        self._run_watchdog(target_file)

        self._verify_db_state(submission_id, expected_state="Finished")
        self._verify_inbox_cleaned(submission_id)
        self._verify_archived(submission_id, bucket=BUCKET_NONCONSENTED)

    @pytest.mark.parametrize("on_failed_validation", ["cleanup", "do-nothing"])
    def test_single_invalid_submission(self, test_data_dir: Path, tmp_path: Path, on_failed_validation: str):
        """
        Test the path of a rejected submission, here one with a corrupted (encrypted) fastq file.
        The workflow succeeds, records the error and cleans the inbox only if configured to.
        """
        test_data_dir = Path(test_data_dir) / "panel"
        # a name of its own per parameter: the submitter container keeps the upload progress of a submission
        variant_corrupted_dir, submission_id = _create_variant_submission(
            test_data_dir, f"corrupted-{on_failed_validation}", tmp_path
        )
        self._submit_data(variant_corrupted_dir)

        self._corrupt_fastq(variant_corrupted_dir, submission_id)

        target_file = f"results/{SUBMITTER_ID}/{INBOX}/{submission_id}/processed"
        result = self._run_watchdog(target_file, config_overrides={"on-failed-validation": on_failed_validation})

        # once when grzctl process fails, and once more at the end of the run
        rejection = f"REJECTED: submission {submission_id} (decryption_error)"
        assert result.stderr.count(rejection) == 2, f"The log does not show the rejection twice:\n{result.stderr}"

        self._verify_db_state(submission_id, expected_state="Error")
        if on_failed_validation == "cleanup":
            self._verify_inbox_cleaned(submission_id)
        else:
            self._verify_inbox_kept(submission_id)

    def test_single_valid_submission_with_qc(self, test_data_dir: Path, tmp_path: Path):
        """
        Test the successful end-to-end processing of a single valid submission including the QC pipeline.
        """
        submission_type = "panel"
        test_data_dir = Path(test_data_dir) / submission_type
        variant_qc_dir, submission_id = _create_variant_submission(test_data_dir, "qc", tmp_path, initial=True)
        self._submit_data(variant_qc_dir)

        target_file = f"results/{SUBMITTER_ID}/{INBOX}/{submission_id}/processed"
        self._run_watchdog(target_file, env=FORCE_QC_ENV)

        self._verify_db_state(submission_id, expected_state="Finished")
        self._verify_qc_results_populated(submission_id)
        # the decrypted files for the detailed QC are gone
        run_in_container("test", "!", "-e", f"{QC_LOCAL_STORAGE}/{submission_id}")
        self._verify_inbox_cleaned(submission_id)
        self._verify_archived(submission_id, bucket=BUCKET_NONCONSENTED)

    def test_valid_submission_after_failed_submission(self, test_data_dir: Path, tmp_path: Path):
        """
        Tests that the workflow can process a new, valid submission even after a
        previous run failed, leaving potentially stale intermediate files.
        """
        base_submission_dir = test_data_dir / "panel"
        fail_dir, fail_id = _create_variant_submission(base_submission_dir, "fail_run", tmp_path)
        self._submit_data(fail_dir)

        # BfArM rejects the Prüfbericht, which is no fault of the submission, so the workflow fails.
        fail_target = f"results/{SUBMITTER_ID}/{INBOX}/{fail_id}/processed"
        self._run_watchdog_expect_fail(fail_target, env=REJECTING_PRUEFBERICHT_API_ENV)
        self._verify_db_state(fail_id, expected_state="Error")

        pass_dir, pass_id = _create_variant_submission(base_submission_dir, "pass_run", tmp_path)
        self._submit_data(pass_dir)

        pass_target = f"results/{SUBMITTER_ID}/{INBOX}/{pass_id}/processed"
        self._run_watchdog(pass_target)

        self._verify_db_state(pass_id, expected_state="Finished")
        self._verify_inbox_cleaned(pass_id)
        self._verify_archived(pass_id, bucket=BUCKET_NONCONSENTED)

    def test_single_submission_with_existing_db(self, test_data_dir: Path, tmp_path: Path):
        """
        Tests that processing a new submission does not affect submissions already
        present and finished in the database.
        """
        base_submission_dir = test_data_dir / "panel"

        pre_existing_dir, pre_existing_id = _create_variant_submission(base_submission_dir, "pre_existing", tmp_path)
        self._submit_data(pre_existing_dir)

        pre_existing_target = f"results/{SUBMITTER_ID}/{INBOX}/{pre_existing_id}/processed"
        self._run_watchdog(pre_existing_target)

        self._verify_db_state(pre_existing_id, expected_state="Finished")
        self._verify_archived(pre_existing_id, bucket=BUCKET_NONCONSENTED)
        self._verify_inbox_cleaned(pre_existing_id)

        new_submission_dir, new_submission_id = _create_variant_submission(
            base_submission_dir, "new_submission", tmp_path
        )
        self._submit_data(new_submission_dir)

        new_target = f"results/{SUBMITTER_ID}/{INBOX}/{new_submission_id}/processed"
        self._run_watchdog(new_target)

        self._verify_db_state(new_submission_id, expected_state="Finished")
        self._verify_archived(new_submission_id, bucket=BUCKET_NONCONSENTED)
        self._verify_inbox_cleaned(new_submission_id)

        self._verify_db_state(pre_existing_id, expected_state="Finished")

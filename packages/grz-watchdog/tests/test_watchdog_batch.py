from pathlib import Path

import pytest

from .conftest import (
    BUCKET_NONCONSENTED,
    INBOX,
    SUBMITTER_ID,
    BaseTest,
    _create_variant_submission,
    run_in_container,
)


def _read_rejections() -> list[list[str]]:
    """Read the table of rejections, without its header and without the time of each rejection."""
    table = run_in_container("cat", "/workdir/results/rejected.tsv").stdout
    header, *rows = [line.split("\t") for line in table.splitlines()]
    assert header == ["rejected_at", "submitter_id", "inbox", "submission_id", "failure_reason", "log"]
    return [row[1:] for row in rows]


@pytest.mark.usefixtures("container_test_env")
class TestProcessMulti(BaseTest):
    """Testing setup for batch, daemon, and failure modes of grz-watchdog"""

    def test_batch_valid_submissions(self, test_data_dir: Path, tmp_path: Path):
        """
        Test successful processing of multiple valid submissions in batch mode.
        """
        test_data_dir, tmp_path = Path(test_data_dir), Path(tmp_path)
        base_submission_dir = test_data_dir / "panel"

        # create and submit two submissions
        variant1_dir, sub_id1 = _create_variant_submission(base_submission_dir, "v1", tmp_path)
        variant2_dir, sub_id2 = _create_variant_submission(base_submission_dir, "v2", tmp_path)
        self._submit_data(variant1_dir)
        self._submit_data(variant2_dir)

        # run watchdog with target "pending", which should process all available submissions
        self._run_watchdog("pending")

        # verify both submissions have been processed
        for sub_id in [sub_id1, sub_id2]:
            self._verify_db_state(sub_id, expected_state="Finished")
            self._verify_inbox_cleaned(sub_id)
            self._verify_archived(sub_id, bucket=BUCKET_NONCONSENTED)

    def test_batch_rejected_submission(self, test_data_dir: Path, tmp_path: Path):
        """
        Test that a batch goes on after a rejected submission, and that the table of rejections records it once.
        """
        base_submission_dir = Path(test_data_dir) / "panel"
        valid_dir, valid_id = _create_variant_submission(base_submission_dir, "batch-valid", tmp_path)
        rejected_dir, rejected_id = _create_variant_submission(base_submission_dir, "batch-rejected", tmp_path)
        self._submit_data(valid_dir)
        self._submit_data(rejected_dir)
        self._corrupt_fastq(rejected_dir, rejected_id)

        self._run_watchdog("pending")

        self._verify_db_state(valid_id, expected_state="Finished")
        self._verify_db_state(rejected_id, expected_state="Error")
        rejection = [
            SUBMITTER_ID,
            INBOX,
            rejected_id,
            "decryption_error",
            f"logs/{SUBMITTER_ID}/{INBOX}/{rejected_id}/process.stderr.log",
        ]
        assert _read_rejections() == [rejection]

        # a later batch does not pick up the rejected submission, and does not record it again
        self._run_watchdog("pending")
        assert _read_rejections() == [rejection]

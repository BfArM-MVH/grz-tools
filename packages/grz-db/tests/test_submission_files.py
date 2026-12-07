"""Tests for the stored submission files and the check that an index patient is not sent in two initial submissions."""

import datetime
import json
from typing import Any

import pytest
import sqlalchemy
from grz_db.errors import DuplicateInitialFilesError, DuplicateInitialSubmissionError
from grz_db.models.submission import SubmissionDb, SubmissionFile
from grz_pydantic_models.submission.metadata import GrzSubmissionMetadata
from sqlmodel import select

UPLOADED = datetime.date(2025, 1, 2)


def _variant(
    metadata: GrzSubmissionMetadata,
    tan_g: str,
    local_case_id: str,
    submission_type: str = "initial",
    edit: Any = None,
) -> GrzSubmissionMetadata:
    """A copy of *metadata* with its own tanG, and so its own submission ID, and its own local case ID.

    :param edit: Called with the raw metadata dict, to change it further in place.
    """
    raw = json.loads(metadata.model_dump_json(by_alias=True))
    raw["submission"]["tanG"] = tan_g
    raw["submission"]["localCaseId"] = local_case_id
    raw["submission"]["submissionType"] = submission_type
    if edit is not None:
        edit(raw)
    return GrzSubmissionMetadata.model_validate(raw)


def _files_of(raw: dict, relation: str) -> list[dict]:
    return [
        file
        for donor in raw["donors"]
        if (donor["relation"] == "index") == (relation == "index")
        for lab_datum in donor["labData"]
        for file in lab_datum["sequenceData"]["files"]
    ]


def _change_checksums(relation: str, keep_bed: bool = False):
    """An edit giving every file of the index donor, or of every other donor, a new checksum."""

    def edit(raw: dict) -> None:
        for n, file in enumerate(_files_of(raw, relation)):
            if keep_bed and file["fileType"] == "bed":
                continue
            file["fileChecksum"] = f"{n:064x}"

    return edit


def _populate(db: SubmissionDb, metadata: GrzSubmissionMetadata, basic_qc_passed: bool | None = None) -> str:
    submission_id = metadata.submission_id
    db.populate(submission_id, metadata, UPLOADED, on_missing="create")
    if basic_qc_passed is not None:
        db.modify_submission(submission_id, "basic_qc_passed", basic_qc_passed)
    return submission_id


def _stored_files(db: SubmissionDb, submission_id: str) -> list[SubmissionFile]:
    with db.transaction() as session:
        return list(session.exec(select(SubmissionFile).where(SubmissionFile.submission_id == submission_id)).all())


def test_populate_stores_every_listed_file(db: SubmissionDb, metadata):
    first = _variant(metadata, "a" * 64, "case-1")
    submission_id = _populate(db, first)

    stored = _stored_files(db, submission_id)
    listed = [file for donor in first.donors for lab_datum in donor.lab_data for file in lab_datum.sequence_data.files]
    assert len(stored) == len(listed)
    assert {file.file_checksum for file in stored} == {file.file_checksum.lower() for file in listed}
    assert {file.donor_pseudonym for file in stored} >= {"index"}


def test_populate_replaces_the_files_when_the_metadata_changes(db: SubmissionDb, metadata):
    first = _variant(metadata, "a" * 64, "case-1")
    submission_id = _populate(db, first)

    changed = _variant(metadata, "a" * 64, "case-1", edit=_change_checksums("index"))
    db.populate(submission_id, changed, UPLOADED, force=True)

    stored = {file.file_checksum for file in _stored_files(db, submission_id) if file.donor_pseudonym == "index"}
    assert stored == {
        file.file_checksum
        for file in SubmissionFile.from_metadata_dict("", changed.get_raw_dict())
        if file.donor_pseudonym == "index"
    }


def test_an_index_patient_sent_again_under_another_case_key_is_a_duplicate(db: SubmissionDb, metadata):
    holder = _populate(db, _variant(metadata, "a" * 64, "case-1"), basic_qc_passed=True)
    rival = _variant(metadata, "b" * 64, "case-2")
    _populate(db, rival)

    with pytest.raises(DuplicateInitialFilesError) as excinfo:
        db.assert_no_shared_index_files(rival)
    assert holder in str(excinfo.value)
    # recorded as a duplicate initial submission
    assert isinstance(excinfo.value, DuplicateInitialSubmissionError)


def test_the_rival_need_not_be_stored_yet(db: SubmissionDb, metadata):
    _populate(db, _variant(metadata, "a" * 64, "case-1"), basic_qc_passed=True)

    with pytest.raises(DuplicateInitialFilesError):
        db.assert_no_shared_index_files(_variant(metadata, "b" * 64, "case-2"))


def test_a_submission_is_no_duplicate_of_itself(db: SubmissionDb, metadata):
    holder = _variant(metadata, "a" * 64, "case-1")
    _populate(db, holder, basic_qc_passed=True)

    db.assert_no_shared_index_files(holder)


@pytest.mark.parametrize("basic_qc_passed", [None, False])
def test_an_initial_that_did_not_pass_basic_qc_is_no_holder(db: SubmissionDb, metadata, basic_qc_passed):
    """A failed upload sent again carries the same files."""
    _populate(db, _variant(metadata, "a" * 64, "case-1"), basic_qc_passed=basic_qc_passed)

    db.assert_no_shared_index_files(_variant(metadata, "b" * 64, "case-2"))


def test_only_initial_submissions_are_compared(db: SubmissionDb, metadata):
    _populate(db, _variant(metadata, "a" * 64, "case-1", submission_type="followup"), basic_qc_passed=True)

    db.assert_no_shared_index_files(_variant(metadata, "b" * 64, "case-2"))
    db.assert_no_shared_index_files(_variant(metadata, "c" * 64, "case-3", submission_type="followup"))


def test_shared_relatives_files_are_no_duplicate(db: SubmissionDb, metadata):
    """Two affected siblings can share their parents' data."""
    _populate(db, _variant(metadata, "a" * 64, "case-1"), basic_qc_passed=True)

    db.assert_no_shared_index_files(_variant(metadata, "b" * 64, "case-2", edit=_change_checksums("index")))


def test_a_shared_bed_file_is_no_duplicate(db: SubmissionDb, metadata):
    """A lab sends the same target regions for every patient of a kit."""
    _populate(db, _variant(metadata, "a" * 64, "case-1"), basic_qc_passed=True)

    db.assert_no_shared_index_files(
        _variant(metadata, "b" * 64, "case-2", edit=_change_checksums("index", keep_bed=True))
    )


def test_checksums_compare_regardless_of_case(db: SubmissionDb, metadata):
    def upper(raw: dict) -> None:
        for file in _files_of(raw, "index"):
            file["fileChecksum"] = file["fileChecksum"].upper()

    _populate(db, _variant(metadata, "a" * 64, "case-1", edit=upper), basic_qc_passed=True)

    with pytest.raises(DuplicateInitialFilesError):
        db.assert_no_shared_index_files(_variant(metadata, "b" * 64, "case-2"))


def test_migration_backfills_the_files_from_the_stored_metadata(db_test_connection: str, metadata):
    submission_id = "111111111_2025-01-01_00000001"
    db = SubmissionDb(db_url=db_test_connection, author=None)
    db.upgrade_schema(revision="fe9309db9fca")

    engine = sqlalchemy.create_engine(db_test_connection)
    submissions = sqlalchemy.Table("submissions", sqlalchemy.MetaData(), autoload_with=engine)
    with engine.begin() as conn:
        conn.execute(
            submissions.insert(),
            [
                dict(id=submission_id, submission_type="initial", submission_metadata=metadata.to_redacted_dict()),
                dict(id="111111111_2025-01-01_00000002", submission_type="initial", submission_metadata=None),
            ],
        )

    db.upgrade_schema(revision="d4e2b8a1c7f3")

    stored = _stored_files(db, submission_id)
    expected = SubmissionFile.from_metadata_dict(submission_id, metadata.get_raw_dict())
    assert sorted((f.donor_pseudonym, f.file_path, f.file_checksum) for f in stored) == sorted(
        (f.donor_pseudonym, f.file_path, f.file_checksum) for f in expected
    )

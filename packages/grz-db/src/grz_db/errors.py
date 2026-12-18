from collections.abc import Sequence


class GrzDbError(Exception):
    """Base class for all grz_db errors."""


class SubmissionError(GrzDbError):
    """Base class for errors related to submissions."""


class DatabaseError(GrzDbError):
    """Base class for database-related errors."""


class OutdatedDatabaseSchemaError(DatabaseError):
    """Exception for when the database schema is older than the latest Alembic revision."""


class SubmissionNotFoundError(SubmissionError):
    """Exception for when a submission is not found in the database."""

    def __init__(self, submission_id: str):
        super().__init__(f"Submission not found for ID {submission_id}")


class DuplicateSubmissionError(SubmissionError):
    """Exception for when a submission ID already exists in the database."""

    def __init__(self, submission_id: str):
        super().__init__(f"Duplicate submission ID {submission_id}")


class DuplicateTanGError(SubmissionError):
    """Exception for when a tanG is already in use."""

    def __init__(self):
        super().__init__("Duplicate tanG")


class SubmissionDateIsNoneError(SubmissionError):
    """Exception for when a submission date is None."""

    def __init__(self):
        super().__init__("Submission date is None")


class SubmissionTypeIsNoneError(SubmissionError):
    """Exception for when a submission type is None."""

    def __init__(self):
        super().__init__("Submission type is None")


class SubmissionTypeAlreadySetError(SubmissionError):
    """Exception for when a write would change a submission type that is already set."""

    def __init__(self, submission_id: str, submission_type: str, requested_type: str | None):
        super().__init__(
            f"Submission '{submission_id}' already has type '{submission_type}' and cannot change to "
            f"'{requested_type}': a submission type is set once."
        )


class SubmissionBasicQCNotPassedError(SubmissionError):
    """Exception for when a submission has not passed basic QC."""

    def __init__(self, submission_id: str):
        super().__init__(f"Submission with ID {submission_id} has not passed basic QC")


class DatabaseConfigurationError(DatabaseError):
    """Exception for database configuration issues."""


class CaseError(GrzDbError):
    """Base class for errors about a case row itself.

    Refusing a submission a link to a case is a :class:`SubmissionError`; see
    :class:`SubmissionTypeInvalidForCaseError`.
    """


class CaseNotFoundError(CaseError):
    """Exception for when a case is not found in the database."""

    def __init__(self, case_id: int):
        super().__init__(f"Case not found for ID {case_id}")


class DuplicatePsnError(CaseError):
    """Exception for when a case with the given RKI pseudonym already exists."""

    def __init__(self, psn: str):
        super().__init__(f"A case with RKI pseudonym '{psn}' already exists")


class DuplicateCaseError(CaseError):
    """Exception for when a case with the given submitter and local case ID already exists."""

    def __init__(self, submitter_id: str | None, local_case_id: str | None):
        super().__init__(f"A case for submitter '{submitter_id}' and local case '{local_case_id}' already exists")


class CaseHasLinkedSubmissionsError(CaseError):
    """Exception for when a case cannot be deleted because submissions are still linked to it."""

    def __init__(self, case_id: int, count: int):
        super().__init__(f"Case {case_id} still has {count} linked submission(s) and cannot be deleted")


class SubmissionTypeInvalidForCaseError(SubmissionError):
    """Base class for a submission refused a link to a case.

    The reason may be the submission's own type or the case's one-initial rule; see
    :class:`DuplicateInitialSubmissionError`.
    """


class DuplicateInitialSubmissionError(SubmissionTypeInvalidForCaseError):
    """Exception for when a case would end up with a second initial submission that passed basic QC."""

    def __init__(self, case_id: int | None, winning_submission_id: str | None = None):
        holder = f" ({winning_submission_id})" if winning_submission_id else ""
        super().__init__(
            f"Case {case_id} already has an initial submission that passed basic QC{holder}; "
            "at most one initial submission per case may pass basic QC."
        )


class DuplicateInitialFilesError(DuplicateInitialSubmissionError):
    """Exception for when an initial submission shares index donor files with another QC-passed initial submission.

    Identical files mean the same index patient, whatever case key each submission carries, so this
    counts as a duplicate initial submission.
    """

    def __init__(self, submission_id: str, other_submission_ids: Sequence[str], checksums: Sequence[str]):
        others = ", ".join(sorted(set(other_submission_ids)))
        shared = ", ".join(sorted(set(checksums)))
        SubmissionTypeInvalidForCaseError.__init__(
            self,
            f"Submission '{submission_id}' shares index donor files with the initial submission(s) {others}, "
            f"which already passed basic QC (sha256: {shared}); the same index patient may not have "
            "two initial submissions.",
        )


class AmbiguousCaseError(SubmissionError):
    """Exception for when a case resolution key matches more than one case."""

    def __init__(self, submitter_id: str | None, local_case_id: str | None, case_ids: Sequence[int]):
        ids = ", ".join(str(case_id) for case_id in sorted(case_ids))
        super().__init__(
            f"Cases [{ids}] share (submitter '{submitter_id}', local case '{local_case_id}'); cannot resolve "
            "automatically. Relink the cases' submissions and delete the duplicate cases to disambiguate."
        )

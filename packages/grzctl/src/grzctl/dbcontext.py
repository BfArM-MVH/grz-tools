import logging
from collections.abc import Iterable, Iterator, Mapping, Sequence
from functools import cached_property
from operator import attrgetter
from typing import Any

import grz_common.exceptions as grzexc
from grz_common.pipeline.context import FileError
from grz_db.errors import (
    DatabaseConfigurationError,
    DuplicateInitialSubmissionError,
    DuplicateTanGError,
    SubmissionNotFoundError,
)
from grz_db.models.author import Author
from grz_db.models.submission import (
    FailureReasonEnum,
    Submission,
    SubmissionDb,
    SubmissionStateEnum,
    SubmissionStateLog,
)

from . import get_versions
from .commands.db.cli import get_submission_db_instance
from .models.config import GrzctlConfig

log = logging.getLogger(__name__)

_FAILURE_REASONS: dict[type[BaseException], FailureReasonEnum] = {
    grzexc.MissingSubmissionFileError: FailureReasonEnum.FILE_NOT_FOUND,
    grzexc.SubmissionValidationError: FailureReasonEnum.VALIDATION_ERROR,
    grzexc.DecryptionError: FailureReasonEnum.DECRYPTION_ERROR,
    grzexc.DuplicateUploadError: FailureReasonEnum.DUPLICATE_TANG,
    DuplicateTanGError: FailureReasonEnum.DUPLICATE_TANG,
    DuplicateInitialSubmissionError: FailureReasonEnum.DUPLICATE_INITIAL,
    grzexc.IncompleteSubmissionError: FailureReasonEnum.INCOMPLETE_SUBMISSION,
    grzexc.SubmissionCleanedError: FailureReasonEnum.SUBMISSION_CLEANED,
    KeyboardInterrupt: FailureReasonEnum.INTERRUPTED,
    grzexc.ConfigurationError: FailureReasonEnum.CONFIGURATION_ERROR,
    DatabaseConfigurationError: FailureReasonEnum.CONFIGURATION_ERROR,
    grzexc.TransferError: FailureReasonEnum.TRANSFER_ERROR,
    grzexc.EncryptionError: FailureReasonEnum.ENCRYPTION_ERROR,
    grzexc.DetailedQCError: FailureReasonEnum.DETAILED_QC_ERROR,
    grzexc.PruefberichtGenerationError: FailureReasonEnum.PRUEFBERICHT_GENERATION_ERROR,
    grzexc.PruefberichtRejectedError: FailureReasonEnum.PRUEFBERICHT_REJECTED,
}
"""The failure reason of each expected error. Any other exception records ``unknown``."""

_RANKS: tuple[frozenset[FailureReasonEnum], ...] = (
    frozenset(
        {
            FailureReasonEnum.FILE_NOT_FOUND,
            FailureReasonEnum.VALIDATION_ERROR,
            FailureReasonEnum.DECRYPTION_ERROR,
            FailureReasonEnum.DUPLICATE_TANG,
            FailureReasonEnum.DUPLICATE_INITIAL,
        }
    ),
    frozenset({FailureReasonEnum.CONFIGURATION_ERROR}),
    frozenset({FailureReasonEnum.TRANSFER_ERROR}),
)
"""Failure reasons from the most decisive on. Any other reason ranks after them.

A rejected submission stays rejected after any rerun, so the reasons that reject it come first.
"""


Transitions = Mapping[SubmissionStateEnum, frozenset[SubmissionStateEnum | None]]
"""The states that a flow expects a submission to be in before each of its start states. ``None`` is no state yet."""

PROCESS_TRANSITIONS: Transitions = {
    # A new submission, or one that ``grzctl db sync`` found in the inbox.
    # The others are reruns, after a failed run or one that left out steps, as with --no-clean-inbox.
    SubmissionStateEnum.PROCESSING: frozenset(
        {
            None,
            SubmissionStateEnum.UPLOADED,
            SubmissionStateEnum.ERROR,
            SubmissionStateEnum.PROCESSED,
            SubmissionStateEnum.REPORTED,
            SubmissionStateEnum.QCED,
        }
    ),
    SubmissionStateEnum.REPORTING: frozenset({SubmissionStateEnum.PROCESSED}),
    # PROCESSED: the run submits no Prüfbericht, with --no-submit-pruefbericht or once REPORTED is recorded
    SubmissionStateEnum.QCING: frozenset({SubmissionStateEnum.PROCESSED, SubmissionStateEnum.REPORTED}),
    # PROCESSED: an earlier run recorded REPORTED, and this run ran no detailed QC
    SubmissionStateEnum.CLEANING: frozenset(
        {SubmissionStateEnum.PROCESSED, SubmissionStateEnum.REPORTED, SubmissionStateEnum.QCED}
    ),
}
"""The steps of ``grzctl process``: processing, then reporting, then detailed QC, then cleaning."""

STEP_TRANSITIONS: Transitions = {
    SubmissionStateEnum.UPLOADING: frozenset({None}),
    SubmissionStateEnum.DOWNLOADING: frozenset({SubmissionStateEnum.UPLOADED}),
    SubmissionStateEnum.DECRYPTING: frozenset({SubmissionStateEnum.DOWNLOADED}),
    SubmissionStateEnum.VALIDATING: frozenset({SubmissionStateEnum.DECRYPTED}),
    SubmissionStateEnum.ENCRYPTING: frozenset({SubmissionStateEnum.VALIDATED}),
    SubmissionStateEnum.ARCHIVING: frozenset({SubmissionStateEnum.ENCRYPTED}),
    # PROCESSED: after ``grzctl process --no-submit-pruefbericht``
    # QCED: the same, where ``detailed_qc.auto_run`` ran the detailed QC workflow of a selected submission
    SubmissionStateEnum.REPORTING: frozenset(
        {SubmissionStateEnum.ARCHIVED, SubmissionStateEnum.PROCESSED, SubmissionStateEnum.QCED}
    ),
    # detailed QC is optional and runs apart from these commands
    SubmissionStateEnum.CLEANING: frozenset({SubmissionStateEnum.REPORTED, SubmissionStateEnum.QCED}),
}
"""The step-by-step commands, such as ``download``, ``decrypt``, ``validate``, ``pruefbericht submit`` and ``clean``."""


def has_state(submission: Submission | None, state: SubmissionStateEnum) -> bool:
    """Whether the state history of ``submission`` holds ``state``, at any point."""
    return submission is not None and submission.get_latest_state(filter_to_type=state) is not None


def _causes(error: BaseException | None) -> Iterator[BaseException]:
    """Yield ``error``, then its ``__cause__``, then the cause's ``__cause__``, and so on."""
    seen: set[int] = set()
    # a cause can form a cycle, as in ``raise e from e``
    while error is not None and id(error) not in seen:
        seen.add(id(error))
        yield error
        error = error.__cause__


def _classify(error: BaseException | None) -> tuple[FailureReasonEnum, BaseException | None]:
    """Find the failure reason of ``error``, and the exception that decides it.

    The first exception along the causes of ``error`` whose type is mapped decides the reason.

    :returns: The failure reason and the deciding exception, or ``unknown`` and ``None``.
    """
    for exc in _causes(error):
        if isinstance(exc, FilesFailedError):
            failure_reason, deciding = _classify(exc.decisive.error)
            # with no mapped reason, the decisive file error still decides what is recorded
            return failure_reason, deciding if deciding is not None else exc.decisive.error
        for exc_class, failure_reason in _FAILURE_REASONS.items():
            if isinstance(exc, exc_class):
                return failure_reason, exc
    return FailureReasonEnum.UNKNOWN, None


def _rank(failure_reason: FailureReasonEnum) -> int:
    return next((rank for rank, reasons in enumerate(_RANKS) if failure_reason in reasons), len(_RANKS))


class FilesFailedError(grzexc.GrzError):
    """Files of a submission failed, each for its own reason.

    The most decisive of their errors sets the failure reason. Among errors of the same rank, the
    first one in :attr:`file_errors` wins, which is why they come in metadata order.

    :param message: What failed, such as ``"Processing failed"``.
    :param file_errors: The failed files with their errors, in metadata order. At least one.
    """

    def __init__(self, message: str, file_errors: Sequence[FileError]):
        super().__init__(f"{message} with {len(file_errors)} file error(s)")
        self.file_errors = list(file_errors)

    @property
    def decisive(self) -> FileError:
        """The file error that sets the failure reason."""
        return min(self.file_errors, key=lambda file_error: _rank(_classify(file_error.error)[0]))


class DbContext:
    """
    Context manager that brackets a long-running operation with DB state transitions.

    **Lifecycle:**

    1. *Enter*: connects to the DB, validates prerequisites (see below), then
       transitions the submission to ``start_state``.
    2. *Body*: the caller performs the actual work.
    3. *Exit (success)*: transitions the submission to ``end_state``. If that write fails,
       it raises ``RuntimeError``, and the log names the ``grzctl db submission update``
       command that records ``end_state`` by hand.
       *Exit (exception)*: transitions the submission to ``ERROR`` and stores
       ``{"error": "<message>"}`` in the state log; the exception is then re-raised,
       also if that write fails.

    **Prerequisite validation:**

    Before setting ``start_state``, the current state of the submission is compared
    against the states that ``transitions`` expects before ``start_state``:

    - If the current state **matches** one of the expected prior states, the
      transition proceeds normally.
    - If the current state **does not match**, a warning is logged but the
      transition still proceeds (no hard failure).
    - If the submission **does not exist** in the DB:

      - for a start state that expects no state yet (``None``), such as ``PROCESSING``
        and ``UPLOADING``, the submission is automatically created and the transition proceeds;
      - otherwise: ``SubmissionNotFoundError`` is raised immediately.

    Errors raised inside ``__enter__`` are wrapped in ``RuntimeError``, except for
    ``SubmissionNotFoundError`` and ``DatabaseConfigurationError``. The latter is the setup being wrong,
    such as an encrypted author key without a passphrase on a run without a terminal,
    so its message reaches the user as it is, not as a failure to connect.

    Example::

        with DbContext(
            config,
            submission_id,
            start_state=SubmissionStateEnum.DOWNLOADING,
            end_state=SubmissionStateEnum.DOWNLOADED,
            transitions=STEP_TRANSITIONS,
        ):
            do_work_here()

    :param configuration: Nested dictionary that must contain a ``"db"`` key matching
        the ``DbConfig`` model (database URL, optional author credentials, …).
    :param submission_id: Submission ID to operate on.
    :param start_state: State written to the DB when entering the context.
    :param end_state: State written to the DB when exiting the context successfully.
    :param transitions: The flow that the step belongs to, :data:`PROCESS_TRANSITIONS` or
        :data:`STEP_TRANSITIONS`. It must hold ``start_state``.
    :param enabled: Set to ``False`` to skip all DB interactions (useful when no DB
        is configured).
    """

    def __init__(  # noqa: PLR0913, PLR0917
        self,
        configuration: dict[str, Any] | GrzctlConfig,
        submission_id: str,
        start_state: SubmissionStateEnum,
        end_state: SubmissionStateEnum,
        transitions: Transitions,
        enabled: bool = True,
    ):
        self.configuration = configuration
        self.submission_id = submission_id
        self.start_state = start_state
        self.end_state = end_state
        self.expected_prior_states = set(transitions[start_state])
        self.enabled = enabled
        self.db: SubmissionDb | None = None

    @cached_property
    def config(self) -> GrzctlConfig:
        """Parse and cache the GrzctlConfig from the raw configuration dict or object."""
        if isinstance(self.configuration, GrzctlConfig):
            return self.configuration
        return GrzctlConfig.from_configuration(self.configuration)

    @cached_property
    def grzctl_versions(self) -> dict[str, str]:
        """Get version information."""
        versions = get_versions()
        return {k: v or "unknown" for k, v in versions.items()}

    def __enter__(self):
        """Initializes DB connection, checks prerequisites, and sets the initial state."""
        if not self.enabled:
            return self

        try:
            db_config = self.config.db

            self.db = get_submission_db_instance(db_config.database_url, author=self.author)

            # Check if the state transition is valid.
            self._check_prerequisites()

            log.debug(f"Updating submission {self.submission_id} state to {self.start_state.name}")
            self.db.update_submission_state(self.submission_id, self.start_state, grzctl_versions=self.grzctl_versions)

        except (SubmissionNotFoundError, DatabaseConfigurationError):
            raise
        except Exception as e:
            raise RuntimeError("Failed to connect to DB") from e

        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc_val: BaseException | None,
        exc_tb: Any,
    ) -> bool:
        """Exit the database context.

        Records ``end_state`` if no exception occurred, otherwise ``ERROR`` with the failure reason of the exception.

        :returns: ``False``, so any exception is propagated.
        :raises RuntimeError: If ``end_state`` cannot be recorded.
        """
        if not self.db:
            return False

        if exc_type:
            error_state = SubmissionStateEnum.ERROR
            failure_reason, deciding = _classify(exc_val)
            recorded = deciding if deciding is not None else exc_val
            # an interruption carries no message, so its type names it
            data: dict[str, Any] = {"error": str(recorded) or type(recorded).__name__}
            files_failed = next((e for e in _causes(exc_val) if isinstance(e, FilesFailedError)), None)
            if files_failed is not None:
                data["errors"] = [
                    {
                        "file": file_error.file,
                        "reason": _classify(file_error.error)[0].value,
                        "message": str(file_error.error) or type(file_error.error).__name__,
                    }
                    for file_error in files_failed.file_errors
                ]
            log.error(f"Operation failed for {self.submission_id}. Updating DB to {error_state.name}.")
            try:
                self.db.update_submission_state(
                    self.submission_id,
                    error_state,
                    failure_reason=failure_reason,
                    data=data,
                    grzctl_versions=self.grzctl_versions,
                )
            except Exception as db_exc:
                log.error(f"Failed to write error state to DB: {db_exc}")
            return False

        else:
            log.info(f"Operation successful. Updating DB to {self.end_state.name}.")
            try:
                self.db.update_submission_state(
                    self.submission_id, self.end_state, grzctl_versions=self.grzctl_versions
                )
            except Exception as db_exc:
                log.error(
                    f"Failed to record state {self.end_state.name} for {self.submission_id}: {db_exc}. "
                    f"The step itself succeeded, so record it with "
                    f"`grzctl db submission update {self.submission_id} {self.end_state.value.lower()}`."
                )
                raise RuntimeError(f"Failed to record state {self.end_state.name} for {self.submission_id}") from db_exc

        return True

    @property
    def author(self) -> Author:
        return self.config.db.signing_author

    def _map_exception_to_failure_reason(
        self, exc_type: type[BaseException], exc_val: BaseException | None
    ) -> FailureReasonEnum:
        """Map an exception to its failure reason, see :func:`_classify`."""
        return _classify(exc_val)[0]

    def _retries_failed_step(self, history: Iterable[SubmissionStateLog]) -> bool:
        """Whether this transition starts the step again that failed last.

        :param history: The state log of the submission.
        :returns: True if the latest state is ``ERROR`` and the state before it is ``start_state``.
        """
        states = [entry.state for entry in sorted(history, key=attrgetter("timestamp", "id"))]
        return states[-2:] == [self.start_state, SubmissionStateEnum.ERROR]

    def _check_prerequisites(self):
        """
        Checks if the state transition is valid.
        """
        submission = self.db.get_submission(self.submission_id)
        if submission is None:
            if None in self.expected_prior_states:
                # submission missing in DB is expected; add submission to DB
                submission = self.db.add_submission(self.submission_id)
            else:
                raise SubmissionNotFoundError(self.submission_id)

        latest_state_log = submission.get_latest_state()
        current_state = latest_state_log.state if latest_state_log else None

        if current_state not in self.expected_prior_states and not self._retries_failed_step(submission.states):
            log.warning(
                f"Submission {self.submission_id} is currently in state '{current_state}'. "
                f"Expected any of '{self.expected_prior_states}' before updating to '{self.start_state.name}'."
            )

        # The entry states expect no prior state ({None}), and no state-log entry has
        # state None, so the history check below would always warn for a new submission.
        if None in self.expected_prior_states:
            return

        history = submission.states
        found_in_history = any(entry.state in self.expected_prior_states for entry in history)

        if not found_in_history:
            log.warning(
                f"Submission {self.submission_id} is being updated to '{self.start_state.name}' "
                f"but state history does not contain any of '{self.expected_prior_states}'."
            )

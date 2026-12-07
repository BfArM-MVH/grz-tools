class GrzError(Exception):
    """Base of every failure that grz-tools accounts for, as opposed to a bug."""


class SubmissionRejectedError(GrzError):
    """The submission itself is at fault, so the submitter has to send a corrected one."""


class MissingSubmissionFileError(SubmissionRejectedError):
    """The inbox lacks the metadata or a file that the metadata lists."""


class SubmissionValidationError(SubmissionRejectedError):
    """The metadata or the content of a file breaks the specification."""


class DecryptionError(SubmissionRejectedError):
    """A submission file cannot be decrypted."""


class DuplicateUploadError(SubmissionRejectedError):
    """The bucket already holds a submission with this ID."""


class IncompleteSubmissionError(GrzError):
    """A step ran before an earlier step had passed for every file of the submission."""


class SubmissionCleanedError(GrzError):
    """``grzctl clean`` has started on the submission."""


class ConfigurationError(GrzError):
    """The setup is wrong or incomplete, such as a missing key or credentials that a service rejects."""


class VersionFileError(ConfigurationError):
    """The version policy of the inbox cannot be read, so the inbox is not set up as expected."""


class VersionFileNotFoundError(VersionFileError):
    """The inbox has no version file. The GDC publishes it with ``grzctl inbox push-version``."""


class VersionFileAccessError(VersionFileError):
    """The version file cannot be read, for example because the credentials lack the permission."""


class VersionFileValidationError(VersionFileError):
    """The content of the version file is invalid or cannot be parsed."""


class TransferError(GrzError):
    """Moving data to or from S3 or BfArM failed."""


class DownloadError(TransferError):
    """Reading from S3 failed."""


class MissingObjectError(DownloadError):
    """S3 holds no object under the key."""


class UploadError(TransferError):
    """Writing to S3 failed."""


class NetworkError(TransferError):
    """A request to S3 or BfArM did not get through, such as for a lost connection, a timeout, or a server error."""


class EncryptionError(GrzError):
    """Encrypting a submission file failed."""


class DetailedQCError(GrzError):
    """The detailed QC workflow failed."""


class PruefberichtGenerationError(GrzError):
    """The Prüfbericht cannot be generated, for example because the database lacks a field that it needs."""


class PruefberichtRejectedError(GrzError):
    """BfArM rejected the Prüfbericht."""

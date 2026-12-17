# Error handling

When a grzctl step fails, the database records the submission state `ERROR` together with a _failure reason_.
The reason names the cause of the failure, and with it who has to act.
That is either the LE (Leistungserbringer), which sent the submission, or the GRZ, which runs grzctl.
Where the failure happened goes into the state's data.

- [What a failure records](#what-a-failure-records)
- [Failure reasons](#failure-reasons)
- [Several failures in one run](#several-failures-in-one-run)
- [S3 errors](#s3-errors)
- [BfArM errors](#bfarm-errors)

For developers, [Raising errors](../../../CONTRIBUTING.md#raising-errors) describes how code raises these errors.

## What a failure records

Each grzctl command that takes `--update-db` runs its step in a database context.
The context records the step's start state, such as `DOWNLOADING`, when the step begins.
It records the end state when the step succeeds.
If that write fails, the command fails, although the step's work is done.
Its log names the command that records the end state by hand, such as `grzctl db submission update <submission_id> reported`.
When the step fails, it records `ERROR` with:

- `failure_reason`: one of the [failure reasons](#failure-reasons).
- `data.error`: the message of the failure that decided the reason.
- `data.errors`: one entry per failed file, with `file`, `reason` and `message`.
  Only a step that streams files writes it.

Each step records its own outcome, and records it once.

A failure before a step's context is open reaches only the console and the log.
An example is an unreachable database.
A step creates a missing submission in the database only if it starts at `PROCESSING` or `UPLOADING`.
Every other step stops for a mistyped submission ID before its context is open, so the ID leaves no trace in the database.

## Failure reasons

| Reason                          | Who acts | Meaning |
| ------------------------------- | -------- | ------- |
| `file_not_found`                | LE       | The inbox lacks the metadata or a file that the metadata lists. |
| `validation_error`              | LE       | The metadata or the content of a file breaks the specification: schema, checksum, file format, or the read counts of a read pair. |
| `decryption_error`              | LE       | A file cannot be decrypted with the GRZ private key. If every submission fails this way, check the configured private key. |
| `duplicate_tang`                | LE       | Another submission already used the tanG. |
| `duplicate_initial`             | LE       | The case already has an initial submission that passed basic QC. |
| `ambiguous_case`                | GRZ      | The case key matches more than one case, so the database cannot tell which one is meant. Relink the submissions and delete the duplicate cases. |
| `incomplete_submission`         | GRZ      | A command ran before an earlier step had passed for every file. |
| `submission_cleaned`            | GRZ      | `grzctl clean` has started on the submission, so the inbox no longer holds it. |
| `interrupted`                   | GRZ      | Ctrl-C or SIGTERM stopped the run. A rerun resumes it. An interrupt while the Prüfbericht is sent records `transfer_error`, see [BfArM errors](#bfarm-errors). |
| `configuration_error`           | GRZ      | The setup is wrong or incomplete: a key or credential is missing, S3 or BfArM rejects the credentials, or a configured bucket does not exist. |
| `transfer_error`                | GRZ      | Moving data to or from S3 or BfArM failed. A rerun usually succeeds. If the failure repeats, the message names the error code or HTTP status. |
| `encryption_error`              | GRZ      | Re-encrypting a file for the archive failed. |
| `detailed_qc_error`             | GRZ      | The detailed QC workflow exited with an error. A rerun of `grzctl process` runs it again. |
| `pruefbericht_generation_error` | GRZ      | The Prüfbericht cannot be generated, because the database lacks the submission or data that the Prüfbericht needs. |
| `pruefbericht_rejected`         | GRZ      | BfArM rejected the Prüfbericht. Sending the same one again fails again. |
| `unknown`                       | GRZ      | No code path accounts for this error. Treat it as a bug. |

Older states can carry `network_error` or `upload_error`.
Both mean what `transfer_error` means. grzctl no longer writes them, and `grzctl db submission update` does not offer them.

## Several failures in one run

A step that streams files runs them in parallel, so one run can collect several file errors.
The most decisive of them sets the reason, in this order:

1. a reason for which the LE acts
2. `configuration_error`
3. `transfer_error`
4. any other reason for which the GRZ acts

A rejected submission stays rejected after any rerun, so its reason decides what happens next.
Within the same rank, the first failed file in metadata order wins.
`data.errors` lists every file error, whatever its reason.

## S3 errors

grzctl sorts the answers of S3 like this:

| S3 answer                                                     | Raised as                    | Reason |
| ------------------------------------------------------------- | ---------------------------- | ------ |
| `NoSuchKey` for an inbox object                               | `MissingSubmissionFileError` | `file_not_found` |
| `NoSuchKey` for any other object                              | `MissingObjectError`         | `transfer_error` |
| `InvalidAccessKeyId`, `SignatureDoesNotMatch`, `NoSuchBucket` | `ConfigurationError`         | `configuration_error` |
| `AccessDenied` and anything else                              | `TransferError`              | `transfer_error` |

Missing credentials count as a configuration error as well, and so does a bucket name that botocore rejects before it sends a request.

`grzctl clean` puts a `<submission_id>/cleaning` object before it deletes anything, and replaces it with `<submission_id>/cleaned` at the end.
It also empties the metadata.json, whose `LastModified` then is the time of cleaning.
Since `cleaning` stays until `cleaned` exists, an emptied metadata.json always sits next to one of the two markers.
So before grzctl downloads the metadata.json or reads its upload date, it checks for both markers.
If it finds one, it raises a `SubmissionCleanedError`.
An empty metadata.json without a marker was uploaded like that.
So its `LastModified` is the upload date, and its download fails as an invalid metadata.json.

A clean that finds nothing under the submission ID records `configuration_error` and writes no marker.
Every clean keeps the metadata.json, so the submission ID or the inbox is wrong.

`AccessDenied` is not a configuration error.
S3 also answers 403 for a missing object if the credentials lack the permission to list the bucket.
For the same reason, `AccessDenied` for the submission's metadata does not tell whether the bucket holds the submission.
An upload or an archival then logs a warning that it cannot check for an earlier run, and it continues.
`grzctl process` asks the database instead: a recorded `PROCESSED` or `ARCHIVED` state means an earlier run archived the submission.

## BfArM errors

`grzctl pruefbericht submit` sorts the answers of BfArM like this:

| BfArM answer                                                                                  | Raised as                   | Reason |
| --------------------------------------------------------------------------------------------- | --------------------------- | ------ |
| `401` or `403`                                                                                | `ConfigurationError`        | `configuration_error` |
| Any other client error for the token request                                                  | `ConfigurationError`        | `configuration_error` |
| Any other client error for the Prüfbericht                                                    | `PruefberichtRejectedError` | `pruefbericht_rejected` |
| A server error, a timeout, or no connection for the token request                             | `NetworkError`              | `transfer_error` |
| A connection for the Prüfbericht that is refused, not resolved, or times out while connecting | `NetworkError`              | `transfer_error` |
| A server error, a read timeout, or a dropped connection for the Prüfbericht                   | `TransferError`             | `transfer_error` |

The token request carries only the client credentials, so any client error means that they are wrong.
A `401` for the Prüfbericht first makes grzctl request a new token and send the Prüfbericht once more.

`grzctl process` retries a `NetworkError` only, since BfArM has not received the Prüfbericht then.
The other failures can come after BfArM got it, so their message says to ask BfArM before submitting it again.
So can Ctrl-C or SIGTERM while the Prüfbericht is sent, which therefore raises a `TransferError` with the same message instead of recording `interrupted`.
A run of `grzctl process` that stopped in `Reporting` may have sent it too: the run was killed or interrupted before it recorded `Reported`, or could not record it.
So the next run does not send it, and records `transfer_error` with the same message.
If BfArM did get it, `grzctl db submission update <submission_id> reported --ignore-error-state` records that.
A rerun of `grzctl process` then cleans the inbox without sending the Prüfbericht again.
Otherwise a rerun sends it.

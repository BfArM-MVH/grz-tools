# Contributing to grz-tools

This document provides guidelines for contributing to the `grz-tools` monorepo.
Please follow below steps to set up your development environment and contribute effectively.

Please also refer to the individual package READMEs for any package-specific development setup instructions.

## Development setup

- This monorepo uses [uv](https://docs.astral.sh/uv/) to manage Python virtual environments for development.
- The `grz-check` package additionally requires the [Rust toolchain](https://www.rust-lang.org/tools/install) to be installed.
- The `grz-db` package additionally requires the [PostgreSQL](https://www.postgresql.org/download/) database server to be installed.

The simplest way to set up a development environment is to setup a conda environment with these dependencies: You can use either `conda`, `mamba` or `micromamba` for this, e.g.:

```bash
mamba env create -n grz-tools -f environment-dev.yaml
mamba activate grz-tools
```

Next, install the virtual environment using `uv`:

```bash
uv sync --all-packages --all-groups --all-extras
```

## Running integration tests

To run integration tests for all packages in this monorepo, run the following from the repository root:

```bash
uv run tox
```

Some packages have their own unit tests.
Run `uv run tox` while inside a specific package directory to run that package's unit tests.

Tests run across all cores by default, through pytest-xdist.
Pass `-n0` to run them in one process, which a debugger needs and which restores per-test output order.

### End-to-end tests

`uv run tox -e e2e` takes small submissions from the upload with `grz-cli` through `grzctl process`, against S3 in a container.
It needs docker or podman, and the default `pytest` run skips it.
[tests/e2e/README.md](tests/e2e/README.md) describes the scenarios and how to add one.

### Database tests

Database tests should use the fixtures from `grz_db.testing` (`db` is the usual entry point) rather than constructing their own engine.
These fixtures parametrize each test over both sqlite and PostgreSQL, so a test that builds its own engine instead only ever exercises sqlite.

The PostgreSQL half is skipped when `pg_config` is not on your `PATH`, and pytest reports this as skips rather than failures.
A green run with a large skip count can therefore mean half the database tests never executed, so check the skip count rather than only the exit status.

## Code formatting and linting

This project uses ruff for code formatting and linting.

To check code formatting and linting, run the following from the repository root:

```bash
uv run ruff check
```

Some errors can automatically be fixed by ruff:

```bash
uv run ruff check --fix
```

To auto-format the code, run:

```bash
uv run ruff format
```

### Markdown

Markdown files are formatted with [rumdl](https://rumdl.dev), configured in `pyproject.toml`.
It puts one sentence per line, so that a diff shows the changed sentence.
It also aligns the table columns, so that a table reads as one in plain text too.
The changelogs are excluded, since release-please writes them.
A sentence is split only before a capital letter or code, so that a PR reference such as `(#123)` stays on the line of its bullet.

```bash
uv run rumdl fmt          # format
uv run rumdl fmt --check  # check, as CI does
```

## Docstrings

Docstrings use ReST field lists.
Do not use Google-style `Args:` / `Returns:` sections.

```python
def get_submission(self, submission_id: str) -> Submission | None:
    """Retrieve a submission and its state history.

    :param submission_id: Submission ID of the submission to retrieve.
    :returns: The :class:`Submission`, or ``None`` if no submission has that ID.
    """
```

Keep the whole description above the field list.
A paragraph placed after `:raises:` is rendered detached from the description.

Mark code with double backticks.
A single backtick is a different role in ReST, so `` `like this` `` does not render as a literal.

## Raising errors

Every expected failure is a `GrzError` from `grz_common.exceptions`.
Its class sets the failure reason that grzctl records.
[Error handling](packages/grzctl/docs/error-handling.md) explains the reasons for GRZ operators.

```text
GrzError
├── SubmissionRejectedError
│   ├── MissingSubmissionFileError   file_not_found
│   ├── SubmissionValidationError    validation_error
│   ├── DecryptionError              decryption_error
│   └── DuplicateUploadError         duplicate_tang
├── IncompleteSubmissionError        incomplete_submission
├── SubmissionCleanedError           submission_cleaned
├── ConfigurationError               configuration_error
├── TransferError                    transfer_error
│   ├── DownloadError
│   │   └── MissingObjectError
│   ├── UploadError
│   └── NetworkError
├── EncryptionError                  encryption_error
├── DetailedQCError                  detailed_qc_error
├── PruefberichtGenerationError      pruefbericht_generation_error
└── PruefberichtRejectedError        pruefbericht_rejected
```

The errors of grz-db that reject a duplicate map to `duplicate_tang` and `duplicate_initial`, and the one that refuses to guess between cases maps to `ambiguous_case`.
A `KeyboardInterrupt` maps to `interrupted`, and grzctl turns SIGTERM into one.
Every other exception maps to `unknown`.

grzctl follows the chain of causes that `raise ... from e` builds.
The first exception in it whose class has a reason decides the reason.
So a `RuntimeError` raised from a `DecryptionError` records `decryption_error`, with the message of the `DecryptionError`.

When you raise an error:

- Wrap a library error once, at the code that knows what the call meant.
  An S3 client does not know that a bucket is the inbox, but the download worker does.
  So the download worker turns a missing inbox object into a `MissingSubmissionFileError`.
- Chain the cause with `raise ... from e`.
  The log then keeps the library's traceback.
- Do not raise a builtin exception, such as `ValueError`, for an expected failure.
  Its reason is `unknown`, unless it chains a `GrzError`.
- Do not call `sys.exit` below the command line layer.
  `SystemExit` passes every `except Exception`, so no cleanup runs.
- Give every new `GrzError` subclass a failure reason.
  A test fails for a subclass that maps to `unknown`.
- Cleanup after a failure logs its own errors.
  It never replaces the original error.

### S3 errors

S3 answers a HEAD request without a body, so botocore reports only the HTTP status as the error code.
A `403` can then mean rejected credentials, and a `404` a missing bucket.
For these two codes, `grz_common.transfer.head_object()` sends a GET request without a `Range` header and sorts the error code of that answer.
Uploads and the download of `metadata.json` start with `head_object()`, so their first request already tells a faulty setup from a missing object.
File downloads start with the GET request of `S3Downloader`, whose answer carries the real error code.

`S3MultipartUploader` calls the S3 client itself, so every error it gets is a `ClientError` with the error code.

## Static type checking

This project uses mypy for static type checking.
To run type checking, run the following from the repository root:

```bash
uv run mypy
```

## Updating dependencies

Dependencies are specified in each package's `pyproject.toml` file.
After changing dependencies, use `uv sync` to update the virtual environment for a specific package.

`uv` will only update the environment if the dependencies cannot be satisfied with the existing packages in the environment (see also `uv.lock` file).
To update dependencies to their latest versions, use the `--upgrade` flag:

```bash
uv sync --all-packages --all-groups --all-extras --upgrade
```

## Debugging Textual

Start the remote Textual debugging console on the machine you will use to debug the Textual app.

```text

uv run textual console

```

Use the `TEXTUAL=devtools` environment variable to instruct Textual to connect to the remote debug console.

``` shell
TEXTUAL=devtools uv run grzctl db --config-file config.db.yaml tui
```

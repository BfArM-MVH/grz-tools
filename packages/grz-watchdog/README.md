# grz-watchdog

A prototype of a snakemake workflow for the grz-ingest process.
Each submission runs through [`grzctl process`](../grzctl/docs/process.md), which validates, re-encrypts and archives it in one streaming pass and submits its Prüfbericht.
The workflow finds the submissions, runs the detailed QC workflow for the selected ones, cleans the inboxes and keeps the database up to date.
Can be run to process a single (known) target (see `process-single`), a batch of (unknown) targets (see `process-batch`) or continuously scan inboxes for new targets (see `daemon`).

## Setup

### Installation

This project is managed using `pixi` and requires a recent pixi version (`>=0.58.0`).

```sh
pixi install
```

The pixi tasks below first install the grz packages into this environment, including `grz-check`, which `grzctl process` validates with.

Alternatively, build a docker image from the provided `Dockerfile` and run that.
Its default entrypoint is `daemon`.

### Configuration

The following environment variables allow customization of certain paths:

```sh
GRZ_WATCHDOG_WORKDIR=/path/to/workdir  # where watchdog will store its results and basepath for relative dirs.
GRZ_WATCHDOG_SNAKEMAKE_PROFILE=/path/to/your/custom/snakemake/profile
```

Setting `GRZ_WATCHDOG_WORKDIR` is strongly recommended, otherwise the default workdir is relative to the project directory of grz-watchdog, i.e., `grz-watchdog/workdir`.
Note that `GRZ_WATCHDOG_SNAKEMAKE_PROFILE` isn't respected properly at the moment, please supply `--configfile ${GRZ_WATCHDOG_SNAKEMAKE_PROFILE}` to your invocations for the time being.

Example grz-watchdog configuration (refer to schema at `workflow/schemas/config.schema.yaml` for details):

```yaml
monitor:
  interval: 30  # The interval in seconds for monitoring.
batch:
  limit: 5  # The batch processing limit.

estimates: # Estimates of certain properties of grz-watchdog and its components
  speed: # Estimates of processing speeds in MB/s
    process: 100  # grzctl process: download, validation, re-encryption and archival in one pass
    qc: 10  # detailed QC workflow

on-failed-validation: "do-nothing"  # Action to take on a rejected submission, see "Rejected submissions" below. "do-nothing" or "cleanup"
auto-cleanup: "inbox"  # The auto-cleanup strategy: "inbox" cleans the inbox of a finished submission, "none" keeps it.

handlers:
  # What to do when the workflow encounters an error.
  # Placeholder '{log}' points to main snakemake log.
  # For example, to send a mail with the contents of the log:
  #   "mail -s 'grz-watchdog error' send-mail-to@recipient.domain < {log}"
  on-error: "echo 'Failed running grz-watchdog, check logs at {log}'; cat {log}"
  on-start: "echo 'Starting grz-watchdog.'"
  on-success: "echo 'Successfully finished grz-watchdog run.'"


grzctl_config: "/path/to/grzctl.yaml"  # The grzctl config, see "grzctl config" below. grz-watchdog processes every inbox listed in it. Prefer an absolute path.

monitoring:  # Optional. Without it, no monitoring report is sent.
  url: "https://script.google.com/macros/s/<deployment>/exec"  # Intake URL of the GRZ monitoring sheet. grz-watchdog reports to it once a day, best effort. The token comes from GRZ_MONITORING_TOKEN.

qc:
  revision: "v4.0.0"
  reference_directory: "/path/to/qc/references"
  prepare-qc:
    mode: download  # download pre-built indices (or build yourself)
  run-qc:
    extra: "" # extra args to GRZ_QC_Workflow nextflow invocation
    configs:
      - "/path/to/configs/nextflow.cfg"
    profiles:
      - conda  # or docker or …
```

### grzctl config

`grzctl process` needs two sections of the grzctl config that the single grzctl steps did not use.
The [example config](../grzctl/examples/config.process.yaml) of grzctl shows both, and [Processing a submission](../grzctl/docs/process.md#config-keys) describes their keys.

```yaml
archives:
  interrogation:  # grzctl process stages the re-encrypted files here, before it copies them to their archive.
    s3:
      endpoint_url: "https://archive.s3.example.com"
      bucket: "grz-archive-interrogation"

detailed_qc:
  local_storage: "/path/to/local_storage"  # grzctl process writes the decrypted files of a submission selected for detailed QC here.
  salt: "detailed-qc-salt"  # Salt for the random part of the selection
  target_percentage: 2.0  # Target percentage of a submitter's submissions selected for detailed QC. 0 disables the selection.
```

The interrogation bucket must be on the same S3 endpoint as both archives, see the [S3 permissions](../grzctl/README.md#s3-permissions).
`detailed_qc` replaces the former `qc.selection_strategy` of the grz-watchdog config.
grz-watchdog runs the detailed QC workflow as a job of its own, with the settings of `qc` in its config.
So it ignores `detailed_qc.auto_run` and `detailed_qc.shell_command`.
It removes the decrypted files of a submission from `detailed_qc.local_storage` once the QC results are in the database.

### Rejected submissions

`grzctl process` can fail for a reason that the LE has to act on: `file_not_found`, `validation_error`, `decryption_error`, `duplicate_tang` or `duplicate_initial`.
grz-watchdog treats such a rejected submission as an expected outcome and goes on with the other submissions.
The database records the state `Error` with the reason, and `on-failed-validation: "cleanup"` cleans the inbox of the submission.
The log shows `REJECTED: submission <submission ID> (<reason>)` with the log file of `grzctl process`, once at the rejection and once more at the end of the run.

A batch run also records the rejections in the table `<results>/rejected.tsv`.
The table is in long format: one row per rejection, with the columns `rejected_at` (UTC), `submitter_id`, `inbox`, `submission_id`, `failure_reason` and `log`.
It lasts across runs, and each batch run adds the rejections that it lacks, including those of single runs and of the daemon.

Any other failure fails the run, see [Error handling](../grzctl/docs/error-handling.md).
Batch and daemon mode do not pick up a submission in state `Error` again.
Once the cause is fixed, process it by its submission ID, see below.
`grzctl process` then resumes it: it skips the files that are already staged, and it does not archive or report again what is already archived or reported.

### Secrets

grzctl reads every field of its config from an environment variable as well.
The variable's name follows the field's path, e.g. `GRZ_LEISTUNGSERBRINGER__<LE>__INBOX_BUCKETS__<INBOX>__SECRET` or `GRZ_PRUEFBERICHT__CLIENT_SECRET`.
If the grzctl config leaves out the S3 credentials of an inbox, an archive or the interrogation bucket, or the Prüfbericht client secret, `grz-watchdog` requires the corresponding environment variable and refuses to start without it.
Key passphrases can come from the config, from such a variable, or from `C4GH_PASSPHRASE`.
With `monitoring.url` configured, the intake token of the GRZ monitoring sheet must come from `GRZ_MONITORING_TOKEN`.

### QC references

If you already have reference indices for the QC workflow, copy them to the `reference_directory` specified in the config and `mkdir -p "<resources>/shared_qc_launchdir"` (a marker so snakemake doesn't unnecessarily re-run building reference indices).
Otherwise, `grz-watchdog` will build the references the first time they are needed.

### Resources

To help snakemake schedule jobs, define available resources either in your snakemake profile or via the corresponding cli options.
For example

```yaml
cores: 64
resources:
  mem_mb: 60_000      # total available memory
  disk_mb: 4_000_000  # total available storage space
set-threads:
  process: 8          # files that grzctl process streams at once (default: 4)
```

`grzctl process` streams the files, so it only needs disk space for the decrypted copy of a submission that it expects to be selected for detailed QC.
Its [memory use](../grzctl/docs/process.md#memory-use) grows with the number of threads.

### Miscellaneous remarks

- to control where pixi environments are stored, refer to [detached-environments](https://pixi.sh/dev/reference/pixi_configuration/#detached-environments)
- to control where pixi packages caches are stored, refer to TODO
- to control where nextflow's conda caches are stored, refer to TODO

## Examples

A general remark: Any non grz-watchdog specific arguments/options are passed as is on to snakemake.
That means you can easily:

- specify snakemake profiles to use,
- enable verbose output (`-v`/`-vv`/`…`),
- use custom loggers,
- enable `--keep-going`
- enable `--rerun-incomplete`,
- control how temp files are handled (`--notemp`, `--delete-temp-output`),
- stop before a rule (`--omit-from clean`) and resume later,
- … etc …

### Processing a specific submission ID

Process a specific submission by supplying the submitter ID, inbox name and submission ID.
By default, whether QC will be performed is determined automatically using the section `detailed_qc` of the grzctl config:

```sh
SUBMITTER_ID="123456789"
INBOX="inbox1"
SUBMISSION_ID="123456789_2025-09-22_aabbccdd"
pixi run process-single ${SUBMITTER_ID} ${INBOX} ${SUBMISSION_ID} --configfile /path/to/watchdog/config.yaml
```

To forcefully enable/disable QC, use options `--force-with-qc/--force-without-qc`, e.g.:

```sh
pixi run process-single ${SUBMITTER_ID} ${INBOX} ${SUBMISSION_ID} --force-without-qc --configfile /path/to/watchdog/config.yaml
```

The options set `detailed_qc.target_percentage` to 100 or 0 for this run, through the environment variable `GRZ_DETAILED_QC__TARGET_PERCENTAGE`.
A selection that an earlier run stored in the database stands.
`grzctl process` only selects initial submissions, so `--force-with-qc` has no effect on any other submission type.

### Batch Processing

Depending on the `batch: limit` in `config/config.yaml`, determine and take up to `limit` submissions ready for processing (by means of an automatic inbox scan) and submit these:

```sh
pixi run process-batch --configfile /path/to/watchdog/config.yaml
```

(will be executed within `$GRZ_WATCHDOG_WORKDIR` by default; can be overwritten by appending `--directory /some/other/path` or re-defining `$GRZ_WATCHDOG_WORKDIR`).

### Daemon Mode

To start the daemon, invoke:

```sh
pixi run daemon --configfile /path/to/watchdog/config.yaml
```

This will constantly monitor the configured inboxes and check for new submissions and sync them to the database.
Then, submissions available for processing (determined by their state in the database) are pushed to the job queue automatically.

## Running with different executors

Because `grz-watchdog` is a snakemake workflow, you can choose from any of the [available executor plugins](https://snakemake.github.io/snakemake-plugin-catalog/index.html), e.g., `slurm` or `kubernetes`. ([Or write your own](https://github.com/snakemake/snakemake-interface-executor-plugins)) For example, to use slurm, additionally install `snakemake-executor-plugin-slurm`, then enable `--executor slurm` on the commandline ad-hoc or in your snakemake profile.
You will likely also want to specify `--jobs N` to specify the number of jobs to be run in parallel.

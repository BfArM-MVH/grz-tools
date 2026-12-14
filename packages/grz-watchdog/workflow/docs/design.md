# Design of grz-watchdog

`grz-watchdog` should act as an automated data steward for the GRZ.
Most importantly, all steps that `grz-watchdog` manages should also be executable manually by a data steward to aid in debugging and error recovery.

## Pipeline Overview

`grzctl process` streams a submission from the inbox to its archive: it decrypts, validates and re-encrypts each file in one pass, without storing it in between.
It also submits the Prüfbericht and decides whether the submission goes through the internal QC.
[Processing a submission](../../../grzctl/docs/process.md) describes it in detail.

```mermaid
flowchart TD
    n1["Inbox"] --> n2["grzctl process<br>(Decrypt, Validate, Encrypt)"]
    n2 -.-> n12["Submission Database"]
    n2 --> n15["Valid?"]
    n9["Consent?"] -- Yes --> n8["Archive<br>(Fully Consented)"]
    n9 -- No/Partial --> n10["Archive<br>(Other)"]
    n12 --> n13["Tätigkeitsbericht"]
    n15 -- Yes --> n9
    n15 -- No --> n19["Rejected"]
    n19 -. if configured .-> n18
    n10 --> n6["Submit Prüfbericht"]
    n8 --> n6
    n6 -.-> n12
    n6 --> n17["Internal QC?"]
    n17 -- Yes --> n16["Internal QC Pipeline"]
    n16 --> n18["Clean"]
    n17 -- No --> n18
    n16 -.-> n12

    n1@{ shape: das}
    n2@{ shape: proc}
    n12@{ shape: db}
    n15@{ shape: decision}
    n6@{ shape: proc}
    n9@{ shape: decision}
    n8@{ shape: das}
    n13@{ shape: doc}
    n10@{ shape: das}
    n17@{ shape: decision}
    n16@{ shape: proc}
    n18@{ shape: proc}
    n19@{ shape: rect}
```

In the workflow, the checkpoint `process` covers everything up to the Prüfbericht.
The rules `qc`, `process_qc_results` and `clean` follow as jobs of their own.

## Submission Lifecycle

In case of any errors or explicit termination requests, `grz-watchdog` should be able to gracefully resume from any combination of submission states.
The major exception is any submission in an Error state (see lifecycle below), which would require manual intervention.

```mermaid
flowchart TD
    n1["Uploading"] --> n2["Uploaded"]
    n2 --> n3["Processing"]
    n3 --> n4["Processed"] & n5["Error"]
    n4 --> n15["Reporting"]
    n15 --> n16["Reported"]
    n15 -- Report Failed --> n5
    n16 -- 2% --> n23["QCing"]
    n23 --> n24["QCed"] & n5
    n25["Cleaning"] --> n22["Cleaned"] & n5
    n24 --> n25
    n16 -- 98%  --> n25
    n22 --> n26["Finished"]

    n1@{ shape: rect}
    n2@{ shape: rect}
    n3@{ shape: rect}
    n4@{ shape: rect}
    n5@{ shape: rect}
    n15@{ shape: rect}
    n16@{ shape: rect}
    n23@{ shape: rect}
    n24@{ shape: rect}
    n25@{ shape: rect}
    n22@{ shape: rect}
    n26@{ shape: rect}
```

A rejected submission, such as an invalid one, ends in Error.
If its inbox is cleaned, the Error state is recorded again after Cleaned, so that it stays the latest state.
A batch run records each rejection in the table `<results>/rejected.tsv`, see the rule `rejections`.

## Submission Database

Submissions are tracked within an SQL database at each GRZ.

This database consists of three tables, described in the following sections.

(?) Do we need a schema versioning system or can we let sqlmodel + alembic handle this?

### `submissions`

Columns:

1. `id` (primary key, str)
2. `tanG` (unique nullable str)
    - after phase 0 this column must be null once a submission's test report has been successfully submitted.
3. `pseudonym` (nullable str)
    - during phase 0 this will be the local case ID
    - if tanG is null then we know that this is a real RKI psuedonym instead of a local case ID

### `submission_states`

Columns:

1. `submission_id` (primary key, str, maps to `id` in `submissions`)
2. `timestamp` (str, ISO 8601 format)
3. `author` (str?
   key signature?)
4. `state` (enum of lifecycle states)
5. `data` (additional data on state in JSON)
  - e.g. public key fingerprint of key used to encrypt
  - QC metrics after pipeline finished
    - Need both metadata/LE-provided numbers and GRZ computed numbers.

### `submission_changes`

Columns:

1. `submission_id` (primary key, str, maps to `id` in `submissions`)
2. `timestamp` (str, ISO 8601 format)
3. `author`
4. `change` (e.g. modification, deletion, transfer to BfArM)
5. `data`

Very similar to submission lifecycle table, merge with?

## Pipeline Details

### `grzctl process`

- prevent snakemake from filling up disk space while a few cores are free
  - `grzctl process` only writes a submission to disk if it expects it to be selected for QC, so its disk resource is the submission data size, or nothing without a QC selection
  - the QC pipeline takes up >4x input data size total disk space, including input data, so its disk resource depends on the submission data size as well

## Miscellaneous

- Decide on sampling logic for ensuring >=2% and >=1/month of submissions are QCed
- Decide on retry logic for test report API
- Can use [Florian's tool](https://github.com/Hoeze/snakemk_util) to test snakemake rules outside of a workflow
- verify submission ID on our side since it is deterministic
- need to verify submission metadata QC numbers are within 5% of internal QC pipeline numbers
- ensure QC pipeline version + commit hash stored in logs
- track resource consumption for each submission to estimate costs
  - inbox storage / time
  - archive storage
  - CPU hours
  - memory
  - walltime
  - others?
- updating watchdog
    1. Ctrl+C to initiate shutdown of old watchdog and stop accepting new submissions
    2. Start new watchdog instance that starts on unprocessed submissions
- what if we get same submission ID and/or tanG after cleaning from inbox?

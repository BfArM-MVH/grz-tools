# Case tracking

A _case_ groups the submissions belonging to one patient.
`populate` and `backfill` link each non-`test` submission to a case through its `submitter_id` and `local_case_id`, and store the link on `submissions.case_id`.
A submission stays unlinked when that pair is incomplete or names more than one patient, see [Finding the unlinked rows later](#finding-the-unlinked-rows-later).
This page covers what a case is, what the upgrade does to existing data, and how to repair a link by hand.

> ⚠️ **After `grzctl db upgrade`, run `db case list-unlinked`.**
> The upgrade does not link every row, and it names the keys it refused to group only once, in its log.
> The two listing commands report the same state at any later time.
> See [Upgrading an existing database](#upgrading-an-existing-database).

- [Concepts](#concepts)
- [One initial submission per case](#one-initial-submission-per-case)
- [Upgrading an existing database](#upgrading-an-existing-database)
- [Repairing links by hand](#repairing-links-by-hand)
- [Populate and backfill](#populate-and-backfill)
- [Command reference](#command-reference)

## Concepts

A case has three identifying columns, and they are not equally authoritative:

| Column          | Description |
| --------------- | ----------- |
| `psn`           | The RKI pseudonym. The authoritative identity, unique once assigned. |
| `submitter_id`  | The Leistungserbringer that sent the submissions. |
| `local_case_id` | The case identifier that the submitter uses for the patient. |

`psn` is the identity.
`submitter_id` and `local_case_id` are a _resolution key_, used to locate a case before a `psn` exists.
A partial unique index keeps the pair unique wherever both halves are present.
Neither half is required, so a future flow can resolve a case by `psn` alone.

Two naming traps are worth knowing before you read any query:

- **`Submission.pseudonym` is the case's `psn`, not a column.**
  It is read through `case_id` and stays empty until a psn is assigned.
  The submitter's `localCaseId` is `submissions.local_case_id`.
  The quarterly report keys the index donor on `local_case_id` until psns exist; the index donor's own `donorPseudonym` is the literal `"index"`.
- **A redaction placeholder is not a case key.**
  Archived documents carry either an empty `localCaseId` or `REDACTED_LOCAL_CASE_ID`.
  Neither identifies a patient, so neither opens or resolves a case.
  Restore the submitter's value first when you work from an archived copy.

`test` submissions are never case-tracked.
Their `case_id` stays NULL permanently, and the `db case` commands refuse to link them.

## One initial submission per case

A case may have at most one `initial` submission that passed basic QC.
A partial unique index enforces it, so the rule holds no matter which door a write arrives at.

Linking itself is permissive.
Several `initial` submissions may share a case while their basic QC is still pending, because the data alone cannot tell a re-upload from a genuine duplicate.
The rejection lands when a second one tries to _pass_.

`grzctl validate` asks the question before doing the work.
When the case already has a QC-passed initial, validation stops, the submission's `basic_qc_passed` is set to false, and the state log records an `ERROR` with failure reason `duplicate_initial`.
The same handling applies to a rival that passes while this submission is being validated.

`grzctl download` asks it as well, as soon as the metadata is in, so that the files of a rejected submission are never transferred.
The metadata is stored first (`--populate`), so a rejected submission keeps its metadata, donors and case, exactly as if validation had rejected it.
A case key that matches several cases does not stop the download, as it does not stop populate: the submission stays unlinked, and validation raises the error, with failure reason `ambiguous_case`, if it is still there.

With `--no-update-db`, nothing is written, so the check only logs a warning.

## Upgrading an existing database

The cases migration renames `submissions.pseudonym` to `submissions.local_case_id`, adds the `cases` table and `submissions.case_id`, groups existing submissions by `(submitter_id, local_case_id)`, and creates one case per group.

**Run the upgrade:**

```bash
grzctl db upgrade
```

Some rows are deliberately left unlinked:

- rows missing either half of the key
- `test` submissions
- rows whose key is shared by more than one QC-passed `initial` submission.
  This needs a human to fix: a key naming two QC-passed initials names two patients, so no case is created for it and every submission carrying it keeps `case_id` NULL:

```text
WARNING  [alembic.runtime.migration] cases backfill: 2 submitter-local case key(s) are
shared by more than one QC-passed 'initial' submission, so they identify no single patient.
No case is created for them and every submission carrying one keeps case_id NULL:
  (260914050, patient-0042): 2 QC-passed initial submissions
  (260914050, patient-0117): 3 QC-passed initial submissions
```

NULL is the "not yet resolved" state here, not a failure.
Nothing is lost, and a later flow can still resolve these submissions by `psn`.
Merging two patients into one case would have been the destructive choice, because unpicking it means one `db case unlink` per submission and the key that caused the merge tells you nothing about which submission belongs where.

### Finding the unlinked rows later

The following commands report the same database inconsistencies as the `db upgrade`:

```bash
grzctl db case list-unlinked          # every unlinked submission, with the reason for each
grzctl db case list-ambiguous-keys    # just the keys that name more than one patient
```

Run `list-unlinked` first.
It reports four reasons:

| Reason                       | Meaning |
| ---------------------------- | ------- |
| `key_names_several_patients` | The key was reused across patients, so it names no single one. |
| `incomplete_key`             | No submitter, or a localCaseId that is still a redaction placeholder. |
| `type_unknown`               | Not populated yet, so the submission's type is unknown. |
| `not_linked_yet`             | The key is usable and names one patient. |

The first two describe a key, and a key does not improve by being retried, so they need a person.
The last two describe a submission that has not been through populate or backfill with case resolution on, so the next run links it.
The summary line counts the first two, and a run reporting zero of them needs no further attention.

Resolving one of these means deciding which submissions belong to which patient, then creating a case per patient and linking its submissions:

```bash
grzctl db case create 260914050 patient-0042 --psn RKI-000123
grzctl db case relink 260914050_2025-03-11_a1b2c3d4 7
```

## Repairing links by hand

Cases are normally created by `populate`.
The commands below exist for repair.

```bash
grzctl db case list                  # every case with its linked-submission count
grzctl db case show 7                # one case and its submissions, with basic QC state
grzctl db case show 7 --json         # same, machine-readable
grzctl db case list-unlinked         # submissions with no case, and why
grzctl db case list-ambiguous-keys   # keys that name more than one patient
```

`db case show` lists each submission's basic QC state, which is how you see which `initial` holds the case's QC-passed slot.

```bash
grzctl db case create SUBMITTER_ID LOCAL_CASE_ID [--psn PSN]
grzctl db case modify 7 psn RKI-000123
grzctl db case relink SUBMISSION_ID CASE_ID
grzctl db case unlink SUBMISSION_ID
grzctl db case delete 7
```

**Four behaviours worth knowing before you use them:**

- `relink` moves a submission between cases.
  It cannot leave it linked to none, and it still refuses a move that would give the target case a second QC-passed initial.
- `unlink` is the only route back to NULL.
- Either one leaves the vacated case as it is, so a case may end up empty.
- `delete` refuses a case that still has submissions linked.
  Unlink them first.

## Populate and backfill

`populate` and `backfill` resolve the case from the metadata and write the link like any other missing value.
Three rules differ from ordinary columns:

- `--allow-overwrite` cannot name the case link, so replacing one takes `--force`.
  Undoing a deliberate `db case relink` should not ride along with a field overwrite.
- `--ignore-field case_id` skips case resolution altogether.
- `grzctl download --populate` and `grzctl process` skip it by themselves once a submission has a link, so a rerun after `db case relink` keeps the repair.
  This holds for `download --force` as well.
  The duplicate initial check then asks about the linked case, not about the metadata key.

A case that cannot be resolved does not cost the submission the rest of its metadata.
Everything else is written, and `backfill` reports the submission under its own counter:

```text
Done. Updated: 1834
  Up to date: 12
  Not in bucket (split consent): 3
  Would overwrite (needs --force): 0
  Case link unresolved: 2 (also counted above)
  Errors: 0
```

Re-running links those submissions once the cause is cleared.

Note that `download --populate` does not surface an unresolvable case.
The download succeeds, the submission is left unlinked, and only a later `backfill` or `populate` reports it.

## Command reference

| Command                                                        | Purpose |
| -------------------------------------------------------------- | ------- |
| `grzctl db case list [--json]`                                 | All cases with their linked-submission counts. |
| `grzctl db case list-unlinked [--json]`                        | Submissions with no case, each with the reason. |
| `grzctl db case list-ambiguous-keys [--json]`                  | Keys carrying more than one QC-passed initial. |
| `grzctl db case show CASE_ID [--json]`                         | One case, its columns and its submissions. |
| `grzctl db case create SUBMITTER_ID LOCAL_CASE_ID [--psn PSN]` | Create a case by hand. |
| `grzctl db case modify CASE_ID KEY VALUE`                      | Change `local_case_id`, `psn` or `submitter_id`. |
| `grzctl db case relink SUBMISSION_ID CASE_ID`                  | Move a submission to a different case. |
| `grzctl db case unlink SUBMISSION_ID`                          | Detach a submission from its case. |
| `grzctl db case delete CASE_ID`                                | Delete a case that has no submissions linked. |

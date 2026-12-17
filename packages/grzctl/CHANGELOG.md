# Changelog

## [6.0.2](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v6.0.1...grzctl-v6.0.2) (2026-12-17)


### Bug Fixes

* **grzctl:** count archived submissions as cases in report monitoring ([#789](https://github.com/BfArM-MVH/grz-tools/issues/789)) ([5d44012](https://github.com/BfArM-MVH/grz-tools/commit/5d44012f904a80fbf6d190130e71496a560831ae))

## [6.0.1](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v6.0.0...grzctl-v6.0.1) (2026-12-15)


### Bug Fixes

* **grzctl:** require grz-db 5 ([#786](https://github.com/BfArM-MVH/grz-tools/issues/786)) ([7dd9ec3](https://github.com/BfArM-MVH/grz-tools/commit/7dd9ec36cfef782da51782f3a2f70b862ad61874))

## [6.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v5.2.0...grzctl-v6.0.0) (2026-12-09)


### ⚠ BREAKING CHANGES

* **grzctl:** a grzctl config now needs `archives.interrogation` and `detailed_qc`. A config without them fails at load time for every grzctl command, not only for `process`. So does a config whose inbox uses an archive bucket. `grzctl db should-qc` reads its salt from `detailed_qc.salt` or `--salt`, no longer from `GRZCTL_SHOULD_QC_SALT`. `grzctl decrypt` refuses a file that the download log does not record as downloaded ([#684](https://github.com/BfArM-MVH/grz-tools/issues/684)); files fetched with another tool need `--no-check-download-logs`.

### Features

* **grz-common,grz-db,grzctl:** Record the version of grz-cli used by the LE into the database ([#738](https://github.com/BfArM-MVH/grz-tools/issues/738)) ([bc0ca37](https://github.com/BfArM-MVH/grz-tools/commit/bc0ca3749e1691bd677a972b5520174aba37bf79))
* **grz-common,grzctl:** download the files of a submission in parallel ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))
* **grz-common,grzctl:** record every failed file of a streamed submission ([#685](https://github.com/BfArM-MVH/grz-tools/issues/685)) ([94072da](https://github.com/BfArM-MVH/grz-tools/commit/94072dac777ae0f8d81932b505c24b457f627ff4))
* **grz-common,grzctl:** stop parallel downloads one level further on ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))
* **grz-common,grzctl:** verify S3 uploads with Content-MD5 and ETags, and move S3 transfers to pipeline stages ([#684](https://github.com/BfArM-MVH/grz-tools/issues/684)) ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))
* **grzctl:** add the streaming process command and detailed QC selection ([#686](https://github.com/BfArM-MVH/grz-tools/issues/686)) ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** decrypt only files that the download log records as ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))


### Bug Fixes

* **grz-cli,grzctl:** require grz-common 4.2 and grz-db 4.2 ([#733](https://github.com/BfArM-MVH/grz-tools/issues/733)) ([6f06c0b](https://github.com/BfArM-MVH/grz-tools/commit/6f06c0b3a7870fd70ab8022b05094dfb056f6f2d))
* **grz-cli:** draw the progress bars with block characters ([6f06c0b](https://github.com/BfArM-MVH/grz-tools/commit/6f06c0b3a7870fd70ab8022b05094dfb056f6f2d))
* **grz-cli:** record a grz-check read error of a file as a failed ([6f06c0b](https://github.com/BfArM-MVH/grz-tools/commit/6f06c0b3a7870fd70ab8022b05094dfb056f6f2d))
* **grz-cli:** upload through grz-common's S3MultipartUploader ([6f06c0b](https://github.com/BfArM-MVH/grz-tools/commit/6f06c0b3a7870fd70ab8022b05094dfb056f6f2d))
* **grz-common:** let Worker.validate pass an error that the files did ([94072da](https://github.com/BfArM-MVH/grz-tools/commit/94072dac777ae0f8d81932b505c24b457f627ff4))
* **grz-common:** retry S3 requests in botocore's standard mode ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))
* **grzctl:** ask BfArM after an interrupt while the Prüfbericht is sent ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** check the metadata version policy of the inbox in process ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** check the placeholders of detailed_qc.shell_command at ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** count the submissions of grzctl process as archived in report monitoring ([#753](https://github.com/BfArM-MVH/grz-tools/issues/753)) ([3591516](https://github.com/BfArM-MVH/grz-tools/commit/3591516d3a6b83c4297feeb081c65400118aaaac))
* **grzctl:** decide db should-qc with the detailed_qc settings of the ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** delete stale QC prefetch copies after any failed step of ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** disable the detailed QC selection at a target of 0 in ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** do not resend a Prüfbericht after a run that stopped in ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** fail a step whose end state cannot be recorded ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** finish a clean that finds nothing left to delete ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))
* **grzctl:** record the grz-cli version in grzctl process ([3591516](https://github.com/BfArM-MVH/grz-tools/commit/3591516d3a6b83c4297feeb081c65400118aaaac))
* **grzctl:** record the upload timing in grzctl process ([3591516](https://github.com/BfArM-MVH/grz-tools/commit/3591516d3a6b83c4297feeb081c65400118aaaac))
* **grzctl:** warn only about state transitions that the flow of the ([acc7efc](https://github.com/BfArM-MVH/grz-tools/commit/acc7efc259d5f8de3da12f807ef4e634c9ffc571))

## [5.2.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v5.1.3...grzctl-v5.2.0) (2026-11-10)


### Features

* **grz-common:** derive the upload timing of a submission from its ([dda2e06](https://github.com/BfArM-MVH/grz-tools/commit/dda2e06b0494779ef54bfc1dc237842b44a51196))
* **grz-db:** add `Submission.is_qc_passed_initial` ([dda2e06](https://github.com/BfArM-MVH/grz-tools/commit/dda2e06b0494779ef54bfc1dc237842b44a51196))
* **grz-db:** record when a submission's upload started and finished ([dda2e06](https://github.com/BfArM-MVH/grz-tools/commit/dda2e06b0494779ef54bfc1dc237842b44a51196))
* **grz-pydantic-models:** add `month_date_bounds` ([dda2e06](https://github.com/BfArM-MVH/grz-tools/commit/dda2e06b0494779ef54bfc1dc237842b44a51196))
* **grzctl:** add `report monitoring` for the GDC monitoring dashboard ([#741](https://github.com/BfArM-MVH/grz-tools/issues/741)) ([dda2e06](https://github.com/BfArM-MVH/grz-tools/commit/dda2e06b0494779ef54bfc1dc237842b44a51196))


### Bug Fixes

* **grz-common:** drop SQLite's DDL banner too, so cron runs stay silent ([dda2e06](https://github.com/BfArM-MVH/grz-tools/commit/dda2e06b0494779ef54bfc1dc237842b44a51196))
* **grz-db:** require grz-pydantic-models 4.2.0 ([dda2e06](https://github.com/BfArM-MVH/grz-tools/commit/dda2e06b0494779ef54bfc1dc237842b44a51196))
* **grzctl:** show only the last run of a resumed upload in grzctl list ([dda2e06](https://github.com/BfArM-MVH/grz-tools/commit/dda2e06b0494779ef54bfc1dc237842b44a51196))


### Documentation

* **grz-cli,grzctl:** add example config files ([#750](https://github.com/BfArM-MVH/grz-tools/issues/750)) ([3baa49a](https://github.com/BfArM-MVH/grz-tools/commit/3baa49a4d2a06defba315e7ccaa15fcda758fe30)), closes [#749](https://github.com/BfArM-MVH/grz-tools/issues/749)

## [5.1.3](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v5.1.2...grzctl-v5.1.3) (2026-10-29)


### Bug Fixes

* **grz-cli,grzctl:** require grz-common 4.0.3 ([#742](https://github.com/BfArM-MVH/grz-tools/issues/742)) ([323dc9f](https://github.com/BfArM-MVH/grz-tools/commit/323dc9f1c1ec735e975c28ed5105acaa87329f6c))

## [5.1.2](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v5.1.1...grzctl-v5.1.2) (2026-10-22)


### Bug Fixes

* **grz-cli,grzctl:** require grz-common 4.0.2 ([#737](https://github.com/BfArM-MVH/grz-tools/issues/737)) ([6bc5d89](https://github.com/BfArM-MVH/grz-tools/commit/6bc5d8942bf3568ba1037a52f8fa0a97ace71b50))

## [5.1.1](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v5.1.0...grzctl-v5.1.1) (2026-10-02)


### Bug Fixes

* **grz-db,grzctl:** require grz-pydantic-models 4.1 ([#715](https://github.com/BfArM-MVH/grz-tools/issues/715)) ([67dc636](https://github.com/BfArM-MVH/grz-tools/commit/67dc63699b391d1ffe3fe045453ecab6164b22ce))

## [5.1.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v5.0.0...grzctl-v5.1.0) (2026-10-02)


### Features

* **grz-pydantic-models,grzctl:** explain why a submission gives no research consent ([#709](https://github.com/BfArM-MVH/grz-tools/issues/709)) ([8ea4185](https://github.com/BfArM-MVH/grz-tools/commit/8ea4185811e68e1a8ecc3dbf0e209b716bd642d9))


### Bug Fixes

* **grz-common,grzctl:** write CLI log records apart from tqdm progress ([7436099](https://github.com/BfArM-MVH/grz-tools/commit/74360993747dbcbe010074da286328e2f6ae7bd8))
* **grzctl:** count inboxes and expired consents in db backfill dry runs ([7436099](https://github.com/BfArM-MVH/grz-tools/commit/74360993747dbcbe010074da286328e2f6ae7bd8))
* **grzctl:** print the db backfill report on stdout and logs on stderr ([#705](https://github.com/BfArM-MVH/grz-tools/issues/705)) ([7436099](https://github.com/BfArM-MVH/grz-tools/commit/74360993747dbcbe010074da286328e2f6ae7bd8))
* **grzctl:** show [dry-run] and full error text in db backfill ([7436099](https://github.com/BfArM-MVH/grz-tools/commit/74360993747dbcbe010074da286328e2f6ae7bd8))
* **grzctl:** tell missing from expired research consent in db backfill ([#707](https://github.com/BfArM-MVH/grz-tools/issues/707)) ([ab47894](https://github.com/BfArM-MVH/grz-tools/commit/ab4789451860f37662b52514e51370c3540f6035))

## [5.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v4.0.0...grzctl-v5.0.0) (2026-09-26)


### ⚠ BREAKING CHANGES

* **grzctl:** `pruefbericht.authorization_url`, `client_id`, `client_secret` and `api_base_url` are required. A config without them stops every grzctl command.
* **grzctl:** the grzctl config has no `keys` section. Each inbox names its private key. An inbox's `private_key_passphrase` comes before `C4GH_PASSPHRASE`.
* **grz-cli:** `Crypt4GH.prepare_c4gh_keys`, `Crypt4GH.decrypt_file`, `Submission.encrypt`, `EncryptedSubmission.decrypt`, `Worker.encrypt` and `Worker.decrypt` take `X25519PrivateKey` and `X25519PublicKey` objects instead of paths. The `Crypt4GH` key loaders return these objects.
* **grzctl:** `db.known_public_keys` in the grzctl config takes a list of keys. Move a path to a file to `db.known_public_keys_file`.
* **grz-db,grzctl:** `grzctl db submission populate` refuses to replace or remove a stored value without `--force` or `--allow-overwrite`. Its `--submission_date` option is renamed to `--submission-date`. Without it, `populate` takes the upload date from the metadata.json object in the inbox, and stops if the inbox has none. `grzctl upload` is removed. Use `grz-cli upload`. `grzctl db backfill` skips a submission with an undeclared destructive change, instead of writing the rest of it. grz-db removes `SubmissionChangeSet.withhold_destructive`, `SubmissionDiffCollection.withhold_destructive`, `SubmissionDiffCollection.has_pending_destructive` and `DonorsDiffCollection.has_pending_destructive`. Use `SubmissionChangeSet.undeclared_destructive_changes()` instead.
* **grzctl,grz-common:** `S3ConnectionBase.secret`, `S3ConnectionBase.session_token`, `Author.private_key_passphrase`, `InboxConfig.private_key_passphrase`, `InboxTarget.private_key_passphrase` and `PruefberichtModel.client_secret` are now `SecretStr | None`. Read them with `.get_secret_value()` or `grz_common.models.base.get_secret_value()`.
* **grzctl:** `db submission modify` and `--ignore-field` take `local_case_id` where they took `pseudonym`. In JSON output `pseudonym` is now the case's psn (null until assigned); the former value is under `local_case_id`.
* **grzctl:** unified config ([#635](https://github.com/BfArM-MVH/grz-tools/issues/635))

### Features

* **grz-cli,grz-common,grz-db,grzctl:** record why a submission failed and classify S3 errors ([#690](https://github.com/BfArM-MVH/grz-tools/issues/690)) ([f1d3fc8](https://github.com/BfArM-MVH/grz-tools/commit/f1d3fc804387c4fb6de861cccb6a99b521ac0056))
* **grz-cli:** accept the submitter private key inline ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-cli:** add keys.submitter_private_key_passphrase ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-common:** load crypt4gh keys in memory ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-common:** recommend grz-cli 3.0.0 in the bundled version policy ([bf3e6bf](https://github.com/BfArM-MVH/grz-tools/commit/bf3e6bf4f2ed21cd1c7bdf4d6aa8710ece4f60d3))
* **grz-db,grzctl:** add case tracking for submissions ([#633](https://github.com/BfArM-MVH/grz-tools/issues/633)) ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35))
* **grz-db,grzctl:** add db case list-unlinked and list-ambiguous-keys ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35))
* **grz-db,grzctl:** add processing states and make populate and backfill overwrite only declared fields ([#681](https://github.com/BfArM-MVH/grz-tools/issues/681)) ([4c012dc](https://github.com/BfArM-MVH/grz-tools/commit/4c012dc2dd89f01a94f32264bfd23374e98e7979))
* **grz-db,grzctl:** track which inbox a submission came from and use it for decryption ([#696](https://github.com/BfArM-MVH/grz-tools/issues/696)) ([ce95f8c](https://github.com/BfArM-MVH/grz-tools/commit/ce95f8c8d472f36ea62b47c7527e0d03a58647b0))
* **grz-db:** let a psn-keyed deployment resolve cases through diff and ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35))
* **grz-db:** withhold destructive changes from a whole change set ([bdd6321](https://github.com/BfArM-MVH/grz-tools/commit/bdd632165ac48466fa3fd9acd5703fe8d0ae4c5b))
* **grz-pydantic-models,grz-common:** keep a parsed submission lossless and redact it by one rule ([#654](https://github.com/BfArM-MVH/grz-tools/issues/654)) ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grz-pydantic-models:** add get_raw_dict for the document as ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grz-pydantic-models:** publish PCT_DEV_CUTOFF ([a0e1bfe](https://github.com/BfArM-MVH/grz-tools/commit/a0e1bfe743a235ab59d580ea83ea57e379f4710c))
* **grzctl,grz-common:** store sensitive config values as SecretStr and dump config without revealing them ([#680](https://github.com/BfArM-MVH/grz-tools/issues/680)) ([b383ac4](https://github.com/BfArM-MVH/grz-tools/commit/b383ac49a1f0dd5ec8d05aee7b645c2252ca40b3))
* **grzctl:** accept every crypt4gh key in the config inline ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grzctl:** add db case commands and link submissions to cases on ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35))
* **grzctl:** Centralized version.json and its distribution using grzctl ([#667](https://github.com/BfArM-MVH/grz-tools/issues/667)) ([6ed9cb0](https://github.com/BfArM-MVH/grz-tools/commit/6ed9cb04bede9fc9b34b7ce6d3aa9a0df9d42ae4))
* **grzctl:** configure each crypt4gh key where grzctl uses it ([#694](https://github.com/BfArM-MVH/grz-tools/issues/694)) ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grzctl:** explain why a case is listed in the Detailprüfung report ([a0e1bfe](https://github.com/BfArM-MVH/grz-tools/commit/a0e1bfe743a235ab59d580ea83ea57e379f4710c))
* **grzctl:** fail a rival initial submission's basic QC during validate ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35))
* **grzctl:** list the known public keys in the config ([#693](https://github.com/BfArM-MVH/grz-tools/issues/693)) ([d0d8a26](https://github.com/BfArM-MVH/grz-tools/commit/d0d8a26f468d3dbeae9b6a72e089d10e85088400))
* **grzctl:** report QC deviations without failing and add recompute-qc backfill ([#656](https://github.com/BfArM-MVH/grz-tools/issues/656)) ([a0e1bfe](https://github.com/BfArM-MVH/grz-tools/commit/a0e1bfe743a235ab59d580ea83ea57e379f4710c))
* **grzctl:** require the four pruefbericht config fields ([#697](https://github.com/BfArM-MVH/grz-tools/issues/697)) ([22cc669](https://github.com/BfArM-MVH/grz-tools/commit/22cc669f810791035eb4f8d0f81c5b7ae0535ca9))
* **grzctl:** sign archived files with the private key of the ([ce95f8c](https://github.com/BfArM-MVH/grz-tools/commit/ce95f8c8d472f36ea62b47c7527e0d03a58647b0))
* **grzctl:** unified config ([#635](https://github.com/BfArM-MVH/grz-tools/issues/635)) ([f993399](https://github.com/BfArM-MVH/grz-tools/commit/f993399d433c246f4cb4f162d5122397283f6bce))


### Bug Fixes

* **grz-cli,grz-common,grz-db,grzctl:** require grz-common 4, grz-db 4 and grz-pydantic-models 4 ([#688](https://github.com/BfArM-MVH/grz-tools/issues/688)) ([bf3e6bf](https://github.com/BfArM-MVH/grz-tools/commit/bf3e6bf4f2ed21cd1c7bdf4d6aa8710ece4f60d3))
* **grz-common:** keep crypt4gh private keys out of DEBUG logs ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-common:** KeyModel/KeyConfigModel use BaseModel not BaseSettings ([f993399](https://github.com/BfArM-MVH/grz-tools/commit/f993399d433c246f4cb4f162d5122397283f6bce))
* **grz-common:** leave the raw input out of config validation errors ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-common:** require grz-pydantic-models &gt;=3.1 for ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grz-db:** apply a change set as one transaction ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grz-db:** consult the resolver assert_no_duplicate_initial is ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35))
* **grz-db:** export db_backend from grz_db.testing ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grz-db:** leave a local case ID reused across patients unlinked ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35))
* **grz-db:** let SQLite connections wait 60 s for a lock ([#699](https://github.com/BfArM-MVH/grz-tools/issues/699)) ([700868f](https://github.com/BfArM-MVH/grz-tools/commit/700868fec8a5a0ab846b2db0f5d26806af4d5081))
* **grz-db:** pass the database password to the migrations ([700868f](https://github.com/BfArM-MVH/grz-tools/commit/700868fec8a5a0ab846b2db0f5d26806af4d5081))
* **grz-db:** raise the grz-pydantic-models floor to 3.1 ([a0e1bfe](https://github.com/BfArM-MVH/grz-tools/commit/a0e1bfe743a235ab59d580ea83ea57e379f4710c))
* **grz-db:** require grz-pydantic-models &gt;=3.1 for ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35)), closes [#632](https://github.com/BfArM-MVH/grz-tools/issues/632)
* **grzctl,grz-common,grz-cli:** drop grzctl submit and grzctl's grz-cli dependency ([#675](https://github.com/BfArM-MVH/grz-tools/issues/675)) ([e6f27c1](https://github.com/BfArM-MVH/grz-tools/commit/e6f27c1714fc73d5159b29356914bc345a797c0a))
* **grzctl:** abort cleanly on a duplicate case key and a malformed ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35))
* **grzctl:** during encrypt and archive, automatically derive consented ([7c81954](https://github.com/BfArM-MVH/grz-tools/commit/7c8195463866bb6d673c200fb92d2ee80802cd81))
* **grzctl:** expand ~ in db.author.private_key_path ([d0d8a26](https://github.com/BfArM-MVH/grz-tools/commit/d0d8a26f468d3dbeae9b6a72e089d10e85088400))
* **grzctl:** hold back donor overwrites in db backfill ([#677](https://github.com/BfArM-MVH/grz-tools/issues/677)) ([bdd6321](https://github.com/BfArM-MVH/grz-tools/commit/bdd632165ac48466fa3fd9acd5703fe8d0ae4c5b))
* **grzctl:** keep the stored upload date in db submission populate ([f1d3fc8](https://github.com/BfArM-MVH/grz-tools/commit/f1d3fc804387c4fb6de861cccb6a99b521ac0056))
* **grzctl:** mask db.author.private_key in dump-config ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grzctl:** name the submission fields the database actually has ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grzctl:** read both archives before db backfill writes ([#676](https://github.com/BfArM-MVH/grz-tools/issues/676)) ([20e13a9](https://github.com/BfArM-MVH/grz-tools/commit/20e13a9986d3906f8e94fd5ae1314c7ee8ee60ea))
* **grzctl:** skip blank and comment lines in known_public_keys ([20e13a9](https://github.com/BfArM-MVH/grz-tools/commit/20e13a9986d3906f8e94fd5ae1314c7ee8ee60ea))
* **grzctl:** stop backfill counting an updated submission as not updated ([68c75dc](https://github.com/BfArM-MVH/grz-tools/commit/68c75dcf6caa8c570833f28e48195d1061b94e35))
* **grzctl:** stop the state history warning on every upload ([20e13a9](https://github.com/BfArM-MVH/grz-tools/commit/20e13a9986d3906f8e94fd5ae1314c7ee8ee60ea))
* **grzctl:** use grz private key during grzctl encrypt if available and ([7c81954](https://github.com/BfArM-MVH/grz-tools/commit/7c8195463866bb6d673c200fb92d2ee80802cd81))
* **grzctl:** use standalone subcommands, not grz-cli wrappers ([#659](https://github.com/BfArM-MVH/grz-tools/issues/659)) ([7c81954](https://github.com/BfArM-MVH/grz-tools/commit/7c8195463866bb6d673c200fb92d2ee80802cd81))

## [4.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v3.0.0...grzctl-v4.0.0) (2026-08-13)


### ⚠ BREAKING CHANGES

* **grzctl:** grzctl requires grz-db 3 and grz-cli 2, and so applies the same consent rules when it reads or backfills submission metadata.
* **grz-cli:** grz-cli requires grz-common 3. Metadata naming a consent dateTime outside the FHIR grammar, or leaving a 2025 researchConsent provision period open-ended, is now rejected rather than accepted.

### Bug Fixes

* **grz-cli:** require grz-common 3 ([#649](https://github.com/BfArM-MVH/grz-tools/issues/649)) ([69b9c17](https://github.com/BfArM-MVH/grz-tools/commit/69b9c171dd1e248bb38bbc6822dc4e7f3857accc))
* **grzctl:** require grz-db 3 and grz-cli 2 ([69b9c17](https://github.com/BfArM-MVH/grz-tools/commit/69b9c171dd1e248bb38bbc6822dc4e7f3857accc))

## [3.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v2.1.4...grzctl-v3.0.0) (2026-08-13)


### ⚠ BREAKING CHANGES

* **grz-pydantic-models:** a consent dateTime stating a time must spell out seconds and separate date from time by T, and a date must be a dashed calendar date, as the FHIR dateTime regex requires. Metadata stating a bound in any other form is now rejected rather than parsed. The four fields hold a FhirDateTime rather than a datetime, keeping the value as submitted and resolving to a moment through .first_moment or .last_moment. A naive datetime handed to one of them in code is refused rather than read as UTC.
* **grz-db:** track requester name, email, request date in change requests ([#540](https://github.com/BfArM-MVH/grz-tools/issues/540)) (#566)

### Features

* **grz-common:** report a consent dateTime without a timezone when ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f))
* **grz-db:** let a submission diff withhold overwrites outside an ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f))
* **grz-db:** ship reusable database fixtures for downstream tests ([#647](https://github.com/BfArM-MVH/grz-tools/issues/647)) ([a72caba](https://github.com/BfArM-MVH/grz-tools/commit/a72caba963512876be92ac4a8469b931fd1c3767))
* **grz-db:** track requester name, email, request date in change requests ([#540](https://github.com/BfArM-MVH/grz-tools/issues/540)) ([#566](https://github.com/BfArM-MVH/grz-tools/issues/566)) ([ffbea72](https://github.com/BfArM-MVH/grz-tools/commit/ffbea72ca7121a7d72727601dec658965f105ed5))
* **grzctl, grz-db, grz-common:** Metadata schema version check via version.json ([#624](https://github.com/BfArM-MVH/grz-tools/issues/624)) ([c6f1e7c](https://github.com/BfArM-MVH/grz-tools/commit/c6f1e7ce07cd5772beee5551e0b95b02a9f83914))
* **grzctl:** overwrite selected fields during db backfill ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f))


### Bug Fixes

* **grz-pydantic-models:** read consent dateTimes as FHIR defines them ([#646](https://github.com/BfArM-MVH/grz-tools/issues/646)) ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f)), closes [#645](https://github.com/BfArM-MVH/grz-tools/issues/645)
* **grzctl:** require grz-db 2.2 ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f))

## [2.1.4](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v2.1.3...grzctl-v2.1.4) (2026-06-16)


### Bug Fixes

* **grzctl:** take QC workflow version from the report in populate-qc ([#607](https://github.com/BfArM-MVH/grz-tools/issues/607)) ([f1d60f8](https://github.com/BfArM-MVH/grz-tools/commit/f1d60f846895abf7c7c511f565ef7c6e3e4e2e7e))

## [2.1.3](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v2.1.2...grzctl-v2.1.3) (2026-06-08)


### Bug Fixes

* **grzctl:** bump minimum grz-db version to 2.1.2 ([#596](https://github.com/BfArM-MVH/grz-tools/issues/596)) ([9740878](https://github.com/BfArM-MVH/grz-tools/commit/97408785db8a28dcb779653f1a2d97ded488f894))

## [2.1.2](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v2.1.1...grzctl-v2.1.2) (2026-06-02)


### Bug Fixes

* **grzctl,grz-cli:** use correct argument name "mmap" in validate callback function ([#590](https://github.com/BfArM-MVH/grz-tools/issues/590)) ([9f5cc42](https://github.com/BfArM-MVH/grz-tools/commit/9f5cc425bd1626f65dfb197d21c27eccb02f16b1))

## [2.1.1](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v2.1.0...grzctl-v2.1.1) (2026-05-26)


### Bug Fixes

* **grz-pydantic-models:** force timezone during consent_by_code ([98571dd](https://github.com/BfArM-MVH/grz-tools/commit/98571dd409e98dedb29d74360d21ee726f3f5617))
* **grzctl:** fix backfill datetime vs date issues ([98571dd](https://github.com/BfArM-MVH/grz-tools/commit/98571dd409e98dedb29d74360d21ee726f3f5617))
* **grzctl:** fix backfill datetime vs date issues ([#583](https://github.com/BfArM-MVH/grz-tools/issues/583)) ([98571dd](https://github.com/BfArM-MVH/grz-tools/commit/98571dd409e98dedb29d74360d21ee726f3f5617))

## [2.1.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v2.0.1...grzctl-v2.1.0) (2026-05-19)


### Features

* **grz-db,grz-common:** clean up SubmissionDb.populate API surface ([a0fc796](https://github.com/BfArM-MVH/grz-tools/commit/a0fc7961e30c7689d469ecf4fcb3eec65f4a8398))


### Bug Fixes

* **grz-common,grz-db,grzctl:** move populate logic into SubmissionDb ([a0fc796](https://github.com/BfArM-MVH/grz-tools/commit/a0fc7961e30c7689d469ecf4fcb3eec65f4a8398))
* **grz-pydantic-models,grz-db:** align inconsistent version pins ([a0fc796](https://github.com/BfArM-MVH/grz-tools/commit/a0fc7961e30c7689d469ecf4fcb3eec65f4a8398))
* **grzctl:** correct stale grz-cli hint in submission-not-found errors ([a0fc796](https://github.com/BfArM-MVH/grz-tools/commit/a0fc7961e30c7689d469ecf4fcb3eec65f4a8398))

## [2.0.1](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v2.0.0...grzctl-v2.0.1) (2026-05-15)


### Bug Fixes

* **grz-cli,grzctl:** Fix version requirements ([#577](https://github.com/BfArM-MVH/grz-tools/issues/577)) ([5a50867](https://github.com/BfArM-MVH/grz-tools/commit/5a50867bebc7d4f9e5d1745f0800533e3f1926ae))

## [2.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v1.4.0...grzctl-v2.0.0) (2026-05-11)


### ⚠ BREAKING CHANGES

* **grzctl:** Automatically update submission state upon subcommand invocation ([#501](https://github.com/BfArM-MVH/grz-tools/issues/501))

### Features

* **grz-cli, grz-db:** require & record QC workflow version; log grzctl runtime version (closes [#532](https://github.com/BfArM-MVH/grz-tools/issues/532)) ([#561](https://github.com/BfArM-MVH/grz-tools/issues/561)) ([b0929cf](https://github.com/BfArM-MVH/grz-tools/commit/b0929cfd8b77fbc8d6f9e940ff8d2834b1c3271e))
* **grz-cli,grzctl,grz-common,grz-check:** use grz check python bindings ([#554](https://github.com/BfArM-MVH/grz-tools/issues/554)) ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-cli,grzctl,grz-common:** use grz-check python bindings instead ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-db,grzctl:** add selected_for_qc submission column to submission database ([#531](https://github.com/BfArM-MVH/grz-tools/issues/531)) ([a753bd2](https://github.com/BfArM-MVH/grz-tools/commit/a753bd2f44a73fc113e10a736dd8c09f7c035b07))
* **grz-pydantic-models:** Enforce differring checksums for sequencing data ([#496](https://github.com/BfArM-MVH/grz-tools/issues/496)) ([2fc80db](https://github.com/BfArM-MVH/grz-tools/commit/2fc80db0dea956d8f820ce8f8212b6b402fd53ca)), closes [#430](https://github.com/BfArM-MVH/grz-tools/issues/430)
* **grz-tools:** add structured failure reason tracking for submissions ([#544](https://github.com/BfArM-MVH/grz-tools/issues/544)) ([65a2143](https://github.com/BfArM-MVH/grz-tools/commit/65a214389e91be00e99fb812293bfe40cca45cf0))
* **grzctl, grz-db, grz-pydantic-models:** Improved populate ([#547](https://github.com/BfArM-MVH/grz-tools/issues/547)) ([8cbf232](https://github.com/BfArM-MVH/grz-tools/commit/8cbf2323747a3a2c35623b80f7ad1ef420217f07))
* **grzctl,grz-cli,grz-common:** Merge multiple configuration files ([#490](https://github.com/BfArM-MVH/grz-tools/issues/490)) ([8ae881d](https://github.com/BfArM-MVH/grz-tools/commit/8ae881d4f65882ae5d8823bdb00971eec246a395))
* **grzctl:** add --json output to db submission show ([69c398d](https://github.com/BfArM-MVH/grz-tools/commit/69c398db8591e6cf48fd0d3f2c2f288a03c6203a)), closes [#503](https://github.com/BfArM-MVH/grz-tools/issues/503)
* **grzctl:** Add --json output to grzctl db submission show ([#510](https://github.com/BfArM-MVH/grz-tools/issues/510)) ([69c398d](https://github.com/BfArM-MVH/grz-tools/commit/69c398db8591e6cf48fd0d3f2c2f288a03c6203a))
* **grzctl:** add state-based filtering to grzctl db list (latest by default) ([#523](https://github.com/BfArM-MVH/grz-tools/issues/523)) ([9a715f4](https://github.com/BfArM-MVH/grz-tools/commit/9a715f40ec80d149fe5ab2fbda383da9671ff332)), closes [#504](https://github.com/BfArM-MVH/grz-tools/issues/504)
* **grzctl:** Automatically update submission state upon subcommand invocation ([#501](https://github.com/BfArM-MVH/grz-tools/issues/501)) ([8953102](https://github.com/BfArM-MVH/grz-tools/commit/895310211d36796d995c37f1929a12458195d4c7))
* **grzctl:** implement Prüfbericht generation using submission ID from database ([#525](https://github.com/BfArM-MVH/grz-tools/issues/525)) ([fa09ffd](https://github.com/BfArM-MVH/grz-tools/commit/fa09ffda89a014614bbef51365ea0ac8d4af250f))
* **grzctl:** Introduce "backfill" command to re-read metadata from the archive ([#559](https://github.com/BfArM-MVH/grz-tools/issues/559)) ([9e83ad3](https://github.com/BfArM-MVH/grz-tools/commit/9e83ad31dbb9dd44f18d1f0ed1dbef82f4f1f63e))
* **grzctl:** Make 'identifiers.le' config optional for 'grzctl report' command ([#488](https://github.com/BfArM-MVH/grz-tools/issues/488)) ([f065e5a](https://github.com/BfArM-MVH/grz-tools/commit/f065e5a8115bd3ff791b0657ff2513c9e4c2f076))
* **grzctl:** submission-id for grzctl report with option --with-submission-ids ([#539](https://github.com/BfArM-MVH/grz-tools/issues/539)) ([8765e88](https://github.com/BfArM-MVH/grz-tools/commit/8765e88627b0a3a7665e2711310cabd5b54d8972))
* **grzctl:** Update DbContext for more stringent exception handling ([#546](https://github.com/BfArM-MVH/grz-tools/issues/546)) ([f5a5d69](https://github.com/BfArM-MVH/grz-tools/commit/f5a5d6901d058f4ec7bd0bc0371d5c617971d3ba))


### Bug Fixes

* **grz-check:** actually calculate checksums in python exposed API ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** add return types to public python functions ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** do not silently ignore pair errors ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** expose validate_raw* functions that also return a ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** set source.name as path in report as a fallback ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** use 8MB as buffer size to match python codebase defaults ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-common,grzctl,grz-cli:** add pynacl to dependencies, update crypt4gh ([#560](https://github.com/BfArM-MVH/grz-tools/issues/560)) ([9060876](https://github.com/BfArM-MVH/grz-tools/commit/9060876094d9f2a97ea7d351e0adcfc34a6bbd39))
* **grz-common,grzctl,grz-cli:** update crypt4gh dependency version ([9060876](https://github.com/BfArM-MVH/grz-tools/commit/9060876094d9f2a97ea7d351e0adcfc34a6bbd39))
* **grz-common:** add pynacl to dependencies ([9060876](https://github.com/BfArM-MVH/grz-tools/commit/9060876094d9f2a97ea7d351e0adcfc34a6bbd39))
* **grz-pydantic-models,grz-cli,grzctl:** Fix MII Consent Period to use datetime instead of date ([#491](https://github.com/BfArM-MVH/grz-tools/issues/491)) ([0eb69fd](https://github.com/BfArM-MVH/grz-tools/commit/0eb69fd9f0c63360ed19f20b1468ab0700270c81))
* **grzctl:** accept `THRESHOLD NOT MET` as valid QC status in populate-qc ([#529](https://github.com/BfArM-MVH/grz-tools/issues/529)) ([6dac1d4](https://github.com/BfArM-MVH/grz-tools/commit/6dac1d499947bd1f7e28adf7361dda40c6f45345))
* **grzctl:** fix displayed QC stats ([#508](https://github.com/BfArM-MVH/grz-tools/issues/508)) ([4a175e7](https://github.com/BfArM-MVH/grz-tools/commit/4a175e7f8091fb3ded8e8354b89b6d2a243993cf)), closes [#451](https://github.com/BfArM-MVH/grz-tools/issues/451)
* handle `THRESHOLD NOT MET` QCStatus in `populate-qc` command ([6dac1d4](https://github.com/BfArM-MVH/grz-tools/commit/6dac1d499947bd1f7e28adf7361dda40c6f45345))
* **repo:** Update dependencies ([#498](https://github.com/BfArM-MVH/grz-tools/issues/498)) ([368dfdb](https://github.com/BfArM-MVH/grz-tools/commit/368dfdbaa703f17f0c290ea051be30f9be4bebf3))

## [1.4.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v1.3.0...grzctl-v1.4.0) (2025-12-04)


### Features

* **grz-db,grzctl:** add PostgreSQL support ([#459](https://github.com/BfArM-MVH/grz-tools/issues/459)) ([9c0f941](https://github.com/BfArM-MVH/grz-tools/commit/9c0f941d156d19305d1603d65793f1a7dfda4756))
* **grz-pydantic-models:** add quarter date calculation functions ([d6a9618](https://github.com/BfArM-MVH/grz-tools/commit/d6a96182ecf7d827fe6d7dc12dd1efe3cf94c47a))
* **grzctl,grz-db:** add should-qc as db subcommand ([#473](https://github.com/BfArM-MVH/grz-tools/issues/473)) ([d6a9618](https://github.com/BfArM-MVH/grz-tools/commit/d6a96182ecf7d827fe6d7dc12dd1efe3cf94c47a))
* **grzctl:** add grzctl db sync-from-inbox subcommand ([#472](https://github.com/BfArM-MVH/grz-tools/issues/472)) ([57c49e1](https://github.com/BfArM-MVH/grz-tools/commit/57c49e1148582a5f0e8c704561c9eea27c5fd43f)), closes [#409](https://github.com/BfArM-MVH/grz-tools/issues/409)


### Bug Fixes

* **grzctl:** ignore submissions with null IDs in quarterly reports ([#466](https://github.com/BfArM-MVH/grz-tools/issues/466)) ([0bd31aa](https://github.com/BfArM-MVH/grz-tools/commit/0bd31aa6250f043428be1cca587ff5cdde1ed5a2))

## [1.3.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v1.2.0...grzctl-v1.3.0) (2025-10-29)


### Features

* **grzctl,grz-common:** show size in inbox listing ([#446](https://github.com/BfArM-MVH/grz-tools/issues/446)) ([3bee924](https://github.com/BfArM-MVH/grz-tools/commit/3bee92413f537fc4c087b0aca472548c557e3f78))


### Bug Fixes

* **grzctl:** bump grz-common dependency for new functionality ([#449](https://github.com/BfArM-MVH/grz-tools/issues/449)) ([27415bd](https://github.com/BfArM-MVH/grz-tools/commit/27415bddd9f6647f57f16d2029621030853da35f))
* **grzctl:** restrict detailed QC table to basic QC passed submissions ([#444](https://github.com/BfArM-MVH/grz-tools/issues/444)) ([217cf74](https://github.com/BfArM-MVH/grz-tools/commit/217cf74aafa3ebbbeadbcb36efbbe6b08ca9b423))

## [1.2.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v1.1.0...grzctl-v1.2.0) (2025-10-23)


### Features

* **grzctl,grz-cli:** support meanReadLength ([#437](https://github.com/BfArM-MVH/grz-tools/issues/437)) ([b86b843](https://github.com/BfArM-MVH/grz-tools/commit/b86b84313758d6fa16b1ee74af4834ba3e2ec914))


### Bug Fixes

* **grz-db:** bump grz-pydantic-models version ([b86b843](https://github.com/BfArM-MVH/grz-tools/commit/b86b84313758d6fa16b1ee74af4834ba3e2ec914))

## [1.1.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v1.0.1...grzctl-v1.1.0) (2025-10-23)


### Features

* **grzctl:** Adapt report paths to BfArM specs ([#424](https://github.com/BfArM-MVH/grz-tools/issues/424)) ([a7788e8](https://github.com/BfArM-MVH/grz-tools/commit/a7788e8804e557c0556b3afaf909468ea0ba6c21)), closes [#422](https://github.com/BfArM-MVH/grz-tools/issues/422)


### Bug Fixes

* **grzctl:** automatic quarter determination ([#426](https://github.com/BfArM-MVH/grz-tools/issues/426)) ([f7a9108](https://github.com/BfArM-MVH/grz-tools/commit/f7a9108ad8352936c890b10af89c362f22cb6fe6))

## [1.0.1](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v1.0.0...grzctl-v1.0.1) (2025-10-13)


### Bug Fixes

* **grz-db,grzctl:** properly repopulate donors ([#413](https://github.com/BfArM-MVH/grz-tools/issues/413)) ([cb7b1bd](https://github.com/BfArM-MVH/grz-tools/commit/cb7b1bdebcfaec2e5581eb8a2e93ab57397b242e))
* **grz-pydantic-models:** don't generate submission ID from redacted TAN ([#412](https://github.com/BfArM-MVH/grz-tools/issues/412)) ([c925e53](https://github.com/BfArM-MVH/grz-tools/commit/c925e53d4c36e003bca62343913233c52af73b14))

## [1.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.6.0...grzctl-v1.0.0) (2025-10-07)


### ⚠ BREAKING CHANGES

* **grzctl:** make pruefbericht submission a two step process ([#399](https://github.com/BfArM-MVH/grz-tools/issues/399))

### Features

* **grz-pydantic-models:** allow MV consent revocation on non-initial ([1179499](https://github.com/BfArM-MVH/grz-tools/commit/117949907151b612251ce5680d709d335f0e9427))
* **grzctl,grz-cli:** bump required dependencies ([#402](https://github.com/BfArM-MVH/grz-tools/issues/402)) ([9b7e6f6](https://github.com/BfArM-MVH/grz-tools/commit/9b7e6f6e97c603efb335c0e339a3bc08ea2b2da8))
* **grzctl:** add quarterly report export ([#376](https://github.com/BfArM-MVH/grz-tools/issues/376)) ([1179499](https://github.com/BfArM-MVH/grz-tools/commit/117949907151b612251ce5680d709d335f0e9427))
* **grzctl:** add TUI for browsing submission database ([#371](https://github.com/BfArM-MVH/grz-tools/issues/371)) ([c296a30](https://github.com/BfArM-MVH/grz-tools/commit/c296a30676adcc01281affb024da26d260476442))
* **grzctl:** make pruefbericht submission a two step process ([#399](https://github.com/BfArM-MVH/grz-tools/issues/399)) ([10cdc13](https://github.com/BfArM-MVH/grz-tools/commit/10cdc13bac9b6c07616dbeffcc70537ae3dad691))


### Bug Fixes

* **grzctl:** correctly calculate default reporting quarter ([#398](https://github.com/BfArM-MVH/grz-tools/issues/398)) ([e502bff](https://github.com/BfArM-MVH/grz-tools/commit/e502bff2ee863e2cf8a0e9071e3ad8b8d836c9ef))
* **grzctl:** fix TUI crash on first date of new quarter ([#393](https://github.com/BfArM-MVH/grz-tools/issues/393)) ([ca333ae](https://github.com/BfArM-MVH/grz-tools/commit/ca333aea40766f2c334154a6e0c6bc27f9af5d4a))
* **grzctl:** refuse submission of pruefbericht with redacted tanG ([#380](https://github.com/BfArM-MVH/grz-tools/issues/380)) ([6b6272e](https://github.com/BfArM-MVH/grz-tools/commit/6b6272e18a51d8aaf3559a3f22173852b4ce06d6))

## [0.6.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.5.0...grzctl-v0.6.0) (2025-08-27)


### Features

* **grz-db,grzctl:** sort submission db list by latest state with fallbacks ([#370](https://github.com/BfArM-MVH/grz-tools/issues/370)) ([fdc521b](https://github.com/BfArM-MVH/grz-tools/commit/fdc521bcc28af3c036aea7fa89837fa078eec25f))


### Bug Fixes

* **grzctl:** fix list crash with partial db config ([#362](https://github.com/BfArM-MVH/grz-tools/issues/362)) ([0d89514](https://github.com/BfArM-MVH/grz-tools/commit/0d895149603c9690d4312891aadefd1e2fc0a317))

## [0.5.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.4.0...grzctl-v0.5.0) (2025-08-19)


### Features

* **grz-cli,grzctl:** bump grz dependencies to latest ([#359](https://github.com/BfArM-MVH/grz-tools/issues/359)) ([b31c88b](https://github.com/BfArM-MVH/grz-tools/commit/b31c88bfa32cf257e6db9b2bb80d302493dbd469))
* **grz-cli:** also report grz library versions ([#355](https://github.com/BfArM-MVH/grz-tools/issues/355)) ([58d047e](https://github.com/BfArM-MVH/grz-tools/commit/58d047ec3492df172067312203da49c8af83a1a8))
* **grz-db:** add limit parameter to database list_submissions ([e2eebda](https://github.com/BfArM-MVH/grz-tools/commit/e2eebdaaaa524cfeacb97f9717ba85bd74b2c8a6))
* **grzctl:** add configurable display limit for db list command ([#344](https://github.com/BfArM-MVH/grz-tools/issues/344)) ([e2eebda](https://github.com/BfArM-MVH/grz-tools/commit/e2eebdaaaa524cfeacb97f9717ba85bd74b2c8a6))
* **grzctl:** add configurable display limit to list command ([9279364](https://github.com/BfArM-MVH/grz-tools/commit/927936449f3d9e1707e631f343222b53b33b9862))
* **grzctl:** also report grz library versions ([58d047e](https://github.com/BfArM-MVH/grz-tools/commit/58d047ec3492df172067312203da49c8af83a1a8))
* **grzctl:** confirm before updating submission from error state ([#357](https://github.com/BfArM-MVH/grz-tools/issues/357)) ([25e6cb6](https://github.com/BfArM-MVH/grz-tools/commit/25e6cb62130cf926a9c77d5232bc39d3ecb91c66))
* **grzctl:** optionally add database state to list output ([#341](https://github.com/BfArM-MVH/grz-tools/issues/341)) ([9279364](https://github.com/BfArM-MVH/grz-tools/commit/927936449f3d9e1707e631f343222b53b33b9862))
* **grzctl:** replace oldest upload with duration in inbox list ([#345](https://github.com/BfArM-MVH/grz-tools/issues/345)) ([e16f796](https://github.com/BfArM-MVH/grz-tools/commit/e16f796251db490a9e08b79ac01b1e110e3a318b))


### Bug Fixes

* **grz-db:** allow empty author private key passphrases ([25e6cb6](https://github.com/BfArM-MVH/grz-tools/commit/25e6cb62130cf926a9c77d5232bc39d3ecb91c66))
* **grzctl:** `pruefbericht --dry-run` does not require ([4183595](https://github.com/BfArM-MVH/grz-tools/commit/4183595dabf9324fe81a2767b93c5be03b674d60))
* **grzctl:** `pruefbericht --dry-run` does not require config/credentials ([#358](https://github.com/BfArM-MVH/grz-tools/issues/358)) ([4183595](https://github.com/BfArM-MVH/grz-tools/commit/4183595dabf9324fe81a2767b93c5be03b674d60)), closes [#176](https://github.com/BfArM-MVH/grz-tools/issues/176)
* **grzctl:** display database state column if table empty but config ([e16f796](https://github.com/BfArM-MVH/grz-tools/commit/e16f796251db490a9e08b79ac01b1e110e3a318b))

## [0.4.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.3.0...grzctl-v0.4.0) (2025-08-05)


### Features

* **grzctl:** add reporting for processed submissions ([#320](https://github.com/BfArM-MVH/grz-tools/issues/320)) ([d44aead](https://github.com/BfArM-MVH/grz-tools/commit/d44aeade809e39693360b577e5482873ae975709))


### Bug Fixes

* **grz-cli,grz-common,grzctl:** fix logging and migrate to grz-common ([#319](https://github.com/BfArM-MVH/grz-tools/issues/319)) ([51ada07](https://github.com/BfArM-MVH/grz-tools/commit/51ada073a2af93ba1a1c48f069b4546ce9bd2975))

## [0.3.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.2.6...grzctl-v0.3.0) (2025-07-31)


### Features

* **grzctl,grz-db,grz-common,grz-pydantic-models:** add columns, migration, and populate ([#306](https://github.com/BfArM-MVH/grz-tools/issues/306)) ([c158fa0](https://github.com/BfArM-MVH/grz-tools/commit/c158fa0cfe47ddacd66947dd57b814f43cfaefdc))


### Bug Fixes

* **grzctl:** bump dependencies for migrations ([#317](https://github.com/BfArM-MVH/grz-tools/issues/317)) ([3f2e529](https://github.com/BfArM-MVH/grz-tools/commit/3f2e52976bcedfb7e355b58972e7860b586243af))

## [0.2.6](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.2.5...grzctl-v0.2.6) (2025-07-23)


### Bug Fixes

* **grzctl,grz-cli:** bump dependencies ([#303](https://github.com/BfArM-MVH/grz-tools/issues/303)) ([cf12d35](https://github.com/BfArM-MVH/grz-tools/commit/cf12d35a7a20dcb5494a3576ccc06c393f763367))

## [0.2.5](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.2.4...grzctl-v0.2.5) (2025-07-21)


### Bug Fixes

* **grz-cli,grzctl:** bump deps to make VCFs optional ([#291](https://github.com/BfArM-MVH/grz-tools/issues/291)) ([fe4ac2f](https://github.com/BfArM-MVH/grz-tools/commit/fe4ac2f8230b804ad9ec2c6d2102207ab97b0365))

## [0.2.4](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.2.3...grzctl-v0.2.4) (2025-07-14)


### Bug Fixes

* **grzctl,grz-cli:** bump grz-pydantic-models for end-to-end tests ([#274](https://github.com/BfArM-MVH/grz-tools/issues/274)) ([a1ed791](https://github.com/BfArM-MVH/grz-tools/commit/a1ed791f1f9fce52d08f8e70fba12a674336d250))

## [0.2.3](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.2.2...grzctl-v0.2.3) (2025-07-04)


### Bug Fixes

* **grz-common,grzctl,grz-cli:** remove runtime dependency on type stubs ([#258](https://github.com/BfArM-MVH/grz-tools/issues/258)) ([a116499](https://github.com/BfArM-MVH/grz-tools/commit/a116499de19655ec9c4a43093c2c077dd10efbbc))
* **grzctl,grz-cli:** bump deps to enforce 1.1.9 metadata submission ([#264](https://github.com/BfArM-MVH/grz-tools/issues/264)) ([1255260](https://github.com/BfArM-MVH/grz-tools/commit/1255260e4af25d342e1c17e803aa6f6152de69c7))
* **grzctl,grz-cli:** fix type check dependency by bumping grz-common ([#260](https://github.com/BfArM-MVH/grz-tools/issues/260)) ([92dce72](https://github.com/BfArM-MVH/grz-tools/commit/92dce723d8d2fbc7c11d03e2ebea98f7a0f4da19))

## [0.2.2](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.2.1...grzctl-v0.2.2) (2025-07-02)


### Bug Fixes

* **grz-db,grzctl:** address previously unchecked mypy type checks ([#247](https://github.com/BfArM-MVH/grz-tools/issues/247)) ([e51a65b](https://github.com/BfArM-MVH/grz-tools/commit/e51a65b090c891f44c6c4cc7199138d4cb15c07a))
* **grz-db:** undefined verifying_key_comment if no latest_state_obj ([#246](https://github.com/BfArM-MVH/grz-tools/issues/246)) ([dc793aa](https://github.com/BfArM-MVH/grz-tools/commit/dc793aaa4be33ff2a55dd2017869dc3bfea9f22d))

## [0.2.1](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.2.0...grzctl-v0.2.1) (2025-06-30)


### Bug Fixes

* **grz-cli,grzctl:** add specific exemption to mvConsent ([#243](https://github.com/BfArM-MVH/grz-tools/issues/243)) ([3ae4e55](https://github.com/BfArM-MVH/grz-tools/commit/3ae4e5513259933671146c40458e2c485a8fa612))

## [0.2.0](https://github.com/BfArM-MVH/grz-tools/compare/grzctl-v0.1.0...grzctl-v0.2.0) (2025-06-30)


### Features

* **grz-pydantic-models,grzctl:** add optional research consent profile validation ([#165](https://github.com/BfArM-MVH/grz-tools/issues/165)) ([4a04dae](https://github.com/BfArM-MVH/grz-tools/commit/4a04daebf5936f0b398b2d7db03cf0f0f372970b))
* **grzctl,grz-common:** use marker files while cleaning ([#228](https://github.com/BfArM-MVH/grz-tools/issues/228)) ([aacfaf9](https://github.com/BfArM-MVH/grz-tools/commit/aacfaf9a5da1c9d36835f679e522ef0376dde1d4))
* **grzctl,grz-db:** Add support for change requests ([#151](https://github.com/BfArM-MVH/grz-tools/issues/151)) ([2f28d69](https://github.com/BfArM-MVH/grz-tools/commit/2f28d691b72da2d904391680ff72b1f9a3a22254))
* **grzctl:** Add --dry-run option to print pruefbericht, then exit ([#169](https://github.com/BfArM-MVH/grz-tools/issues/169)) ([1cea450](https://github.com/BfArM-MVH/grz-tools/commit/1cea4500dd563fe46531e535471afcb8b3b1bb8e))


### Bug Fixes

* **grz-cli,grz-common:** Require click &gt;=8.2 ([#214](https://github.com/BfArM-MVH/grz-tools/issues/214)) ([bc6f839](https://github.com/BfArM-MVH/grz-tools/commit/bc6f839efa3a7b88025af66199b7eea06ac688ef))
* **grz-db,grzctl:** constrain author names slightly ([#205](https://github.com/BfArM-MVH/grz-tools/issues/205)) ([2d46420](https://github.com/BfArM-MVH/grz-tools/commit/2d464204fb8d07773d04d31b6fa93208e4181f22))
* **grzctl,grz-db:** Add `db submission modify` to allow setting tanG/pseudonym ([#198](https://github.com/BfArM-MVH/grz-tools/issues/198)) ([b6275c3](https://github.com/BfArM-MVH/grz-tools/commit/b6275c38b134e6d334dc158c9c98631e62750b68))
* **grzctl:** add missing grz-cli dependency ([#154](https://github.com/BfArM-MVH/grz-tools/issues/154)) ([57b77ad](https://github.com/BfArM-MVH/grz-tools/commit/57b77adb358ac1c5befba6df3dbc4297908fb953))
* **grzctl:** disallow empty submission id for `clean` ([#186](https://github.com/BfArM-MVH/grz-tools/issues/186)) ([c9556a4](https://github.com/BfArM-MVH/grz-tools/commit/c9556a4d3d80dbf36d2e5d7feed573df248711b4))
* **grzctl:** submit proper library type in Prüfbericht ([#219](https://github.com/BfArM-MVH/grz-tools/issues/219)) ([45ebc14](https://github.com/BfArM-MVH/grz-tools/commit/45ebc14e408558f06fd92055f74efc092002174a))


### Documentation

* **grzctl:** add instructions for running dev version ([#213](https://github.com/BfArM-MVH/grz-tools/issues/213)) ([2557b24](https://github.com/BfArM-MVH/grz-tools/commit/2557b24885a04c85ef1156b56471d98c933ff81d))

## 0.1.0 (2025-06-11)


### Features

* migrate to monorepo configuration ([36c7360](https://github.com/BfArM-MVH/grz-tools/commit/36c736044ce09473cc664b4471117465c5cab9a3))

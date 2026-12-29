# Changelog

## [4.2.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v4.1.0...grz-common-v4.2.0) (2026-12-09)


### Features

* **grz-common,grz-check:** add streaming FASTQ, BAM and checksum validators that run grz-check ([#683](https://github.com/BfArM-MVH/grz-tools/issues/683)) ([d802eae](https://github.com/BfArM-MVH/grz-tools/commit/d802eae9f758271bb64f166a1cc6bc1165510c3a))
* **grz-common,grz-db,grzctl:** Record the version of grz-cli used by the LE into the database ([#738](https://github.com/BfArM-MVH/grz-tools/issues/738)) ([bc0ca37](https://github.com/BfArM-MVH/grz-tools/commit/bc0ca3749e1691bd677a972b5520174aba37bf79))
* **grz-common,grzctl:** download the files of a submission in parallel ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))
* **grz-common,grzctl:** record every failed file of a streamed submission ([#685](https://github.com/BfArM-MVH/grz-tools/issues/685)) ([94072da](https://github.com/BfArM-MVH/grz-tools/commit/94072dac777ae0f8d81932b505c24b457f627ff4))
* **grz-common,grzctl:** stop parallel downloads one level further on ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))
* **grz-common,grzctl:** verify S3 uploads with Content-MD5 and ETags, and move S3 transfers to pipeline stages ([#684](https://github.com/BfArM-MVH/grz-tools/issues/684)) ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))
* **grz-common:** add a streaming pipeline with crypt4gh transforms and progress tracking ([#700](https://github.com/BfArM-MVH/grz-tools/issues/700)) ([db49151](https://github.com/BfArM-MVH/grz-tools/commit/db491517436a552be83b812e2b0cdf3287052303))
* **grz-common:** draw progress bars with ░▒█ ([db49151](https://github.com/BfArM-MVH/grz-tools/commit/db491517436a552be83b812e2b0cdf3287052303))
* **grzctl:** decrypt only files that the download log records as ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))


### Bug Fixes

* **grz-common:** let Worker.validate pass an error that the files did ([94072da](https://github.com/BfArM-MVH/grz-tools/commit/94072dac777ae0f8d81932b505c24b457f627ff4))
* **grz-common:** record only faults of the data as failed validations ([d802eae](https://github.com/BfArM-MVH/grz-tools/commit/d802eae9f758271bb64f166a1cc6bc1165510c3a))
* **grz-common:** retry S3 requests in botocore's standard mode ([de7c9dc](https://github.com/BfArM-MVH/grz-tools/commit/de7c9dcf61ff8004a318292d6a19eb33e35bc851))


### Performance Improvements

* **grz-check:** read a file-like input through a buffer of 8 MiB ([d802eae](https://github.com/BfArM-MVH/grz-tools/commit/d802eae9f758271bb64f166a1cc6bc1165510c3a))

## [4.1.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v4.0.3...grz-common-v4.1.0) (2026-11-10)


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

## [4.0.3](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v4.0.2...grz-common-v4.0.3) (2026-10-29)


### Bug Fixes

* **grz-common:** remove range header ([#739](https://github.com/BfArM-MVH/grz-tools/issues/739)) ([e71ac19](https://github.com/BfArM-MVH/grz-tools/commit/e71ac198644b9a1e7d8778e03215deeeb9673c30))

## [4.0.2](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v4.0.1...grz-common-v4.0.2) (2026-10-22)


### Bug Fixes

* **grz-common:** require certifi &gt;=2026.10.19 and urllib3 &gt;=2.8.0 ([#734](https://github.com/BfArM-MVH/grz-tools/issues/734)) ([337183e](https://github.com/BfArM-MVH/grz-tools/commit/337183eb1337bfc5fe409210d3fcfde9ccdc46b2))

## [4.0.1](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v4.0.0...grz-common-v4.0.1) (2026-10-02)


### Bug Fixes

* **grz-common,grzctl:** write CLI log records apart from tqdm progress ([7436099](https://github.com/BfArM-MVH/grz-tools/commit/74360993747dbcbe010074da286328e2f6ae7bd8))
* **grzctl:** count inboxes and expired consents in db backfill dry runs ([7436099](https://github.com/BfArM-MVH/grz-tools/commit/74360993747dbcbe010074da286328e2f6ae7bd8))
* **grzctl:** print the db backfill report on stdout and logs on stderr ([#705](https://github.com/BfArM-MVH/grz-tools/issues/705)) ([7436099](https://github.com/BfArM-MVH/grz-tools/commit/74360993747dbcbe010074da286328e2f6ae7bd8))
* **grzctl:** show [dry-run] and full error text in db backfill ([7436099](https://github.com/BfArM-MVH/grz-tools/commit/74360993747dbcbe010074da286328e2f6ae7bd8))

## [4.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v3.0.0...grz-common-v4.0.0) (2026-09-26)


### ⚠ BREAKING CHANGES

* **grzctl:** the grzctl config has no `keys` section. Each inbox names its private key. An inbox's `private_key_passphrase` comes before `C4GH_PASSPHRASE`.
* **grz-cli:** `Crypt4GH.prepare_c4gh_keys`, `Crypt4GH.decrypt_file`, `Submission.encrypt`, `EncryptedSubmission.decrypt`, `Worker.encrypt` and `Worker.decrypt` take `X25519PrivateKey` and `X25519PublicKey` objects instead of paths. The `Crypt4GH` key loaders return these objects.
* **grzctl,grz-common:** `S3ConnectionBase.secret`, `S3ConnectionBase.session_token`, `Author.private_key_passphrase`, `InboxConfig.private_key_passphrase`, `InboxTarget.private_key_passphrase` and `PruefberichtModel.client_secret` are now `SecretStr | None`. Read them with `.get_secret_value()` or `grz_common.models.base.get_secret_value()`.
* **grzctl:** unified config ([#635](https://github.com/BfArM-MVH/grz-tools/issues/635))

### Features

* **grz-cli,grz-common,grz-db,grzctl:** record why a submission failed and classify S3 errors ([#690](https://github.com/BfArM-MVH/grz-tools/issues/690)) ([f1d3fc8](https://github.com/BfArM-MVH/grz-tools/commit/f1d3fc804387c4fb6de861cccb6a99b521ac0056))
* **grz-cli:** accept the submitter private key inline ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-cli:** add keys.submitter_private_key_passphrase ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-common:** load crypt4gh keys in memory ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-common:** recommend grz-cli 3.0.0 in the bundled version policy ([bf3e6bf](https://github.com/BfArM-MVH/grz-tools/commit/bf3e6bf4f2ed21cd1c7bdf4d6aa8710ece4f60d3))
* **grz-common:** sign encrypted files with the submitter's private key ([#691](https://github.com/BfArM-MVH/grz-tools/issues/691)) ([449258c](https://github.com/BfArM-MVH/grz-tools/commit/449258c4bac0d3e65587f5e6744c71f7f759b8fa))
* **grz-db,grzctl:** track which inbox a submission came from and use it for decryption ([#696](https://github.com/BfArM-MVH/grz-tools/issues/696)) ([ce95f8c](https://github.com/BfArM-MVH/grz-tools/commit/ce95f8c8d472f36ea62b47c7527e0d03a58647b0))
* **grz-pydantic-models,grz-common:** keep a parsed submission lossless and redact it by one rule ([#654](https://github.com/BfArM-MVH/grz-tools/issues/654)) ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grz-pydantic-models:** add get_raw_dict for the document as ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grzctl,grz-common:** store sensitive config values as SecretStr and dump config without revealing them ([#680](https://github.com/BfArM-MVH/grz-tools/issues/680)) ([b383ac4](https://github.com/BfArM-MVH/grz-tools/commit/b383ac49a1f0dd5ec8d05aee7b645c2252ca40b3))
* **grzctl:** accept every crypt4gh key in the config inline ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grzctl:** Centralized version.json and its distribution using grzctl ([#667](https://github.com/BfArM-MVH/grz-tools/issues/667)) ([6ed9cb0](https://github.com/BfArM-MVH/grz-tools/commit/6ed9cb04bede9fc9b34b7ce6d3aa9a0df9d42ae4))
* **grzctl:** configure each crypt4gh key where grzctl uses it ([#694](https://github.com/BfArM-MVH/grz-tools/issues/694)) ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grzctl:** sign archived files with the private key of the ([ce95f8c](https://github.com/BfArM-MVH/grz-tools/commit/ce95f8c8d472f36ea62b47c7527e0d03a58647b0))
* **grzctl:** unified config ([#635](https://github.com/BfArM-MVH/grz-tools/issues/635)) ([f993399](https://github.com/BfArM-MVH/grz-tools/commit/f993399d433c246f4cb4f162d5122397283f6bce))


### Bug Fixes

* **grz-cli,grz-common,grz-db,grzctl:** require grz-common 4, grz-db 4 and grz-pydantic-models 4 ([#688](https://github.com/BfArM-MVH/grz-tools/issues/688)) ([bf3e6bf](https://github.com/BfArM-MVH/grz-tools/commit/bf3e6bf4f2ed21cd1c7bdf4d6aa8710ece4f60d3))
* **grz-common:** keep crypt4gh private keys out of DEBUG logs ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-common:** KeyModel/KeyConfigModel use BaseModel not BaseSettings ([f993399](https://github.com/BfArM-MVH/grz-tools/commit/f993399d433c246f4cb4f162d5122397283f6bce))
* **grz-common:** leave the raw input out of config validation errors ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grz-common:** require grz-pydantic-models &gt;=3.1 for ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grz-db:** apply a change set as one transaction ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grz-db:** export db_backend from grz_db.testing ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))
* **grzctl,grz-common,grz-cli:** drop grzctl submit and grzctl's grz-cli dependency ([#675](https://github.com/BfArM-MVH/grz-tools/issues/675)) ([e6f27c1](https://github.com/BfArM-MVH/grz-tools/commit/e6f27c1714fc73d5159b29356914bc345a797c0a))
* **grzctl:** keep the stored upload date in db submission populate ([f1d3fc8](https://github.com/BfArM-MVH/grz-tools/commit/f1d3fc804387c4fb6de861cccb6a99b521ac0056))
* **grzctl:** mask db.author.private_key in dump-config ([06f12e6](https://github.com/BfArM-MVH/grz-tools/commit/06f12e625878c87413fbc1afa77ce8708c03a3df))
* **grzctl:** name the submission fields the database actually has ([ec46603](https://github.com/BfArM-MVH/grz-tools/commit/ec46603c8659d3e12759fa895e1593916822d36d))

## [3.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v2.1.0...grz-common-v3.0.0) (2026-08-13)


### ⚠ BREAKING CHANGES

* **grz-pydantic-models:** a consent dateTime stating a time must spell out seconds and separate date from time by T, and a date must be a dashed calendar date, as the FHIR dateTime regex requires. Metadata stating a bound in any other form is now rejected rather than parsed. The four fields hold a FhirDateTime rather than a datetime, keeping the value as submitted and resolving to a moment through .first_moment or .last_moment. A naive datetime handed to one of them in code is refused rather than read as UTC.
* **grz-pydantic-models:** ResearchConsent.consents_to_research, and with it the consented flag grz-db records for a submission, now returns False for every consent whose status is not active. Metadata that declares a 2025 researchConsent schemaVersion and leaves any provision period open-ended is now rejected rather than accepted.

### Features

* **grz-common:** Log hostname ([#599](https://github.com/BfArM-MVH/grz-tools/issues/599)) ([9e5b74e](https://github.com/BfArM-MVH/grz-tools/commit/9e5b74e9643f9f8f426bdcd2af2aee7fd81c4acc))
* **grz-common:** report a consent dateTime without a timezone when ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f))
* **grz-db:** let a submission diff withhold overwrites outside an ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f))
* **grzctl, grz-db, grz-common:** Metadata schema version check via version.json ([#624](https://github.com/BfArM-MVH/grz-tools/issues/624)) ([c6f1e7c](https://github.com/BfArM-MVH/grz-tools/commit/c6f1e7ce07cd5772beee5551e0b95b02a9f83914))
* **grzctl:** overwrite selected fields during db backfill ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f))


### Bug Fixes

* **grz-common,grz-db:** map duplicate tanG and upload errors correctly   ([#617](https://github.com/BfArM-MVH/grz-tools/issues/617)) ([7c6fe27](https://github.com/BfArM-MVH/grz-tools/commit/7c6fe271a15011a6925a2f2a8a1167f832d78f9c))
* **grz-common,grz-db:** require grz-pydantic-models 3 ([0d17b7e](https://github.com/BfArM-MVH/grz-tools/commit/0d17b7e81ded026ee41762d02b0f84c4a1b2f9b3))
* **grz-pydantic-models-testing:** require grz-pydantic-models 3 ([0d17b7e](https://github.com/BfArM-MVH/grz-tools/commit/0d17b7e81ded026ee41762d02b0f84c4a1b2f9b3))
* **grz-pydantic-models:** grant research consent only while in force ([#642](https://github.com/BfArM-MVH/grz-tools/issues/642)) ([0d17b7e](https://github.com/BfArM-MVH/grz-tools/commit/0d17b7e81ded026ee41762d02b0f84c4a1b2f9b3))
* **grz-pydantic-models:** read consent dateTimes as FHIR defines them ([#646](https://github.com/BfArM-MVH/grz-tools/issues/646)) ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f)), closes [#645](https://github.com/BfArM-MVH/grz-tools/issues/645)
* **grzctl:** require grz-db 2.2 ([c6c4f2f](https://github.com/BfArM-MVH/grz-tools/commit/c6c4f2ff051f581430653b2efcc4b156fe5ea33f))

## [2.1.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v2.0.1...grz-common-v2.1.0) (2026-05-19)


### Features

* **grz-db,grz-common:** clean up SubmissionDb.populate API surface ([a0fc796](https://github.com/BfArM-MVH/grz-tools/commit/a0fc7961e30c7689d469ecf4fcb3eec65f4a8398))


### Bug Fixes

* **grz-common,grz-db,grzctl:** move populate logic into SubmissionDb ([a0fc796](https://github.com/BfArM-MVH/grz-tools/commit/a0fc7961e30c7689d469ecf4fcb3eec65f4a8398))
* **grz-pydantic-models,grz-db:** align inconsistent version pins ([a0fc796](https://github.com/BfArM-MVH/grz-tools/commit/a0fc7961e30c7689d469ecf4fcb3eec65f4a8398))
* **grzctl:** correct stale grz-cli hint in submission-not-found errors ([a0fc796](https://github.com/BfArM-MVH/grz-tools/commit/a0fc7961e30c7689d469ecf4fcb3eec65f4a8398))

## [2.0.1](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v2.0.0...grz-common-v2.0.1) (2026-05-13)


### Bug Fixes

* **grz-common:** drop pynacl, use cryptography for X25519 keygen ([#572](https://github.com/BfArM-MVH/grz-tools/issues/572)) ([ea7b3f3](https://github.com/BfArM-MVH/grz-tools/commit/ea7b3f34446e855bcc7d1a551542ae5932577872))

## [2.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.6.1...grz-common-v2.0.0) (2026-05-11)


### ⚠ BREAKING CHANGES

* **grzctl:** Automatically update submission state upon subcommand invocation ([#501](https://github.com/BfArM-MVH/grz-tools/issues/501))

### Features

* **grz-cli,grz-common:** Add version checks to upload/submit ([#477](https://github.com/BfArM-MVH/grz-tools/issues/477)) ([289683d](https://github.com/BfArM-MVH/grz-tools/commit/289683d6154df7fb175ad4db9671f28e1cdd0eb3))
* **grz-cli,grzctl,grz-common,grz-check:** use grz check python bindings ([#554](https://github.com/BfArM-MVH/grz-tools/issues/554)) ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-cli,grzctl,grz-common:** use grz-check python bindings instead ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-tools:** add structured failure reason tracking for submissions ([#544](https://github.com/BfArM-MVH/grz-tools/issues/544)) ([65a2143](https://github.com/BfArM-MVH/grz-tools/commit/65a214389e91be00e99fb812293bfe40cca45cf0))
* **grzctl, grz-db, grz-pydantic-models:** Improved populate ([#547](https://github.com/BfArM-MVH/grz-tools/issues/547)) ([8cbf232](https://github.com/BfArM-MVH/grz-tools/commit/8cbf2323747a3a2c35623b80f7ad1ef420217f07))
* **grzctl,grz-cli,grz-common:** Merge multiple configuration files ([#490](https://github.com/BfArM-MVH/grz-tools/issues/490)) ([8ae881d](https://github.com/BfArM-MVH/grz-tools/commit/8ae881d4f65882ae5d8823bdb00971eec246a395))
* **grzctl:** Automatically update submission state upon subcommand invocation ([#501](https://github.com/BfArM-MVH/grz-tools/issues/501)) ([8953102](https://github.com/BfArM-MVH/grz-tools/commit/895310211d36796d995c37f1929a12458195d4c7))
* **grzctl:** Improved redaction during archival ([#517](https://github.com/BfArM-MVH/grz-tools/issues/517)) ([a10e63f](https://github.com/BfArM-MVH/grz-tools/commit/a10e63ff4eadfc09b060509f004518dba01154df))
* **grzctl:** Introduce "backfill" command to re-read metadata from the archive ([#559](https://github.com/BfArM-MVH/grz-tools/issues/559)) ([9e83ad3](https://github.com/BfArM-MVH/grz-tools/commit/9e83ad31dbb9dd44f18d1f0ed1dbef82f4f1f63e))


### Bug Fixes

* **grz-check:** actually calculate checksums in python exposed API ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** add return types to public python functions ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** do not silently ignore pair errors ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** expose validate_raw* functions that also return a ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** set source.name as path in report as a fallback ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-check:** use 8MB as buffer size to match python codebase defaults ([5dce167](https://github.com/BfArM-MVH/grz-tools/commit/5dce16733e549e92de546f298d821f6202bcee9f))
* **grz-cli:** Submission id upload tracking ([#556](https://github.com/BfArM-MVH/grz-tools/issues/556)) ([66d185a](https://github.com/BfArM-MVH/grz-tools/commit/66d185a73cae217d5ffb3995bbaff61502723858))
* **grz-common,grzctl,grz-cli:** add pynacl to dependencies, update crypt4gh ([#560](https://github.com/BfArM-MVH/grz-tools/issues/560)) ([9060876](https://github.com/BfArM-MVH/grz-tools/commit/9060876094d9f2a97ea7d351e0adcfc34a6bbd39))
* **grz-common,grzctl,grz-cli:** update crypt4gh dependency version ([9060876](https://github.com/BfArM-MVH/grz-tools/commit/9060876094d9f2a97ea7d351e0adcfc34a6bbd39))
* **grz-common:** add pynacl to dependencies ([9060876](https://github.com/BfArM-MVH/grz-tools/commit/9060876094d9f2a97ea7d351e0adcfc34a6bbd39))
* **repo:** Update dependencies ([#498](https://github.com/BfArM-MVH/grz-tools/issues/498)) ([368dfdb](https://github.com/BfArM-MVH/grz-tools/commit/368dfdbaa703f17f0c290ea051be30f9be4bebf3))

## [1.6.1](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.6.0...grz-common-v1.6.1) (2025-12-14)


### Bug Fixes

* **grz-common,grzctl:** Revert submission date should be date of finished upload ([#460](https://github.com/BfArM-MVH/grz-tools/issues/460)) ([#478](https://github.com/BfArM-MVH/grz-tools/issues/478)) ([405793e](https://github.com/BfArM-MVH/grz-tools/commit/405793e1b40e5578d0f90d5d4d2daeb261d3da1f))

## [1.6.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.5.0...grz-common-v1.6.0) (2025-12-04)


### Features

* **grz-pydantic-models:** Add a thresholds model and implement check for oncomine panel submissions ([#469](https://github.com/BfArM-MVH/grz-tools/issues/469)) ([165a37c](https://github.com/BfArM-MVH/grz-tools/commit/165a37c697e1191c6c32d4162a32e531a18e2369)), closes [#462](https://github.com/BfArM-MVH/grz-tools/issues/462)


### Bug Fixes

* **grz-common,grzctl:** submission date should be date of finished upload ([#460](https://github.com/BfArM-MVH/grz-tools/issues/460)) ([907f194](https://github.com/BfArM-MVH/grz-tools/commit/907f194dda3b14ea2b69189febf3e490430f2a5d))

## [1.5.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.4.0...grz-common-v1.5.0) (2025-10-29)


### Features

* **grz-common:** upload version marker first ([#447](https://github.com/BfArM-MVH/grz-tools/issues/447)) ([156807f](https://github.com/BfArM-MVH/grz-tools/commit/156807f6cf00ef16d8f3223e83c4135b0591cdc7))
* **grzctl,grz-common:** show size in inbox listing ([#446](https://github.com/BfArM-MVH/grz-tools/issues/446)) ([3bee924](https://github.com/BfArM-MVH/grz-tools/commit/3bee92413f537fc4c087b0aca472548c557e3f78))

## [1.4.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.3.1...grz-common-v1.4.0) (2025-10-23)


### Features

* **grz-common,grz-pydantic-models,grz-check:** use mean read length threshold ([#428](https://github.com/BfArM-MVH/grz-tools/issues/428)) ([18db996](https://github.com/BfArM-MVH/grz-tools/commit/18db99663f67b8883a038c61a765bcb1d2fb9edf))


### Bug Fixes

* **grz-common:** meanReadLength param None vs 0 ([#435](https://github.com/BfArM-MVH/grz-tools/issues/435)) ([90538aa](https://github.com/BfArM-MVH/grz-tools/commit/90538aa6879b5f4e7c112cb7cb36ddb2ade3918c))
* **grz-common:** resolve KeyError with long-read submissions ([#432](https://github.com/BfArM-MVH/grz-tools/issues/432)) ([81bd0cb](https://github.com/BfArM-MVH/grz-tools/commit/81bd0cbf411282c69352eb86b3fc53258bfe9cc1))

## [1.3.1](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.3.0...grz-common-v1.3.1) (2025-10-13)


### Bug Fixes

* **grz-cli,grz-common:** Check encryption progress logs before upload ([#406](https://github.com/BfArM-MVH/grz-tools/issues/406)) ([401a20a](https://github.com/BfArM-MVH/grz-tools/commit/401a20aef1476eb940abc0c9aaf74e409215e55e))
* **grz-cli,grz-common:** check validation progress logs before encrypt ([#411](https://github.com/BfArM-MVH/grz-tools/issues/411)) ([a33b342](https://github.com/BfArM-MVH/grz-tools/commit/a33b342da6f32a59c57acfa067584ac7798f9764))
* **grz-pydantic-models:** don't generate submission ID from redacted TAN ([#412](https://github.com/BfArM-MVH/grz-tools/issues/412)) ([c925e53](https://github.com/BfArM-MVH/grz-tools/commit/c925e53d4c36e003bca62343913233c52af73b14))

## [1.3.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.2.1...grz-common-v1.3.0) (2025-08-19)


### Features

* **grz-common:** add extra warnings for BAM files ([#356](https://github.com/BfArM-MVH/grz-tools/issues/356)) ([6c3b62a](https://github.com/BfArM-MVH/grz-tools/commit/6c3b62a6ada98e7a7ad4bb15b6ad86cf7c27c5c1))
* **grz-common:** Add proxy options to config ([#335](https://github.com/BfArM-MVH/grz-tools/issues/335)) ([a9acc4e](https://github.com/BfArM-MVH/grz-tools/commit/a9acc4ee487de19cc29965aff1d1b10a32f174f7))

## [1.2.1](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.2.0...grz-common-v1.2.1) (2025-08-05)


### Bug Fixes

* **grz-cli,grz-common,grzctl:** fix logging and migrate to grz-common ([#319](https://github.com/BfArM-MVH/grz-tools/issues/319)) ([51ada07](https://github.com/BfArM-MVH/grz-tools/commit/51ada073a2af93ba1a1c48f069b4546ce9bd2975))

## [1.2.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.1.1...grz-common-v1.2.0) (2025-07-31)


### Features

* **grzctl,grz-db,grz-common,grz-pydantic-models:** add columns, migration, and populate ([#306](https://github.com/BfArM-MVH/grz-tools/issues/306)) ([c158fa0](https://github.com/BfArM-MVH/grz-tools/commit/c158fa0cfe47ddacd66947dd57b814f43cfaefdc))


### Bug Fixes

* **grz-common:** bump grz-pydanic-models version ([#316](https://github.com/BfArM-MVH/grz-tools/issues/316)) ([b4cd8e2](https://github.com/BfArM-MVH/grz-tools/commit/b4cd8e2925a24e7822ede3ddbfa1def4dccf8b87))

## [1.1.1](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.1.0...grz-common-v1.1.1) (2025-07-23)


### Bug Fixes

* **grz-common:** correctly fallback without grz-check ([#298](https://github.com/BfArM-MVH/grz-tools/issues/298)) ([1ca0b20](https://github.com/BfArM-MVH/grz-tools/commit/1ca0b20a7f2b57f5e49144956fb86d9de1b4301c))

## [1.1.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.0.3...grz-common-v1.1.0) (2025-07-21)


### Features

* **grz-cli,grzctl,grz-check:** Add grz-check ([#240](https://github.com/BfArM-MVH/grz-tools/issues/240)) ([57048f6](https://github.com/BfArM-MVH/grz-tools/commit/57048f66888cb566887e627a2b973c3f8b1b83c5))

## [1.0.3](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.0.2...grz-common-v1.0.3) (2025-07-14)


### Bug Fixes

* **grz-common:** reduce validation logging verbosity ([#273](https://github.com/BfArM-MVH/grz-tools/issues/273)) ([18d15d9](https://github.com/BfArM-MVH/grz-tools/commit/18d15d94543dcfb4ca3fa8918094ca1a52b8812c))

## [1.0.2](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.0.1...grz-common-v1.0.2) (2025-07-03)


### Bug Fixes

* **grz-common,grz-cli,grzctl:** fix encrypt caching ([#257](https://github.com/BfArM-MVH/grz-tools/issues/257)) ([3d86767](https://github.com/BfArM-MVH/grz-tools/commit/3d86767c77352e1a44807e312faac7604bd04de8))
* **grz-common,grzctl,grz-cli:** remove runtime dependency on type stubs ([#258](https://github.com/BfArM-MVH/grz-tools/issues/258)) ([a116499](https://github.com/BfArM-MVH/grz-tools/commit/a116499de19655ec9c4a43093c2c077dd10efbbc))

## [1.0.1](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v1.0.0...grz-common-v1.0.1) (2025-07-02)


### Bug Fixes

* **grz-cli,grzctl:** ignore missing log files if force enabled ([#249](https://github.com/BfArM-MVH/grz-tools/issues/249)) ([f29099f](https://github.com/BfArM-MVH/grz-tools/commit/f29099f147cbe5cdd1ad21eb5f3ef0e42d7385d2))
* **grz-db,grzctl:** address previously unchecked mypy type checks ([#247](https://github.com/BfArM-MVH/grz-tools/issues/247)) ([e51a65b](https://github.com/BfArM-MVH/grz-tools/commit/e51a65b090c891f44c6c4cc7199138d4cb15c07a))

## [1.0.0](https://github.com/BfArM-MVH/grz-tools/compare/grz-common-v0.1.0...grz-common-v1.0.0) (2025-06-30)


### ⚠ BREAKING CHANGES

* **grz-cli,grzctl:** require GRZ and LE Id in config during validate ([#226](https://github.com/BfArM-MVH/grz-tools/issues/226))

### Features

* **grz-cli,grzctl:** require GRZ and LE Id in config during validate ([#226](https://github.com/BfArM-MVH/grz-tools/issues/226)) ([7043d9b](https://github.com/BfArM-MVH/grz-tools/commit/7043d9b3d66fcbd66bc102d9d0608467293ff7e1))
* **grz-common:** check for existing files before encrypting ([#230](https://github.com/BfArM-MVH/grz-tools/issues/230)) ([28b84fd](https://github.com/BfArM-MVH/grz-tools/commit/28b84fd8a1133824c0ed624d494777d279f697eb))
* **grzctl,grz-common:** redact tanG and localCaseId before archiving ([#225](https://github.com/BfArM-MVH/grz-tools/issues/225)) ([b189b2c](https://github.com/BfArM-MVH/grz-tools/commit/b189b2ca94d59f2f640b07e0e6cc7e36df546049))
* **grzctl,grz-common:** use marker files while cleaning ([#228](https://github.com/BfArM-MVH/grz-tools/issues/228)) ([aacfaf9](https://github.com/BfArM-MVH/grz-tools/commit/aacfaf9a5da1c9d36835f679e522ef0376dde1d4))


### Bug Fixes

* **grz-cli,grz-common:** Require click &gt;=8.2 ([#214](https://github.com/BfArM-MVH/grz-tools/issues/214)) ([bc6f839](https://github.com/BfArM-MVH/grz-tools/commit/bc6f839efa3a7b88025af66199b7eea06ac688ef))
* **grz-cli,grzctl:** downgrade read length mismatch to warning ([#236](https://github.com/BfArM-MVH/grz-tools/issues/236)) ([bb3ebdb](https://github.com/BfArM-MVH/grz-tools/commit/bb3ebdb16b2baf4898e4683ed3c2c7eea9b07db2))
* **grz-common:** improve missing file error message ([#171](https://github.com/BfArM-MVH/grz-tools/issues/171)) ([4e110e7](https://github.com/BfArM-MVH/grz-tools/commit/4e110e7c96b387b2c4ae8390c400a5a6b004f2bb))
* **grz-common:** simplify read_multiple_json ([#180](https://github.com/BfArM-MVH/grz-tools/issues/180)) ([2abbb3c](https://github.com/BfArM-MVH/grz-tools/commit/2abbb3cb7d75d5d0a5b2fc85aaf10e83ad780793))
* **grz-pydantic-models,grz-common:** Allow symlinks ([#179](https://github.com/BfArM-MVH/grz-tools/issues/179)) ([43fcf7a](https://github.com/BfArM-MVH/grz-tools/commit/43fcf7ab1ae1a81aa79656073e764f310e5ed851))
* **grzctl:** rewrite download logic ([#183](https://github.com/BfArM-MVH/grz-tools/issues/183)) ([75894eb](https://github.com/BfArM-MVH/grz-tools/commit/75894ebbbbffd3125ae81a51927c1beff3b33990))

## 0.1.0 (2025-06-11)


### Features

* migrate to monorepo configuration ([36c7360](https://github.com/BfArM-MVH/grz-tools/commit/36c736044ce09473cc664b4471117465c5cab9a3))

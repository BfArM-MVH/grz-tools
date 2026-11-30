# grzctl

Command-line tool for internal GRZ operations.

## Running a development version

1. Install [`uv`](https://docs.astral.sh/uv)
   - An easy way is to create a Conda environment containing `uv`.
2. Clone the `grz-tools` repository locally
3. From the repository root, use `uv run grzctl <grzctl options here>`
   - Alternatively, you can use `uv run --project path/to/repo grzctl <grzctl options here>` to run it from any directory.
     This is useful if your config uses relative paths and `grzctl` must therefore be run from a specific directory.

## Documentation

- [Registering change requests](docs/change-requests.md) — recording that a submission must be modified, deleted, or transferred, with the who/when/what audit trail.
- [Crypt4GH keys](docs/crypt4gh-keys.md): which Crypt4GH keys grz-cli and grzctl need, where they go in each config, and the key layouts of grzctl.
- [Example config](docs/example-config.yaml): a minimal grzctl config with placeholder values.
- [Test fixtures](docs/test-fixtures.md): the `test_fixtures` section of the config, which holds data that some tests need but that must not be in the repository, and a step-by-step guide to running the tests against the RKI VST test server (`--vst-live`).

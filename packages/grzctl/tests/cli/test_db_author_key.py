"""A grzctl run without a terminal signs with an author key without passphrase, and does not wait for input."""

import json
from pathlib import Path
from types import SimpleNamespace

import click.testing
import grzctl.cli
import pytest
import yaml
from cryptography.hazmat.primitives.serialization import (
    BestAvailableEncryption,
    Encoding,
    PrivateFormat,
    load_ssh_private_key,
)

SUBMISSION_ID = "260914050_2025-01-01_abcd1234"
PASSPHRASE = "correct horse battery staple"


@pytest.fixture
def no_prompt(monkeypatch: pytest.MonkeyPatch) -> None:
    """Fail the test if the author passphrase prompt opens. The runner has no terminal, so nothing could answer it."""

    def _fail(*args, **kwargs):
        raise AssertionError("the passphrase prompt must not open")

    monkeypatch.setattr("grz_db.models.author.getpass", _fail)


@pytest.fixture
def harness(tmp_path: Path, migrated_database_config) -> SimpleNamespace:
    """The CLI on a migrated database, whose author key has no passphrase and no configured one."""
    data = migrated_database_config.model_dump(mode="json", exclude_none=True, context={"reveal_secrets": True})
    plain_key_path = Path(data["db"]["author"]["private_key_path"])
    del data["db"]["author"]["private_key_passphrase"]

    encrypted_key_path = tmp_path / "alice.encrypted.sec"
    encrypted_key_path.write_bytes(
        load_ssh_private_key(plain_key_path.read_bytes(), password=None).private_bytes(
            Encoding.PEM, PrivateFormat.OpenSSH, BestAvailableEncryption(PASSPHRASE.encode())
        )
    )

    runner = click.testing.CliRunner()
    cli = grzctl.cli.build_cli()

    def invoke(*args: str, key_path: Path = plain_key_path, passphrase: str | None = None):
        config = json.loads(json.dumps(data))
        config["db"]["author"]["private_key_path"] = str(key_path)
        if passphrase is not None:
            config["db"]["author"]["private_key_passphrase"] = passphrase
        config_path = tmp_path / f"config.{key_path.name}.yaml"
        config_path.write_text(yaml.safe_dump(config))
        return runner.invoke(cli, ["--config", str(config_path), *args])

    return SimpleNamespace(invoke=invoke, encrypted_key_path=encrypted_key_path)


def _add_submission(harness) -> None:
    """Add the submission. Adding writes no state, so it signs nothing: only the later updates do."""
    result = harness.invoke("db", "submission", "add", SUBMISSION_ID)
    assert result.exit_code == 0, result.output


def _states(harness) -> list[str]:
    shown = harness.invoke("db", "submission", "show", SUBMISSION_ID, "--json")
    assert shown.exit_code == 0, shown.output
    return [state["state"] for state in json.loads(shown.stdout)["states"]]


def test_a_key_without_passphrase_signs_without_a_prompt(harness, no_prompt):
    _add_submission(harness)

    result = harness.invoke("db", "submission", "update", SUBMISSION_ID, "Uploading")

    assert result.exit_code == 0, result.output
    assert _states(harness) == ["Uploading"]


def test_an_encrypted_key_signs_with_the_configured_passphrase(harness, no_prompt):
    _add_submission(harness)

    result = harness.invoke(
        "db",
        "submission",
        "update",
        SUBMISSION_ID,
        "Uploading",
        key_path=harness.encrypted_key_path,
        passphrase=PASSPHRASE,
    )

    assert result.exit_code == 0, result.output
    assert _states(harness) == ["Uploading"]


def test_an_encrypted_key_without_passphrase_fails_instead_of_waiting(harness, no_prompt):
    _add_submission(harness)

    result = harness.invoke(
        "db", "submission", "update", SUBMISSION_ID, "Uploading", key_path=harness.encrypted_key_path
    )

    assert result.exit_code != 0
    assert "private_key_passphrase" in result.output + str(result.exception)
    assert _states(harness) == [], "nothing was signed"

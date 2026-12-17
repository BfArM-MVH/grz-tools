"""Unlocking the private key of the author that signs the changes to the database.

A key without a passphrase loads without a prompt, so a run without a terminal does not hang.
Only an encrypted key needs a passphrase: a configured one, or one typed in on a terminal.
"""

import pytest
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.serialization import (
    BestAvailableEncryption,
    Encoding,
    NoEncryption,
    PrivateFormat,
)
from grz_db.errors import DatabaseConfigurationError
from grz_db.models.author import Author

PASSPHRASE = "correct horse battery staple"


def _openssh(key: Ed25519PrivateKey, passphrase: str | None) -> bytes:
    encryption = BestAvailableEncryption(passphrase.encode()) if passphrase else NoEncryption()
    return key.private_bytes(Encoding.PEM, PrivateFormat.OpenSSH, encryption)


@pytest.fixture
def key() -> Ed25519PrivateKey:
    return Ed25519PrivateKey.generate()


@pytest.fixture
def prompts(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Record every passphrase prompt, and answer it with the right passphrase."""
    asked: list[str] = []

    def getpass(prompt: str) -> str:
        asked.append(prompt)
        return PASSPHRASE

    monkeypatch.setattr("grz_db.models.author.getpass", getpass)
    return asked


@pytest.fixture
def no_terminal(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("grz_db.models.author._has_terminal", lambda: False)


@pytest.fixture
def terminal(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("grz_db.models.author._has_terminal", lambda: True)


def _same_key(loaded: Ed25519PrivateKey, key: Ed25519PrivateKey) -> bool:
    return loaded.private_bytes_raw() == key.private_bytes_raw()


@pytest.mark.parametrize("configured", [None, ""])
def test_a_key_without_passphrase_loads_without_a_prompt(key, configured, prompts, no_terminal):
    author = Author("alice", _openssh(key, None), configured)

    assert _same_key(author.private_key(), key)
    assert prompts == []


def test_a_key_without_passphrase_loads_on_a_terminal_without_a_prompt(key, prompts, terminal):
    author = Author("alice", _openssh(key, None), None)

    assert _same_key(author.private_key(), key)
    assert prompts == []


def test_a_configured_passphrase_does_not_break_a_key_without_passphrase(key, prompts, no_terminal):
    """The passphrase is only for an encrypted key, so it is not an error that the key has none."""
    author = Author("alice", _openssh(key, None), PASSPHRASE)

    assert _same_key(author.private_key(), key)
    assert prompts == []


def test_an_encrypted_key_loads_with_the_configured_passphrase(key, prompts, no_terminal):
    author = Author("alice", _openssh(key, PASSPHRASE), PASSPHRASE)

    assert _same_key(author.private_key(), key)
    assert prompts == []


def test_a_wrong_configured_passphrase_is_reported_as_such(key, prompts, terminal):
    author = Author("alice", _openssh(key, PASSPHRASE), "wrong")

    with pytest.raises(ValueError, match="likely incorrect passphrase"):
        author.private_key()
    assert prompts == [], "a configured passphrase is not asked again"


def test_an_encrypted_key_asks_on_a_terminal_once(key, prompts, terminal):
    author = Author("alice", _openssh(key, PASSPHRASE), None)

    assert _same_key(author.private_key(), key)
    assert _same_key(author.private_key(), key)
    assert prompts == ["Passphrase for GRZ DB author (alice's) private key: "]


def test_an_empty_configured_passphrase_counts_as_not_configured(key, prompts, terminal):
    author = Author("alice", _openssh(key, PASSPHRASE), "")

    assert _same_key(author.private_key(), key)
    assert len(prompts) == 1


def test_an_encrypted_key_without_passphrase_and_without_terminal_fails_without_a_prompt(key, prompts, no_terminal):
    """The error names both ways to configure the passphrase, so a run under cron can be fixed from it."""
    author = Author("alice", _openssh(key, PASSPHRASE), None)

    with pytest.raises(DatabaseConfigurationError) as excinfo:
        author.private_key()

    message = str(excinfo.value)
    assert "alice" in message
    assert "db.author.private_key_passphrase" in message
    assert "GRZ_DB__AUTHOR__PRIVATE_KEY_PASSPHRASE" in message
    assert "\n" not in message
    assert prompts == []


def test_a_key_of_another_type_is_refused(prompts, no_terminal):
    from cryptography.hazmat.primitives.asymmetric.rsa import generate_private_key

    rsa = generate_private_key(public_exponent=65537, key_size=2048)
    author = Author("alice", rsa.private_bytes(Encoding.PEM, PrivateFormat.OpenSSH, NoEncryption()), None)

    with pytest.raises(TypeError, match="Ed25519PrivateKey"):
        author.private_key()

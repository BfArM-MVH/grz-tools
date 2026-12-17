import functools
import logging
import sys
from getpass import getpass

from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.serialization import load_ssh_private_key
from cryptography.hazmat.primitives.serialization.ssh import SSHPrivateKeyTypes

from ..errors import DatabaseConfigurationError

log = logging.getLogger(__name__)


def _has_terminal() -> bool:
    """Whether the passphrase can be asked for, which it can if stdin is a terminal."""
    return sys.stdin.isatty()


class Author:
    def __init__(self, name: str, private_key_bytes: bytes, private_key_passphrase: str | None):
        self.name = name
        self.private_key_bytes = private_key_bytes
        self.private_key_passphrase = private_key_passphrase

    # cache to avoid asking for passphrase multiple times if needed
    @functools.cache  # noqa: B019
    def private_key(self) -> Ed25519PrivateKey:
        """Unlock the private key.

        The passphrase is only needed for an encrypted key, and only then is it looked for: the configured
        one, else one typed in on a terminal. A key without passphrase loads at once, so a run without
        a terminal (cron, systemd, CI, a container) does not wait for input.

        :raises DatabaseConfigurationError: If the key is encrypted, and there is neither a configured
            passphrase nor a terminal to ask on.
        :raises ValueError: If the passphrase is wrong, or the key is invalid.
        :raises TypeError: If the key is not an Ed25519 key.
        """
        log.info(f"Loading private key of {self.name}…")
        try:
            # Without a password, only an encrypted key raises a TypeError.
            private_key = load_ssh_private_key(self.private_key_bytes, password=None)
        except TypeError:
            private_key = self._load_encrypted_private_key()
        if not isinstance(private_key, Ed25519PrivateKey):
            raise TypeError(f"private_key must be an Ed25519PrivateKey. Got {type(private_key)}")
        return private_key

    def _load_encrypted_private_key(self) -> SSHPrivateKeyTypes:
        passphrase = self.private_key_passphrase  # empty counts as not configured
        if not passphrase:
            if not _has_terminal():
                raise DatabaseConfigurationError(
                    f"The private key of GRZ DB author '{self.name}' is encrypted, but no passphrase is configured "
                    "and there is no terminal to ask on. Set db.author.private_key_passphrase "
                    "or the environment variable GRZ_DB__AUTHOR__PRIVATE_KEY_PASSPHRASE."
                )
            passphrase = getpass(prompt=f"Passphrase for GRZ DB author ({self.name}'s) private key: ")
        try:
            return load_ssh_private_key(self.private_key_bytes, password=passphrase.encode("utf-8"))
        except ValueError as e:
            if "Corrupt data: broken checksum" in str(e):
                raise ValueError("Could not load private key, likely incorrect passphrase supplied.") from e
            raise

"""CMS/PKCS#7 signatures for requests to the RKI Vertrauensstelle (VST).

Every VST request carries two signatures by the data node, both CMS ``SignedData`` (RFC 5652)
with ECDSA over SHA-256 and the signed attributes ``contentType``, ``signingTime`` and
``messageDigest``, the signing certificate embedded:

* the *Anmelde-Token* in the ``Authorization`` header, over the fixed value ``genom``;
* the ``Signature`` field of the body, detached, over the request's signing payload
  (:meth:`grz_pydantic_models.vst.SignedRequest.signing_payload`).

The VST reads the sender's Telematik-ID from the certificate's Admission extension and
rejects a ``signingTime`` more than 10 s off its own clock.

In production the key lives on the SMC-B behind the TI connector. Until that exists,
:class:`CmsSigner` signs with a key and certificate held in files, and :func:`mock_signer`
makes a self-signed identity of the kind the RKI test server accepts, as the RKI C# examples
do. A connector-backed signer only has to implement :class:`Signer`.

The construction follows ``rki-tests/mvh_genom_journey.py``, which the test server accepted on
2026-11-02.
"""

import datetime
import hashlib
from pathlib import Path
from typing import Protocol

from asn1crypto import algos, cms
from asn1crypto import x509 as asn1_x509
from cryptography import x509
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.asymmetric import ec
from cryptography.hazmat.primitives.serialization import Encoding, PublicFormat, load_pem_private_key
from cryptography.x509.oid import NameOID

ADMISSION_OID = "1.3.36.8.3.3"
"""OID of the Admission extension (common-PKI) that carries the Telematik-ID."""

_MOCK_PROFESSION_NAME = "IntegrationTests"
_MOCK_PROFESSION_OID = "1.2.3"


class Signer(Protocol):
    """Makes the CMS signatures of the data node."""

    @property
    def telematik_id(self) -> str | None:
        """Telematik-ID the signatures are made under, when known; for messages only."""
        ...

    def sign(self, content: bytes, *, detached: bool, signing_time: datetime.datetime) -> bytes:
        """Sign *content*.

        :param content: Bytes to sign.
        :param detached: Whether to leave *content* out of the container.
        :param signing_time: Value of the ``signingTime`` attribute, in UTC.
        :returns: The DER encoding of the CMS ``ContentInfo``.
        """
        ...


class CmsSigner:
    """Signs with an EC private key and its certificate, as the VST expects.

    :param private_key: The signing key.
    :param certificate: Certificate of *private_key*, with the Admission extension.
    """

    def __init__(self, private_key: ec.EllipticCurvePrivateKey, certificate: x509.Certificate):
        if not isinstance(private_key, ec.EllipticCurvePrivateKey):
            raise TypeError("the VST signer needs an elliptic-curve private key")
        spki = (Encoding.DER, PublicFormat.SubjectPublicKeyInfo)
        if certificate.public_key().public_bytes(*spki) != private_key.public_key().public_bytes(*spki):
            raise ValueError("the certificate does not belong to the private key")
        self._key = private_key
        self._certificate = asn1_x509.Certificate.load(certificate.public_bytes(Encoding.DER))
        self._telematik_id = telematik_id_of(certificate)

    @classmethod
    def from_files(cls, private_key_path: Path, certificate_path: Path, passphrase: str | None = None) -> "CmsSigner":
        """Load a PEM private key and a PEM or DER certificate.

        :param private_key_path: PEM file with the private key.
        :param certificate_path: PEM or DER file with its certificate.
        :param passphrase: Passphrase of an encrypted private key.
        :returns: The signer.
        :raises ValueError: if a file cannot be read as key or certificate, or they do not match.
        :raises TypeError: if the key is not an elliptic-curve key.
        """
        key = load_pem_private_key(
            private_key_path.read_bytes(), password=passphrase.encode("utf-8") if passphrase else None
        )
        raw = certificate_path.read_bytes()
        certificate = (
            x509.load_pem_x509_certificate(raw) if b"-----BEGIN" in raw else x509.load_der_x509_certificate(raw)
        )
        return cls(key, certificate)  # type: ignore[arg-type]

    @property
    def telematik_id(self) -> str | None:
        return self._telematik_id

    def sign(self, content: bytes, *, detached: bool, signing_time: datetime.datetime) -> bytes:
        signed_attrs = cms.CMSAttributes(
            [
                cms.CMSAttribute({"type": "content_type", "values": ["data"]}),
                cms.CMSAttribute(
                    {
                        "type": "signing_time",
                        "values": [
                            cms.Time({"utc_time": signing_time.astimezone(datetime.UTC).replace(microsecond=0)})
                        ],
                    }
                ),
                cms.CMSAttribute({"type": "message_digest", "values": [hashlib.sha256(content).digest()]}),
            ]
        )
        # ECDSA is computed over the DER of the signed attributes as a SET OF (RFC 5652, 5.4).
        signature = self._key.sign(signed_attrs.dump(force=True), ec.ECDSA(hashes.SHA256()))
        digest_algorithm = algos.DigestAlgorithm({"algorithm": "sha256"})
        signer_info = cms.SignerInfo(
            {
                "version": "v1",
                "sid": cms.SignerIdentifier(
                    {
                        "issuer_and_serial_number": cms.IssuerAndSerialNumber(
                            {"issuer": self._certificate.issuer, "serial_number": self._certificate.serial_number}
                        )
                    }
                ),
                "digest_algorithm": digest_algorithm,
                "signed_attrs": signed_attrs,
                "signature_algorithm": algos.SignedDigestAlgorithm({"algorithm": "sha256_ecdsa"}),
                "signature": signature,
            }
        )
        encapsulated: dict[str, object] = {"content_type": "data"}
        if not detached:
            encapsulated["content"] = content
        signed_data = cms.SignedData(
            {
                "version": "v1",
                "digest_algorithms": [digest_algorithm],
                "encap_content_info": cms.ContentInfo(encapsulated),
                "certificates": [self._certificate],
                "signer_infos": [signer_info],
            }
        )
        return cms.ContentInfo({"content_type": "signed_data", "content": signed_data}).dump()


def telematik_id_of(certificate: x509.Certificate) -> str | None:
    """Read the Telematik-ID (``registrationNumber``) from a certificate's Admission extension.

    :param certificate: The certificate.
    :returns: The Telematik-ID, or ``None`` when the extension is absent or holds none.
    """
    try:
        extension = certificate.extensions.get_extension_for_oid(x509.ObjectIdentifier(ADMISSION_OID))
    except x509.ExtensionNotFound:
        return None
    value = extension.value
    der = value.value if isinstance(value, x509.UnrecognizedExtension) else value.public_bytes()
    return _registration_number(der)


def _registration_number(der: bytes) -> str | None:
    """The first PrintableString nested in *der*, which in an AdmissionSyntax is the registrationNumber."""
    offset = 0
    while offset + 2 <= len(der):
        tag, length_octet = der[offset], der[offset + 1]
        offset += 2
        if length_octet & 0x80:
            count = length_octet & 0x7F
            length = int.from_bytes(der[offset : offset + count], "big")
            offset += count
        else:
            length = length_octet
        value = der[offset : offset + length]
        offset += length
        if tag == 0x13:  # PrintableString
            return value.decode("ascii", errors="replace")
        if tag & 0x20 and (found := _registration_number(value)) is not None:  # constructed
            return found
    return None


# --------------------------------------------------------------------------- #
# Mock identity for the RKI test server
# --------------------------------------------------------------------------- #


def _der(tag: int, value: bytes) -> bytes:
    length = len(value)
    if length < 0x80:
        encoded = bytes([length])
    else:
        octets = length.to_bytes((length.bit_length() + 7) // 8, "big")
        encoded = bytes([0x80 | len(octets)]) + octets
    return bytes([tag]) + encoded + value


def _der_oid(oid: str) -> bytes:
    parts = [int(p) for p in oid.split(".")]
    body = bytearray([40 * parts[0] + parts[1]])
    for part in parts[2:]:
        chunk = [part & 0x7F]
        part >>= 7
        while part:
            chunk.insert(0, (part & 0x7F) | 0x80)
            part >>= 7
        body.extend(chunk)
    return _der(0x06, bytes(body))


def admission_extension(telematik_id: str) -> bytes:
    """DER of an Admission extension value carrying *telematik_id*, shaped like the RKI C# example.

    ``AdmissionSyntax { contentsOfAdmissions: SEQUENCE OF Admissions { professionInfos: SEQUENCE OF
    ProfessionInfo { professionItems, professionOIDs, registrationNumber } } }``.

    :param telematik_id: The Telematik-ID, e.g. ``5-2-424242424``.
    :returns: The DER of the extension value.
    """
    sequence = 0x30
    profession_info = _der(
        sequence,
        _der(sequence, _der(0x0C, _MOCK_PROFESSION_NAME.encode("utf-8")))
        + _der(sequence, _der_oid(_MOCK_PROFESSION_OID))
        + _der(0x13, telematik_id.encode("ascii")),
    )
    return _der(sequence, _der(sequence, _der(sequence, _der(sequence, profession_info))))


def mock_signer(telematik_id: str, now: datetime.datetime | None = None) -> CmsSigner:
    """A signer with a fresh, self-signed brainpoolP256r1 identity, as the RKI test server accepts.

    Stands in for the TI connector, which the test server does not use: it trusts any
    certificate and reads only the Telematik-ID. Never valid against the production VST.

    :param telematik_id: Telematik-ID to put into the Admission extension.
    :param now: Server time to centre the one-day validity on; defaults to the local clock.
    :returns: The signer.
    """
    now = now or datetime.datetime.now(datetime.UTC)
    key = ec.generate_private_key(ec.BrainpoolP256R1())
    name = x509.Name([x509.NameAttribute(NameOID.COMMON_NAME, _MOCK_PROFESSION_NAME)])
    certificate = (
        x509.CertificateBuilder()
        .subject_name(name)
        .issuer_name(name)
        .public_key(key.public_key())
        .serial_number(x509.random_serial_number())
        .not_valid_before(now - datetime.timedelta(minutes=5))
        .not_valid_after(now + datetime.timedelta(days=1))
        .add_extension(
            x509.UnrecognizedExtension(x509.ObjectIdentifier(ADMISSION_OID), admission_extension(telematik_id)),
            critical=False,
        )
        .sign(key, hashes.SHA256())
    )
    return CmsSigner(key, certificate)

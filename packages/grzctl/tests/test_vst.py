"""Tests for the VST client and its signatures, against a fake VST: no network, no TI."""

import base64
import datetime
import hashlib
import json
from pathlib import Path

import pytest
from cryptography import x509
from cryptography.hazmat.primitives.serialization import Encoding, NoEncryption, PrivateFormat
from grz_pydantic_models.vst import PseudonymRequestData
from grzctl.vst import (
    CmsSigner,
    VorgangsnummerNotFoundError,
    VstClient,
    VstRejectedError,
    VstResponseError,
    mock_signer,
    telematik_id_of,
)
from grzctl.vst.testing import FakeVst, load_vst_recording, verify_cms

# Read now, before the session fixture points HOME elsewhere.
RECORDING = load_vst_recording()
NODE = "5-2-424242424"
SUBMITTER = "123456789"
TAN = hashlib.sha256(b"a made-up Vorgangsnummer").hexdigest()
PSN = b"pseudonym-bytes-of-a-patient-01"


@pytest.fixture
def fake() -> FakeVst:
    return FakeVst(pseudonyms={TAN: PSN}, data_node=NODE)


def _client(fake: FakeVst, signer=None, **kwargs) -> VstClient:
    return VstClient("https://vst.invalid", signer or mock_signer(NODE), session=fake, **kwargs)  # type: ignore[arg-type]


@pytest.mark.skipif(RECORDING is None, reason="no test_fixtures.vst section in the grzctl configuration")
def test_verifier_accepts_the_signature_the_test_server_accepted():
    """Pins :func:`verify_cms` to reality: the recorded request passed the RKI test server."""
    assert RECORDING is not None
    request = PseudonymRequestData.model_validate_json(json.dumps(RECORDING["result_request"]))

    telematik_id, _ = verify_cms(request.signature, request.signing_payload())

    assert telematik_id == RECORDING["telematik_id"]


def test_mock_signer_signs_what_the_verifier_accepts():
    signer = mock_signer(NODE)
    now = datetime.datetime(2026, 11, 2, 10, 43, 23, tzinfo=datetime.UTC)

    for detached in (True, False):
        telematik_id, signing_time = verify_cms(signer.sign(b"genom", detached=detached, signing_time=now), b"genom")
        assert telematik_id == NODE
        assert signing_time == now
    assert signer.telematik_id == NODE


def test_file_signer_loads_key_and_certificate(tmp_path: Path):
    mock = mock_signer(NODE)
    key_path, cert_path = tmp_path / "key.pem", tmp_path / "cert.pem"
    key_path.write_bytes(mock._key.private_bytes(Encoding.PEM, PrivateFormat.PKCS8, NoEncryption()))
    cert_path.write_bytes(x509.load_der_x509_certificate(mock._certificate.dump()).public_bytes(Encoding.PEM))

    signer = CmsSigner.from_files(key_path, cert_path)

    assert signer.telematik_id == NODE
    verify_cms(signer.sign(b"x", detached=True, signing_time=datetime.datetime.now(datetime.UTC)), b"x")


def test_file_signer_rejects_a_certificate_of_another_key(tmp_path: Path):
    key_path, cert_path = tmp_path / "key.pem", tmp_path / "cert.der"
    key_path.write_bytes(mock_signer(NODE)._key.private_bytes(Encoding.PEM, PrivateFormat.PKCS8, NoEncryption()))
    cert_path.write_bytes(mock_signer(NODE)._certificate.dump())

    with pytest.raises(ValueError, match="does not belong"):
        CmsSigner.from_files(key_path, cert_path)


def test_telematik_id_of_a_certificate_without_admission():
    from cryptography.hazmat.primitives import hashes
    from cryptography.hazmat.primitives.asymmetric import ec
    from cryptography.x509.oid import NameOID

    key = ec.generate_private_key(ec.SECP256R1())
    name = x509.Name([x509.NameAttribute(NameOID.COMMON_NAME, "x")])
    now = datetime.datetime.now(datetime.UTC)
    certificate = (
        x509.CertificateBuilder()
        .subject_name(name)
        .issuer_name(name)
        .public_key(key.public_key())
        .serial_number(1)
        .not_valid_before(now)
        .not_valid_after(now + datetime.timedelta(days=1))
        .sign(key, hashes.SHA256())
    )
    assert telematik_id_of(certificate) is None


def test_fetch_pseudonym(fake: FakeVst):
    fetched = _client(fake).fetch_pseudonym(TAN, SUBMITTER)

    assert fetched.psn == base64.b64encode(PSN).decode()
    assert fetched.vorgangsnummer == TAN
    (request,) = fake.received
    assert request.vn == TAN and request.submitter_id == SUBMITTER


def test_a_vorgangsnummer_is_redeemed_once(fake: FakeVst):
    client = _client(fake)
    client.fetch_pseudonym(TAN, SUBMITTER)

    with pytest.raises(VorgangsnummerNotFoundError) as excinfo:
        client.fetch_pseudonym(TAN, SUBMITTER)
    assert excinfo.value.status == 404 and excinfo.value.detail == "NotFound"


def test_another_data_node_is_refused(fake: FakeVst):
    with pytest.raises(VstRejectedError) as excinfo:
        _client(fake, signer=mock_signer("5-2-000000000")).fetch_pseudonym(TAN, SUBMITTER)
    assert excinfo.value.status == 403
    assert not isinstance(excinfo.value, VorgangsnummerNotFoundError)


def test_an_answer_that_fails_its_signature_is_refused_with_its_body(fake: FakeVst):
    fake.tamper = True

    with pytest.raises(VstResponseError) as excinfo:
        _client(fake).fetch_pseudonym(TAN, SUBMITTER)
    assert base64.b64encode(PSN).decode() in excinfo.value.body


def test_clock_sync_lets_a_skewed_host_sign(fake: FakeVst):
    fake.clock_offset = datetime.timedelta(seconds=30)
    client = _client(fake)

    with pytest.raises(VstRejectedError) as excinfo:
        client.fetch_pseudonym(TAN, SUBMITTER)
    assert excinfo.value.status == 401

    offset = client.sync_clock()
    assert abs(offset.total_seconds() - 30) <= 2
    assert client.fetch_pseudonym(TAN, SUBMITTER).vorgangsnummer == TAN

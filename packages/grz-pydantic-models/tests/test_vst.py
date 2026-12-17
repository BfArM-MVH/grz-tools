"""
Tests of the RKI Vertrauensstelle (VST) models, with made-up values.

The checks against an exchange recorded with the RKI test server are in grzctl, which reads the
recording from its configuration.
"""

import base64
import hashlib
import json

import pytest
from grz_pydantic_models.vst import (
    ErrorDetails,
    MigrationRequestData,
    PseudonymRequestData,
    PseudonymResult,
    VnRequestData,
    VnResult,
)
from pydantic import ValidationError


def b64(raw: bytes) -> str:
    return base64.b64encode(raw).decode("ascii")


# Made up. Values from the RKI documents or the recorded run stay out of the repository.
AN_TEXT = "AN-MADE-UP-42"
KVNR_TEXT = "Z987654320"
DATA_NODE_ID_TEXT = "GRZXYZ042"
VN_HEX = hashlib.sha256(b"a made-up Vorgangsnummer").hexdigest()
VN_WIRE = b64(VN_HEX.encode())
SUBMITTER_ID_TEXT = "123456789"
PSN = bytes(range(32))

MIGRATE_WIRE = {
    "AN": b64(AN_TEXT.encode()),
    "KVNR": b64(KVNR_TEXT.encode()),
    "VN": VN_WIRE,
    "DataNodeId": b64(DATA_NODE_ID_TEXT.encode()),
    "SubmitterId": b64(SUBMITTER_ID_TEXT.encode()),
    "Signature": b64(b"\x30\x82 not a real CMS container"),
}
RESULT_RESPONSE_WIRE = {
    "psn": b64(PSN),
    "vn": VN_WIRE,
    "signature": b64(hashlib.sha256(PSN + b"_" + VN_WIRE.encode()).digest()),
}


# --------------------------------------------------------------------------- #
# Requests
# --------------------------------------------------------------------------- #


def test_wire_field_order_is_the_documented_one():
    assert list(json.loads(MigrationRequestData.model_validate_json(json.dumps(MIGRATE_WIRE)).model_dump_json())) == [
        "AN",
        "KVNR",
        "VN",
        "DataNodeId",
        "SubmitterId",
        "Signature",
    ]


def test_signing_payload_of_the_requests():
    """Plain values joined by ``_``: AN_KVNR_VN_DataNodeId_SubmitterId, AN_KVNR_DataNodeId_SubmitterId, VN_SubmitterId."""
    migrate = MigrationRequestData.model_validate_json(json.dumps(MIGRATE_WIRE))
    assert migrate.signing_payload() == b"_".join(
        [AN_TEXT.encode(), KVNR_TEXT.encode(), VN_HEX.encode(), DATA_NODE_ID_TEXT.encode(), SUBMITTER_ID_TEXT.encode()]
    )

    result = PseudonymRequestData.model_validate_json(
        json.dumps({k: MIGRATE_WIRE[k] for k in ("VN", "SubmitterId", "Signature")})
    )
    assert result.signing_payload() == VN_HEX.encode() + b"_" + SUBMITTER_ID_TEXT.encode()

    vn_request = VnRequestData.model_validate_json(json.dumps({k: v for k, v in MIGRATE_WIRE.items() if k != "VN"}))
    assert vn_request.signing_payload() == b"_".join(
        [AN_TEXT.encode(), KVNR_TEXT.encode(), DATA_NODE_ID_TEXT.encode(), SUBMITTER_ID_TEXT.encode()]
    )


def test_vn_request_has_no_vn_field():
    with pytest.raises(ValidationError, match="extra_forbidden"):
        VnRequestData.model_validate_json(json.dumps(MIGRATE_WIRE))


def test_wire_names_are_case_sensitive():
    """The OpenAPI documents give exact names and the server was seen to use them; other casings are unknown fields."""
    wire = {**{k: v for k, v in MIGRATE_WIRE.items() if k != "KVNR"}, "Kvnr": MIGRATE_WIRE["KVNR"]}
    with pytest.raises(ValidationError, match="extra_forbidden"):
        MigrationRequestData.model_validate_json(json.dumps(wire))


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("AN", b64(b"ab")),  # too short
        ("AN", b64(b"x" * 41)),  # too long
        ("KVNR", b64(b"not-a-kvnr")),
        ("KVNR", b64(b"Z98765432")),  # nine characters
        ("DataNodeId", b64(b" GRZXYZ042")),  # stray space, as in one example of the PDF spec
        ("DataNodeId", b64(b"XYZK00007")),  # neither GRZ nor KDK
        ("SubmitterId", b64(b"ID-LE-12341")),  # an example of the PDF spec, not a nine-digit TID
        ("VN", b64(b"too short")),
        ("VN", b64(b"g" * 64)),  # 64 characters, not hexadecimal
        ("VN", b64(bytes.fromhex(VN_HEX))),  # the 32 raw bytes, as in the PDF's examples, not the hex text
    ],
)
def test_invalid_field_values_are_rejected(field: str, value: str):
    wire = {**MIGRATE_WIRE, field: value}
    with pytest.raises(ValidationError):
        MigrationRequestData.model_validate_json(json.dumps(wire))


@pytest.mark.parametrize("field", ["AN", "VN", "Signature"])
def test_non_base64_value_is_rejected(field: str):
    wire = {**MIGRATE_WIRE, field: "not base64 !!!"}
    with pytest.raises(ValidationError, match="not valid Base64"):
        MigrationRequestData.model_validate_json(json.dumps(wire))


def test_non_utf8_text_is_rejected():
    wire = {**MIGRATE_WIRE, "AN": b64(b"\xff\xfe\xfd")}
    with pytest.raises(ValidationError, match="not UTF-8"):
        MigrationRequestData.model_validate_json(json.dumps(wire))


# --------------------------------------------------------------------------- #
# Responses
# --------------------------------------------------------------------------- #


def test_result_response_verifies():
    model = PseudonymResult.model_validate_json(json.dumps(RESULT_RESPONSE_WIRE))

    assert model.psn == PSN
    assert model.vorgangsnummer == VN_HEX
    assert model.verify_signature()
    assert json.loads(model.model_dump_json()) == RESULT_RESPONSE_WIRE


def test_tampered_result_response_fails_verification():
    wire = {**RESULT_RESPONSE_WIRE, "psn": b64(bytes(32))}
    assert not PseudonymResult.model_validate_json(json.dumps(wire)).verify_signature()


def test_response_signature_hashes_the_wire_text_of_vn():
    """The hex text is what the LE signs; the VST hashes the Base64 text it echoes."""
    over_wire_text = hashlib.sha256(PSN + b"_" + VN_WIRE.encode()).digest()
    over_hex_text = hashlib.sha256(PSN + b"_" + VN_HEX.encode()).digest()

    assert PseudonymResult(psn=PSN, vn=VN_WIRE, signature=over_wire_text).verify_signature()
    assert not PseudonymResult(psn=PSN, vn=VN_WIRE, signature=over_hex_text).verify_signature()


def test_response_fields_are_optional():
    empty = PseudonymResult.model_validate_json("{}")
    assert (empty.psn, empty.vn, empty.signature) == (None, None, None)
    assert empty.vorgangsnummer is None
    assert not empty.verify_signature()

    nulls = PseudonymResult.model_validate_json('{"psn": null, "vn": null, "signature": null}')
    assert nulls == empty


def test_response_vn_accepts_the_hexadecimal_text_too():
    assert PseudonymResult(vn=VN_HEX).vorgangsnummer == VN_HEX
    with pytest.raises(ValueError, match="neither a hexadecimal Vorgangsnummer"):
        _ = PseudonymResult(vn="bm90IGEgdm4=").vorgangsnummer  # "not a vn"


def test_vn_result_mirrors_pseudonym_result():
    signature = hashlib.sha256(VN_WIRE.encode()).digest()
    model = VnResult.model_validate_json(json.dumps({"vn": VN_WIRE, "signature": b64(signature)}))

    assert model.vorgangsnummer == VN_HEX
    assert model.verify_signature()
    assert not VnResult(vn=VN_WIRE).verify_signature()
    assert VnResult.model_validate_json("{}").vorgangsnummer is None


def test_unknown_field_is_rejected():
    with pytest.raises(ValidationError, match="extra_forbidden"):
        PseudonymResult.model_validate_json(json.dumps({**RESULT_RESPONSE_WIRE, "traceId": "x"}))


# --------------------------------------------------------------------------- #
# Errors
# --------------------------------------------------------------------------- #


def test_error_details():
    assert ErrorDetails.model_validate_json('{"detail": "NotFound"}').detail == "NotFound"
    for body in ("{}", '{"detail": ""}', '{"detail": "Unauthorized", "traceId": "abc"}'):
        with pytest.raises(ValidationError):
            ErrorDetails.model_validate_json(body)

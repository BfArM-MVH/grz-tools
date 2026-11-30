"""
The VST models against the exchange recorded with the RKI test server on 2026-11-02.

The bodies carry real test Vorgangsnummern, so they are read from ``test_fixtures.vst`` in the grzctl
configuration (see ``packages/grzctl/docs/test-fixtures.md``); without it these tests are skipped.
"""

import base64
import json

import pytest
from grz_pydantic_models.vst import MigrationRequestData, PseudonymRequestData, PseudonymResult
from grzctl.vst.testing import load_vst_recording

# Read now, before the session fixture points HOME elsewhere.
RECORDING = load_vst_recording()
pytestmark = pytest.mark.skipif(RECORDING is None, reason="no test_fixtures.vst section in the grzctl configuration")

MIGRATE_WIRE = RECORDING["migrate_request"] if RECORDING else {}
RESULT_REQUEST_WIRE = RECORDING["result_request"] if RECORDING else {}
RESULT_RESPONSES_WIRE = RECORDING["result_responses"] if RECORDING else []


def text_of(wire: str) -> str:
    return base64.b64decode(wire).decode()


def test_migrate_request_reads_and_writes_the_wire_form():
    model = MigrationRequestData.model_validate_json(json.dumps(MIGRATE_WIRE))

    assert model.an == text_of(MIGRATE_WIRE["AN"])
    assert model.kvnr == text_of(MIGRATE_WIRE["KVNR"])
    assert model.vn == text_of(MIGRATE_WIRE["VN"])
    assert model.data_node_id == text_of(MIGRATE_WIRE["DataNodeId"])
    assert model.submitter_id == text_of(MIGRATE_WIRE["SubmitterId"])
    # A detached CMS container: DER SEQUENCE, not UTF-8 text.
    assert model.signature[:2] == b"\x30\x82"

    assert json.loads(model.model_dump_json()) == MIGRATE_WIRE


def test_result_request_round_trips():
    model = PseudonymRequestData.model_validate_json(json.dumps(RESULT_REQUEST_WIRE))

    assert model.vn == text_of(RESULT_REQUEST_WIRE["VN"])
    assert model.submitter_id == text_of(RESULT_REQUEST_WIRE["SubmitterId"])
    assert json.loads(model.model_dump_json()) == RESULT_REQUEST_WIRE


def test_request_built_from_plain_values_matches_the_recorded_body():
    plain = {name: text_of(value) for name, value in MIGRATE_WIRE.items() if name != "Signature"}
    signature = base64.b64decode(MIGRATE_WIRE["Signature"])
    model = MigrationRequestData(
        an=plain["AN"],
        kvnr=plain["KVNR"],
        vn=plain["VN"],
        data_node_id=plain["DataNodeId"],
        submitter_id=plain["SubmitterId"],
        signature=signature,
    )

    assert json.loads(model.model_dump_json()) == MIGRATE_WIRE
    assert model.model_dump() == {**plain, "Signature": signature}


@pytest.mark.parametrize("wire", RESULT_RESPONSES_WIRE, ids=lambda w: w["vn"][:12])
def test_result_responses_verify(wire: dict):
    model = PseudonymResult.model_validate_json(json.dumps(wire))

    assert len(model.psn) == 32
    assert model.vn == wire["vn"]  # kept as sent
    assert model.vorgangsnummer == base64.b64decode(wire["vn"]).decode()
    assert model.verify_signature()
    assert json.loads(model.model_dump_json()) == wire

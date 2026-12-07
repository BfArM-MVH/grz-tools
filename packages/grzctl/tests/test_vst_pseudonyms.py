"""Tests for fetching and recording pseudonyms.

Most run against a fake VST: no network, no TI. Two kinds need data from the grzctl configuration
(see ``packages/grzctl/docs/test-fixtures.md``) and are skipped without it:

- ``test_fixtures.vst``: the answers the RKI test server once gave are replayed, so its real
  signatures go through :func:`fetch_psn`.
- ``test_fixtures.vst_server``: a fresh Vorgangsnummer is reported to the RKI test server and its
  pseudonym fetched there. These tests are marked ``vst_live`` and run only with ``--vst-live``, since
  the server answers only whitelisted IP addresses. Each run redeems a few Vorgangsnummern there.
"""

import base64
import datetime
import json
import logging
import secrets

import pytest
import requests
from grz_db.models.submission import SubmissionDb, SubmissionType
from grz_pydantic_models.vst import MigrationRequestData
from grzctl.vst import VorgangsnummerNotFoundError, VstClient, VstRejectedError, mock_signer
from grzctl.vst.pseudonyms import fetch_psn
from grzctl.vst.testing import FakeVst, load_vst_recording, load_vst_server

NODE = "5-2-424242424"
SUBMITTER = "123456789"

# Read now, before the session fixture points HOME elsewhere.
RECORDING = load_vst_recording()
SERVER = load_vst_server()

MIGRATE_PATH = "/psngen/api/v1/pseudonym/migrate"


def _tan(digit: str) -> str:
    return digit * 64


def _psn_text(psn: bytes) -> str:
    return base64.b64encode(psn).decode()


@pytest.fixture
def fake() -> FakeVst:
    return FakeVst(data_node=NODE)


@pytest.fixture
def client(fake: FakeVst) -> VstClient:
    return VstClient("https://vst.invalid", mock_signer(NODE), session=fake)  # type: ignore[arg-type]


def _linked(
    db: SubmissionDb, suffix: str, local_case_id: str, tan_g: str | None, submitter: str = SUBMITTER
) -> tuple[str, int]:
    sid = f"{submitter}_2026-01-01_{suffix}"
    db.add_submission(sid)
    db.modify_submission(sid, "submission_type", SubmissionType.initial.value)
    db.modify_submission(sid, "submitter_id", submitter)
    if tan_g is not None:
        db.modify_submission(sid, "tan_g", tan_g)
    case = db.assign_case(
        sid, submitter_id=submitter, local_case_id=local_case_id, submission_type=SubmissionType.initial
    )
    assert case.id is not None
    return sid, case.id


def test_stores_the_pseudonym_on_the_case(db, client, fake):
    sid, case_id = _linked(db, "0000000a", "caseX", _tan("a"))
    fake.pseudonyms[_tan("a")] = b"patient-1"

    assert fetch_psn(db, client, sid) == _psn_text(b"patient-1")
    assert db.get_case(case_id).psn == _psn_text(b"patient-1")


def test_a_case_with_a_pseudonym_is_not_asked_again(db, client, fake):
    sid, case_id = _linked(db, "0000000a", "caseX", _tan("a"))
    db.modify_case(case_id, "psn", "known")

    with pytest.raises(ValueError, match="already has a pseudonym"):
        fetch_psn(db, client, sid)
    assert fake.received == []


def test_a_submission_without_tan_g_is_not_sent(db, client, fake):
    sid, _ = _linked(db, "0000000a", "caseX", None)

    with pytest.raises(ValueError, match="no tanG"):
        fetch_psn(db, client, sid)
    assert fake.received == []


def test_an_unknown_vorgangsnummer_propagates(db, client, fake):
    sid, case_id = _linked(db, "0000000a", "caseX", _tan("a"))

    with pytest.raises(VorgangsnummerNotFoundError):
        fetch_psn(db, client, sid)
    assert db.get_case(case_id).psn is None


def test_a_rejected_call_propagates(db, client, fake):
    fake.data_node = "5-2-000000000"  # our identity is not registered
    sid, _ = _linked(db, "0000000a", "caseX", _tan("a"))

    with pytest.raises(VstRejectedError, match="403"):
        fetch_psn(db, client, sid)


def test_a_pseudonym_that_cannot_be_stored_is_logged(db, client, fake, caplog):
    """Another case holds it already, so the database refuses it; the Vorgangsnummer is spent all the same."""
    _, holder_case = _linked(db, "0000000a", "caseX", _tan("a"))
    db.modify_case(holder_case, "psn", _psn_text(b"patient-1"))
    other, other_case = _linked(db, "0000000b", "caseY", _tan("b"))
    fake.pseudonyms[_tan("b")] = b"patient-1"

    with caplog.at_level(logging.INFO, logger="grzctl.vst.pseudonyms"), pytest.raises(Exception):  # noqa: B017
        fetch_psn(db, client, other)
    assert _psn_text(b"patient-1") in caplog.text
    assert db.get_case(other_case).psn is None


# --------------------------------------------------------------------------- #
# Replayed answers of the RKI test server
# --------------------------------------------------------------------------- #


class _Replay:
    """Answers every request with one recorded response body, HTTP 200."""

    def __init__(self, body: dict):
        self.body = json.dumps(body)

    def post(self, url, data=None, json=None, headers=None, **kwargs) -> requests.Response:
        response = requests.Response()
        response.status_code = 200
        response._content = self.body.encode("utf-8")
        response.headers["Content-Type"] = "application/json"
        return response


@pytest.mark.skipif(RECORDING is None, reason="no test_fixtures.vst section in the grzctl configuration")
@pytest.mark.parametrize(
    "answer", RECORDING["result_responses"] if RECORDING else [], ids=lambda answer: answer["vn"][:12]
)
def test_a_recorded_answer_of_the_test_server_is_stored(db, answer):
    """The VST's own signature passes the client's check, and the pseudonym lands on the case as sent."""
    assert RECORDING is not None
    submitter = base64.b64decode(RECORDING["result_request"]["SubmitterId"]).decode()
    vorgangsnummer = base64.b64decode(answer["vn"]).decode()
    sid, case_id = _linked(db, "0000000a", "caseX", vorgangsnummer, submitter=submitter)
    client = VstClient(
        "https://vst.invalid",
        mock_signer(RECORDING["telematik_id"]),
        session=_Replay(answer),  # type: ignore[arg-type]
    )

    assert fetch_psn(db, client, sid) == answer["psn"]
    assert db.get_case(case_id).psn == answer["psn"]


# --------------------------------------------------------------------------- #
# Live, against the RKI test server
# --------------------------------------------------------------------------- #

live = pytest.mark.vst_live


@pytest.fixture
def server() -> dict:
    """The ``test_fixtures.vst_server`` section; asked for with ``--vst-live``, so its absence is an error."""
    if SERVER is None:
        pytest.fail("--vst-live needs a test_fixtures.vst_server section in the grzctl configuration")
    return SERVER


def _report(server: dict, vorgangsnummer: str, clock_offset: datetime.timedelta) -> None:
    """Report *vorgangsnummer* to the test server as the Leistungserbringer does in Phase 0 (``migrate``)."""
    now = (datetime.datetime.now(datetime.UTC) + clock_offset).replace(microsecond=0)
    signer = mock_signer(server["le_telematik_id"], now=now)
    unsigned = MigrationRequestData(
        an=server["an"],
        kvnr=server["kvnr"],
        vn=vorgangsnummer,
        data_node_id=server["data_node_id"],
        submitter_id=server["submitter_id"],
        signature=b"",
    )
    signature = signer.sign(unsigned.signing_payload(), detached=True, signing_time=now)
    body = unsigned.model_copy(update={"signature": signature}).model_dump_json()
    token = base64.b64encode(signer.sign(b"genom", detached=True, signing_time=now)).decode("ascii")
    response = requests.post(
        server["base_url"].rstrip("/") + MIGRATE_PATH,
        data=body,
        headers={"Authorization": f"Custom {token}", "Content-Type": "application/json"},
        timeout=30,
    )
    assert response.status_code == requests.codes.ok, f"migrate answered HTTP {response.status_code}: {response.text}"


def _node_client(server: dict) -> VstClient:
    """A client signing as the data node, with its clock set to the test server's."""
    client = VstClient(server["base_url"], mock_signer(server["data_node_telematik_id"]))
    client.sync_clock()
    return client


@live
def test_fetch_psn_from_the_test_server(db, server):
    client = _node_client(server)
    vorgangsnummer = secrets.token_hex(32)
    _report(server, vorgangsnummer, client.clock_offset)
    sid, case_id = _linked(db, "0000000a", "caseX", vorgangsnummer, submitter=server["submitter_id"])

    psn = fetch_psn(db, client, sid)

    assert db.get_case(case_id).psn == psn
    assert len(base64.b64decode(psn)) == 32


@live
def test_a_vorgangsnummer_is_redeemed_once_at_the_test_server(db, server):
    client = _node_client(server)
    vorgangsnummer = secrets.token_hex(32)
    _report(server, vorgangsnummer, client.clock_offset)
    sid, _ = _linked(db, "0000000a", "caseX", vorgangsnummer, submitter=server["submitter_id"])
    fetch_psn(db, client, sid)

    with pytest.raises(VorgangsnummerNotFoundError):
        client.fetch_pseudonym(vorgangsnummer, server["submitter_id"])


@live
def test_an_unreported_vorgangsnummer_is_not_found_at_the_test_server(db, server):
    client = _node_client(server)
    sid, case_id = _linked(db, "0000000a", "caseX", secrets.token_hex(32), submitter=server["submitter_id"])

    with pytest.raises(VorgangsnummerNotFoundError):
        fetch_psn(db, client, sid)
    assert db.get_case(case_id).psn is None

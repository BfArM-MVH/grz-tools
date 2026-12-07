"""A stand-in for the RKI Vertrauensstelle, for tests that run without network or TI.

Not for production use: pass :meth:`FakeVst.post` where a ``requests.Session.post`` is expected.

It checks what the real VST checks on ``psn/api/v1/pseudonym/result`` (Anmelde-Token over
``genom``, payload signature, ``Custom`` scheme, ``signingTime`` within 10 s) and answers the way
the test server was observed to: a Vorgangsnummer is redeemed once, then 404.
"""

import base64
import datetime
import hashlib
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import platformdirs
import requests
import yaml
from asn1crypto import cms
from cryptography import x509
from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.asymmetric import ec
from grz_pydantic_models.vst import PseudonymRequestData

from .signing import telematik_id_of


class CmsVerificationError(ValueError):
    """A CMS signature does not verify."""


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise CmsVerificationError(message)


def verify_cms(der: bytes, content: bytes) -> tuple[str | None, datetime.datetime]:
    """Verify a CMS SignedData over *content* (detached or embedded).

    :returns: The signer's Telematik-ID and the ``signingTime``.
    :raises CmsVerificationError: if anything does not verify.
    """
    info = cms.ContentInfo.load(der)
    _require(info["content_type"].native == "signed_data", "not a SignedData")
    signed_data = info["content"]
    embedded = signed_data["encap_content_info"]["content"].native
    _require(embedded in (None, content), "embedded content differs")
    (signer_info,) = signed_data["signer_infos"]
    attrs = {a["type"].native: a["values"][0].native for a in signer_info["signed_attrs"]}
    _require(attrs["content_type"] == "data", "contentType is not data")
    _require(attrs["message_digest"] == hashlib.sha256(content).digest(), "messageDigest does not match")
    certificate = x509.load_der_x509_certificate(signed_data["certificates"][0].chosen.dump())
    # The signature covers the signed attributes DER-encoded as SET OF, not as the [0] they are stored as.
    to_verify = b"\x31" + signer_info["signed_attrs"].dump()[1:]
    public_key = certificate.public_key()
    if not isinstance(public_key, ec.EllipticCurvePublicKey):
        raise CmsVerificationError("the signing key is not an EC key")
    try:
        public_key.verify(signer_info["signature"].native, to_verify, ec.ECDSA(hashes.SHA256()))
    except InvalidSignature as e:
        raise CmsVerificationError("the signature does not verify") from e
    return telematik_id_of(certificate), attrs["signing_time"]


def _response(status: int, body: str, date: datetime.datetime) -> requests.Response:
    response = requests.Response()
    response.status_code = status
    response._content = body.encode("utf-8")
    response.headers["Date"] = date.strftime("%a, %d %b %Y %H:%M:%S GMT")
    response.headers["Content-Type"] = "application/json"
    return response


@dataclass
class FakeVst:
    """Pseudonyms by Vorgangsnummer, served once each.

    :param pseudonyms: ``{tan_g: psn bytes}`` the Leistungserbringer has reported.
    :param data_node: Telematik-ID allowed to retrieve.
    :param clock_offset: How far the fake's clock runs ahead of the local one.
    """

    pseudonyms: dict[str, bytes] = field(default_factory=dict)
    data_node: str = "5-2-424242424"
    clock_offset: datetime.timedelta = datetime.timedelta(0)
    received: list[PseudonymRequestData] = field(default_factory=list)
    redeemed: set[str] = field(default_factory=set)
    tamper: bool = False

    def now(self) -> datetime.datetime:
        return datetime.datetime.now(datetime.UTC) + self.clock_offset

    def post(self, url, data=None, json=None, headers=None, **kwargs) -> requests.Response:  # noqa: PLR0911
        now = self.now()
        authorization = (headers or {}).get("Authorization", "")
        if not authorization.startswith("Custom "):
            return _response(401, '{"detail":"Unauthorized"}', now)
        try:
            telematik_id, signing_time = verify_cms(base64.b64decode(authorization.removeprefix("Custom ")), b"genom")
        except ValueError:
            return _response(401, '{"detail":"Unauthorized"}', now)
        if abs((signing_time - now).total_seconds()) > 10:
            return _response(401, '{"detail":"Unauthorized"}', now)
        if telematik_id != self.data_node:
            return _response(403, '{"detail":"Sender is not registered"}', now)

        request = PseudonymRequestData.model_validate_json(data)
        self.received.append(request)
        try:
            verify_cms(request.signature, request.signing_payload())
        except CmsVerificationError:
            return _response(400, '{"detail":"Invalid signature"}', now)
        vn = request.vn.lower()
        if vn not in self.pseudonyms or vn in self.redeemed:
            return _response(404, '{"detail":"NotFound"}', now)
        self.redeemed.add(vn)

        psn = self.pseudonyms[vn]
        vn_wire = base64.b64encode(vn.encode()).decode()
        digest = hashlib.sha256(psn + b"_" + vn_wire.encode()).digest()
        if self.tamper:
            digest = bytes(32)
        body = (
            f'{{"psn":"{base64.b64encode(psn).decode()}","vn":"{vn_wire}",'
            f'"signature":"{base64.b64encode(digest).decode()}"}}'
        )
        return _response(200, body, now)


# --------------------------------------------------------------------------- #
# Test data from the grzctl configuration
# --------------------------------------------------------------------------- #

FIXTURE_CONFIG_ENV_VAR = "GRZCTL_TEST_CONFIG"


def fixture_config_path() -> Path:
    """The configuration file the test data is read from: ``$GRZCTL_TEST_CONFIG``, else the grzctl ``config.yaml``."""
    if path := os.environ.get(FIXTURE_CONFIG_ENV_VAR):
        return Path(path).expanduser()
    return Path(platformdirs.user_config_dir("grzctl")) / "config.yaml"


def _test_fixture(name: str) -> dict[str, Any] | None:
    """The ``test_fixtures.<name>`` section of the configuration file, or ``None`` if there is none."""
    path = fixture_config_path()
    if not path.is_file():
        return None
    with open(path) as fd:
        config = yaml.safe_load(fd) or {}
    return (config.get("test_fixtures") or {}).get(name)


def load_vst_recording() -> dict[str, Any] | None:
    """
    Read the exchange recorded with the RKI test server.

    It carries test Vorgangsnummern handed out by the RKI, so it is not in the repository but in the
    configuration of whoever runs the tests; see ``packages/grzctl/docs/test-fixtures.md``.
    Call it at import time: the grzctl tests point ``HOME`` at a temporary directory once they run.

    :returns: The ``test_fixtures.vst`` section, with the keys ``telematik_id``,
        ``migrate_request``, ``result_request`` and ``result_responses``, or ``None`` if there is none.
    """
    return _test_fixture("vst")


def load_vst_server() -> dict[str, Any] | None:
    """
    Read the identities for live tests against the RKI test server.

    Call it at import time, like :func:`load_vst_recording`.

    :returns: The ``test_fixtures.vst_server`` section, with the keys ``base_url``, ``le_telematik_id``,
        ``submitter_id``, ``data_node_telematik_id``, ``data_node_id``, ``kvnr`` and ``an``, or ``None``
        if there is none.
    """
    return _test_fixture("vst_server")

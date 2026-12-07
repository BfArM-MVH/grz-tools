"""HTTP client for the pseudonym retrieval of the RKI Vertrauensstelle (VST).

A data node (GRZ) fetches the pseudonym (``psn``) of a case by redeeming a Vorgangsnummer, the
``tanG`` of one of the case's submissions, at ``POST psn/api/v1/pseudonym/result``.

The VST hands a Vorgangsnummer's pseudonym out once: a repeated request answers
``404 {"detail": "NotFound"}``, and only the Leistungserbringer re-delivering the Vorgangsnummer
makes it retrievable again. So a pseudonym this client returns must be kept by the caller, even
when storing it fails, and :class:`VstResponseError` carries the response body for that reason.
"""

import base64
import datetime
import email.utils
import logging
from collections.abc import Callable
from dataclasses import dataclass

import requests
from grz_pydantic_models.vst import ErrorDetails, PseudonymRequestData, PseudonymResult
from pydantic import ValidationError

from .signing import Signer

log = logging.getLogger(__name__)

RESULT_PATH = "/psn/api/v1/pseudonym/result"
"""Path of the pseudonym retrieval, with the prefix the VST serves it under."""

ANMELDE_VALUE = b"genom"
"""The fixed value the Anmelde-Token signs."""


class VstError(Exception):
    """Base class of the errors of a VST call."""


class VstTransportError(VstError):
    """The VST could not be reached or did not answer. The Vorgangsnummer may or may not be consumed."""


class VstRejectedError(VstError):
    """The VST answered with an error status.

    :param status: HTTP status code.
    :param detail: The ``detail`` of the error body, or the raw body when it is not one.
    """

    def __init__(self, status: int, detail: str):
        self.status = status
        self.detail = detail
        super().__init__(f"VST answered HTTP {status}: {detail}")


class VorgangsnummerNotFoundError(VstRejectedError):
    """The VST knows no pseudonym for the Vorgangsnummer (HTTP 404).

    Either the Leistungserbringer has not reported it, or it was already redeemed. Only the
    Leistungserbringer can make it retrievable again, by reporting it once more.
    """


class VstResponseError(VstError):
    """The VST answered 200 with a body that cannot be trusted or used.

    The Vorgangsnummer is consumed at this point, so :attr:`body` holds the raw answer for a
    person to keep.

    :param message: What is wrong with the answer.
    :param body: The raw response body.
    """

    def __init__(self, message: str, body: str):
        self.body = body
        super().__init__(f"{message}; response body: {body}")


@dataclass(frozen=True)
class FetchedPseudonym:
    """A pseudonym the VST handed out for a Vorgangsnummer.

    :param psn: The pseudonym in its Base64 wire form, the form it is stored and shown in.
    :param vorgangsnummer: The Vorgangsnummer it was retrieved for, as 64 hexadecimal characters.
    :param result: The verified response.
    """

    psn: str
    vorgangsnummer: str
    result: PseudonymResult


def _utcnow() -> datetime.datetime:
    return datetime.datetime.now(datetime.UTC)


class VstClient:
    """Calls the VST as a data node.

    :param base_url: Scheme and host of the VST, e.g. ``https://vst-genom-test.rki.de``.
    :param signer: Makes the Anmelde-Token and the payload signature.
    :param result_path: Path of the pseudonym retrieval.
    :param timeout: Seconds to wait for an answer.
    :param verify: ``requests``' TLS verification: ``True``, ``False`` or a CA bundle path.
    :param session: HTTP session to use; one is created when absent.
    :param clock: Source of the local time, for tests.
    """

    def __init__(  # noqa: PLR0913
        self,
        base_url: str,
        signer: Signer,
        *,
        result_path: str = RESULT_PATH,
        timeout: float = 30.0,
        verify: bool | str = True,
        session: requests.Session | None = None,
        clock: Callable[[], datetime.datetime] = _utcnow,
    ):
        self._base_url = base_url.rstrip("/")
        self._signer = signer
        self._result_path = "/" + result_path.lstrip("/")
        self._timeout = timeout
        self._verify = verify
        self._session = session or requests.Session()
        self._clock = clock
        self.clock_offset = datetime.timedelta(0)
        """Server time minus local time, added to every ``signingTime``; see :meth:`sync_clock`."""

    @property
    def result_url(self) -> str:
        return self._base_url + self._result_path

    def _now(self) -> datetime.datetime:
        return (self._clock() + self.clock_offset).replace(microsecond=0)

    def sync_clock(self) -> datetime.timedelta:
        """Measure the VST's clock from the ``Date`` header of an unsigned request.

        The VST rejects a ``signingTime`` more than 10 s off its clock. The unsigned request is
        rejected (401) and consumes nothing.

        :returns: The measured offset, also stored in :attr:`clock_offset`.
        :raises VstTransportError: if the VST cannot be reached or sends no ``Date``.
        """
        before = self._clock()
        try:
            response = self._session.post(self.result_url, json={}, timeout=self._timeout, verify=self._verify)
        except requests.RequestException as e:
            raise VstTransportError(f"cannot reach the VST at {self.result_url}: {e}") from e
        after = self._clock()
        date = response.headers.get("Date")
        if not date:
            raise VstTransportError("the VST sent no Date header to synchronise the clock with")
        server = email.utils.parsedate_to_datetime(date)
        self.clock_offset = datetime.timedelta(
            seconds=round((server - (before + (after - before) / 2)).total_seconds())
        )
        log.info("VST clock offset: %+.0f s", self.clock_offset.total_seconds())
        return self.clock_offset

    def _authorization(self) -> str:
        token = self._signer.sign(ANMELDE_VALUE, detached=True, signing_time=self._now())
        # The scheme is case-sensitive at the VST: "custom" answers 401.
        return "Custom " + base64.b64encode(token).decode("ascii")

    def build_result_request(self, vorgangsnummer: str, submitter_id: str) -> PseudonymRequestData:
        """Build and sign the request body for *vorgangsnummer*.

        :param vorgangsnummer: The submission's ``tanG``, 64 hexadecimal characters.
        :param submitter_id: TID of the Leistungserbringer that reported the Vorgangsnummer.
        :returns: The signed request.
        """
        unsigned = PseudonymRequestData(vn=vorgangsnummer, submitter_id=submitter_id, signature=b"")
        signature = self._signer.sign(unsigned.signing_payload(), detached=True, signing_time=self._now())
        return unsigned.model_copy(update={"signature": signature})

    def fetch_pseudonym(self, vorgangsnummer: str, submitter_id: str) -> FetchedPseudonym:
        """Redeem *vorgangsnummer* for its pseudonym.

        A successful call consumes the Vorgangsnummer at the VST.

        :param vorgangsnummer: The submission's ``tanG``, 64 hexadecimal characters.
        :param submitter_id: TID of the Leistungserbringer that reported the Vorgangsnummer.
        :returns: The pseudonym, checked against the VST's signature and the Vorgangsnummer.
        :raises VorgangsnummerNotFoundError: on HTTP 404.
        :raises VstRejectedError: on any other error status.
        :raises VstTransportError: if no answer arrives.
        :raises VstResponseError: if a 200 answer is malformed, unsigned, mis-signed or for
            another Vorgangsnummer; the Vorgangsnummer is consumed then.
        """
        body = self.build_result_request(vorgangsnummer, submitter_id).model_dump_json()
        headers = {"Authorization": self._authorization(), "Content-Type": "application/json"}
        try:
            response = self._session.post(
                self.result_url, data=body, headers=headers, timeout=self._timeout, verify=self._verify
            )
        except requests.RequestException as e:
            raise VstTransportError(f"cannot reach the VST at {self.result_url}: {e}") from e

        if response.status_code != requests.codes.ok:
            detail = _error_detail(response)
            error = (
                VorgangsnummerNotFoundError if response.status_code == requests.codes.not_found else VstRejectedError
            )
            raise error(response.status_code, detail)
        return _check_result(response.text, vorgangsnummer)


def _error_detail(response: requests.Response) -> str:
    try:
        return ErrorDetails.model_validate_json(response.content).detail
    except ValidationError:
        return response.text.strip() or response.reason or "(empty body)"


def _check_result(text: str, vorgangsnummer: str) -> FetchedPseudonym:
    try:
        result = PseudonymResult.model_validate_json(text)
    except ValidationError as e:
        raise VstResponseError(f"the VST's answer is not a PseudonymResult: {e}", text) from e
    if result.psn is None:
        raise VstResponseError("the VST's answer carries no psn", text)
    if not result.verify_signature():
        raise VstResponseError("the VST's answer does not match its signature", text)
    try:
        answered_for = result.vorgangsnummer
    except ValueError as e:
        raise VstResponseError(str(e), text) from e
    if answered_for is None or answered_for.lower() != vorgangsnummer.lower():
        raise VstResponseError(f"the VST answered for Vorgangsnummer {answered_for}, not {vorgangsnummer}", text)
    return FetchedPseudonym(
        psn=result.model_dump(mode="json")["psn"],
        vorgangsnummer=answered_for.lower(),
        result=result,
    )

# Test fixtures in the grzctl configuration

Some tests need data that must not be in the repository, such as exchanges recorded with the RKI test server, which carry Vorgangsnummern handed out by the RKI.
They read it from the `test_fixtures` section of a grzctl configuration file.
Without that section the tests are skipped; everything else still runs.
No grzctl command reads `test_fixtures`.

## Where the tests look

1. The file named by the environment variable `GRZCTL_TEST_CONFIG`, if it is set.
   tox passes this variable through to the tests.
2. Otherwise `config.yaml` in the grzctl configuration directory, `~/.config/grzctl/config.yaml` on Linux.

The file can be the full grzctl configuration with `test_fixtures` added, or a file holding only `test_fixtures`.

## `test_fixtures.vst`

One exchange with the RKI Vertrauensstelle (VST) test server: an LE reports a Vorgangsnummer with `migrate`, then a data node fetches its pseudonym with `result`.
The tests check the models and the signature verification against it.

```yaml
test_fixtures:
  vst:
    telematik_id: <Telematik-ID>
    migrate_request:
      AN: <Base64>
      KVNR: <Base64>
      VN: <Base64>
      DataNodeId: <Base64>
      SubmitterId: <Base64>
      Signature: <Base64>
    result_request:
      VN: <Base64>
      SubmitterId: <Base64>
      Signature: <Base64>
    result_responses:
      - psn: <Base64>
        vn: <Base64>
        signature: <Base64>
```

The tests that use it:

- `packages/grzctl/tests/test_vst_recorded_models.py`: reads and re-serialises the bodies with the models of grz-pydantic-models and verifies the server's signatures on the responses.
- `packages/grzctl/tests/test_vst.py`: `test_verifier_accepts_the_signature_the_test_server_accepted` checks the CMS signature of `result_request` and that it names `telematik_id`.

### Sources

Two RKI documents define the values:

- The interface description, `RKI_VST_Genom_Schnittstellenbeschreibung_v_1.0.pdf`, from the RKI's [Schnittstellenbeschreibung](https://www.rki.de/DE/Institut/Organisation/Abteilungen/ZV/VIG/Schnittstellenbeschreibung.html) page.
  It defines the bodies (chapter 6), the signatures (chapters 5 and 7) and the KVNR test range (section 8.2).
- The test handout, „Handout zum Test der Implementierung der Datenlieferung und Pseudonym-Abfrage", which the RKI hands out with access to the test server.
  It lists the Telematik-IDs and participant IDs (TIDs) the test server accepts.

The example bodies in chapter 6 of the interface description cannot be used: they carry the Vorgangsnummer as raw bytes instead of hexadecimal text, and participant IDs that the test server does not accept.
The bodies must come from a real exchange with the test server.

### Filling it in

Every body is the JSON exactly as it went over the wire: the field names of the interface and the Base64 values, unchanged.
Do not decode or reformat them; the signatures cover the exact values.

| Key                                 | Content                                                                                     | Source |
| ----------------------------------- | ------------------------------------------------------------------------------------------- | ------ |
| `telematik_id`                      | The Telematik-ID that signed `result_request`.                                              | Handout, „Telematik-ID für KDK/GRZ" |
| `migrate_request`                   | A `migrate` body the test server answered with HTTP 200.                                    | Interface description, section 6.2 |
| `migrate_request.AN`                | A made-up Arbeitsnummer that names no real case.                                            | Handout, „Testdaten" |
| `migrate_request.KVNR`              | A KVNR from the test range.                                                                 | Interface description, section 8.2 |
| `migrate_request.VN`                | A self-generated Vorgangsnummer, 64 hexadecimal characters, encoded as Base64 of that text. | Handout, „Selbstständige Tests" |
| `migrate_request.DataNodeId`        | The data node TID of the test server.                                                       | Handout, „Teilnehmer-ID für KDK/GRZ" |
| `migrate_request.SubmitterId`       | The LE TID of the test server.                                                              | Handout, „Teilnehmer-ID für LE in Phase 0" |
| `migrate_request.Signature`         | CMS signature with the LE's Telematik-ID.                                                   | Handout, „Telematik-ID für LE in Phase 0" |
| `result_request`                    | The `result` body that fetched the pseudonym of that Vorgangsnummer.                        | Interface description, section 6.4 |
| `result_request.VN`, `.SubmitterId` | The same values as in `migrate_request`.                                                    |        |
| `result_request.Signature`          | CMS signature with the data node's Telematik-ID, the one in `telematik_id`.                 | Handout, „Telematik-ID für KDK/GRZ" |
| `result_responses`                  | The bodies of one or more HTTP 200 answers to `result` requests, as received.               | Interface description, section 6.4 |

### Recording an exchange

This procedure ran successfully against the test server on 2026-11-02.

1. Have the RKI whitelist the IP address the requests leave from, as the handout describes.
   Behind a proxy, that is the proxy's outgoing address.
2. Make two signing identities, one per Telematik-ID: „LE in Phase 0" and „KDK/GRZ" from the handout.
   Without TI access, each is an EC key (brainpoolP256r1) with a self-signed certificate carrying the Admission extension (OID `1.3.36.8.3.3`) with the Telematik-ID as its `registrationNumber`; see chapter 3 of the interface description.
   `grzctl.vst.mock_signer(telematik_id)` makes such an identity.
3. Generate a Vorgangsnummer: 32 random bytes as 64 hexadecimal characters.
4. As the LE, `POST /psngen/api/v1/pseudonym/migrate` with the `migrate_request` body.
   The test server answers HTTP 200 with an empty body.
5. As the data node, `POST /psn/api/v1/pseudonym/result` with the `result_request` body for the same Vorgangsnummer and LE TID.
   The test server answers HTTP 200 with the body to keep in `result_responses`.
6. Copy the three bodies into the configuration as sent and received.

Each request carries two signatures, both detached CMS (PKCS#7) with the signing certificate embedded and the signed attributes content type, signing time and message digest:

- The header `Authorization: Custom <Base64 of a CMS over the ASCII text genom>`.
  The scheme is case-sensitive: `custom`, as the interface description writes it, answers 401.
- The `Signature` field of the body, a CMS over the other fields' plain values joined by `_` in wire order, with the Vorgangsnummer as its hexadecimal text.
  `signing_payload()` of the request models in `grz_pydantic_models.vst` builds that text.

The test server rejects a signing time more than 10 s away from its clock.
Its clock can be read from the `Date` header of any answer, for example the 401 to an unsigned request.

The paths carry the prefixes of the OpenAPI documents (`psngen/`, `psn/`), not the bare `api/v1/...` of the interface description's prose.

A Vorgangsnummer yields its pseudonym once; a second `result` request answers 404.
Sending the same `migrate` request again makes it retrievable once more, so further responses for `result_responses` can be recorded with the same or new Vorgangsnummern.

## `test_fixtures.vst_server`

The identities for live tests against the RKI test server.
With this section, the tests report a fresh Vorgangsnummer as a Leistungserbringer (`migrate`) and fetch its pseudonym as a data node through `fetch_psn`, as in [Recording an exchange](#recording-an-exchange).
They sign with self-signed identities, which only the test server accepts.
Each run redeems a few self-generated Vorgangsnummern there.

The test server answers only whitelisted IP addresses, so these tests are marked `vst_live` and skipped unless pytest is given `--vst-live`:

```bash
pytest packages/grzctl/tests/test_vst_pseudonyms.py --vst-live
tox -e 3.13 -- --vst-live
```

With `--vst-live` but without this section, the tests fail instead of being skipped.

```yaml
test_fixtures:
  vst_server:
    base_url: <https://host of the test server>
    le_telematik_id: <Telematik-ID>
    submitter_id: "<LE TID>"
    data_node_telematik_id: <Telematik-ID>
    data_node_id: <data node TID>
    kvnr: <KVNR>
    an: <Arbeitsnummer>
```

Quote `submitter_id`: it consists of digits, and YAML would read it as a number otherwise.
The values are plain text, not Base64.

| Key                      | Content                                                                 | Source |
| ------------------------ | ----------------------------------------------------------------------- | ------ |
| `base_url`               | Scheme and host of the test server.                                     | Handout, „Testserver der Vertrauensstelle" |
| `le_telematik_id`        | Telematik-ID of the Leistungserbringer that reports the Vorgangsnummer. | Handout, „Telematik-ID für LE in Phase 0" |
| `submitter_id`           | TID of that Leistungserbringer.                                         | Handout, „Teilnehmer-ID für LE in Phase 0" |
| `data_node_telematik_id` | Telematik-ID of the data node that fetches the pseudonym.               | Handout, „Telematik-ID für KDK/GRZ" |
| `data_node_id`           | TID of that data node.                                                  | Handout, „Teilnehmer-ID für KDK/GRZ" |
| `kvnr`                   | A KVNR from the test range.                                             | Interface description, section 8.2 |
| `an`                     | A made-up Arbeitsnummer that names no real case.                        | Handout, „Testdaten" |

The tests that use it, in `packages/grzctl/tests/test_vst_pseudonyms.py`:

- `test_fetch_psn_from_the_test_server`: the pseudonym is fetched and stored on the case.
- `test_a_vorgangsnummer_is_redeemed_once_at_the_test_server`: a second request for the same Vorgangsnummer answers 404.
- `test_an_unreported_vorgangsnummer_is_not_found_at_the_test_server`: a Vorgangsnummer nobody reported answers 404, and nothing is stored.

`test_a_recorded_answer_of_the_test_server_is_stored` in the same file needs `test_fixtures.vst` instead: it replays the recorded answers through `fetch_psn` without network access.

## Running the live tests, step by step

The live tests call the real RKI test server.
Most of the work is getting there: the server answers only IP addresses the RKI has whitelisted.
Go through the steps in order; each one has a check, so a failure shows up where it happens.

### 1. Find the address your requests leave from

Run this on the host that will run the tests:

```bash
curl -s https://api.ipify.org; echo
```

If your site sends outgoing traffic through a proxy, ask for that proxy and check what address it leaves from:

```bash
curl -s -x http://<proxy-host>:<port> https://api.ipify.org; echo
```

Use the proxy's IP address if its name does not resolve on your host (`getent hosts <proxy-host>` prints nothing).
The address the RKI sees is the one this command prints, not the address of your host.

### 2. Have that address whitelisted

Send the address from step 1 to the RKI Vertrauensstelle, as the test handout describes, and wait for their confirmation.
Then check that the test server answers:

```bash
curl -sv -o /dev/null --max-time 10 https://vst-genom-test.rki.de/ 2>&1 | grep -E "Trying|Connected|CONNECT|HTTP/|refused|timed out"
```

Any HTTP status from the server means you are through; `403 Forbidden` on `/` is normal, since `/` is no API path.
`Connection refused` means the address is not whitelisted (yet).
Through a proxy, set the proxy variables of step 3 first; the output then also shows `200 Connection established` from the proxy.

### 3. Set the proxy variables, if you use a proxy

```bash
export HTTPS_PROXY=http://<proxy-host>:<port>
export https_proxy=$HTTPS_PROXY
```

Set both spellings: tools differ in which one they read.
tox passes both to the tests.
Look out for proxy settings that a shell profile or a conda environment sets on its own (`env | grep -i proxy`): a proxy valid on another host fails with `Failed to resolve`.

### 4. Write the configuration

Add `test_fixtures.vst_server` to the grzctl configuration, `~/.config/grzctl/config.yaml`, or to a separate file named by `GRZCTL_TEST_CONFIG`; see [`test_fixtures.vst_server`](#test_fixturesvst_server) for the keys and where the handout lists their values.
A filled-in section looks like this, with the handout's values in place of the placeholders:

```yaml
test_fixtures:
  vst_server:
    base_url: "https://vst-genom-test.rki.de"
    le_telematik_id: "<handout: Telematik-ID für LE in Phase 0>"
    submitter_id: "<handout: Teilnehmer-ID für LE in Phase 0>"
    data_node_telematik_id: "<handout: Telematik-ID für KDK/GRZ>"
    data_node_id: "<handout: Teilnehmer-ID für KDK/GRZ>"
    kvnr: "<a KVNR from the test range, interface description 8.2>"
    an: "<a made-up Arbeitsnummer>"
```

Add `test_fixtures.vst` as well if you have a recorded exchange; the live tests do not need it.

### 5. Run the tests

From the root of the repository, in the shell where the variables of step 3 are set:

```bash
tox -e 3.13 -- --vst-live
```

Each live test runs once per database backend.
Look for these lines in the result, or add `-rs` to list skipped tests with their reason:

```text
test_fetch_psn_from_the_test_server PASSED
test_a_vorgangsnummer_is_redeemed_once_at_the_test_server PASSED
test_an_unreported_vorgangsnummer_is_not_found_at_the_test_server PASSED
```

To run only the live tests, faster and with readable output:

```bash
tox -e 3.13 -- packages/grzctl/tests/test_vst_pseudonyms.py -m vst_live --vst-live -n0 -v
```

### When it fails

| Message                                                   | Cause                                                                            | Fix |
| --------------------------------------------------------- | -------------------------------------------------------------------------------- | --- |
| `skipped: calls the RKI VST test server; pass --vst-live` | The option is missing.                                                           | Add `--vst-live` after `--`. |
| `--vst-live needs a test_fixtures.vst_server section`     | The configuration has no such section, or the tests read another file.           | Check step 4, and `GRZCTL_TEST_CONFIG`. |
| `Connection refused`                                      | The RKI does not accept the address the requests leave from.                     | Steps 1 and 2; with a proxy, check that the variables of step 3 are set. |
| `ProxyError ... Failed to resolve '<name>'`               | A proxy variable names a host that does not resolve here.                        | Use the proxy's IP address, step 3. |
| `timed out`                                               | No route out: a firewall, or a proxy is needed.                                  | Step 1; ask your network administrators. |
| HTTP 401                                                  | The VST rejects the signature, most often for the clock: it allows 10 s of skew. | The tests synchronise with the server's clock; check that the host clock is not far off. |
| HTTP 403 `Sender is not registered`                       | The Telematik-ID or TID is not one the test server knows.                        | Compare step 4 with the handout. |
| `migrate answered HTTP 400`                               | The server rejected the reported data.                                           | Check `kvnr` (test range) and the TIDs against the handout. |

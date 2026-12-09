import hashlib
import json
import os
import re
import secrets
import shutil
import subprocess
import tarfile
import tempfile
import time
from pathlib import Path

import pytest
import requests
import yaml
from grz_pydantic_models.submission.metadata import FileType, GrzSubmissionMetadata, SubmissionType

PROJECT_ROOT = Path(__file__).parent.parent.parent.parent
DOCKER_COMPOSE_FILE = str(PROJECT_ROOT / "packages/grz-watchdog/tests/docker-compose.test.yaml")

CONTAINER_RUNTIME = "podman"  # or "docker"
CONTAINER_COMPOSE_CMD = ["podman-compose"]  # or ["docker", "compose"]
GRZ_WATCHDOG_CONTAINER_NAME = "grz-watchdog-test-runner"
GRZ_WATCHDOG_SERVICE_NAME = "grz-watchdog"
GRZ_SUBMITTER_SERVICE_NAME = "grz-submitter"
GRZ_SUBMITTER_CONTAINER_NAME = "grz-submitter-test-runner"
S3_SERVICE_NAME = "s3"

SUBMITTER_ID = "123456789"
INBOX = "test1"
BUCKET_INBOX = "test1"
BUCKET_CONSENTED = "consented"
BUCKET_NONCONSENTED = "nonconsented"
BUCKET_INTERROGATION = "interrogation"

# grzctl reads these config values from the environment instead of from its config file.
# Selects every submission for detailed QC.
FORCE_QC_ENV = {"GRZ_DETAILED_QC__TARGET_PERCENTAGE": "100"}
# The mock API answers an unknown path with 404, so the Prüfbericht is rejected at once.
REJECTING_PRUEFBERICHT_API_ENV = {"GRZ_PRUEFBERICHT__API_BASE_URL": "https://bfarm-mock-api:5000/missing"}
# The directory `detailed_qc.local_storage` of the grzctl config
QC_LOCAL_STORAGE = "/workdir/results/detailed_qc"

PIXI_RUN_PREFIX = [
    "pixi",
    "run",
    "--manifest-path",
    "/workspace/packages/grz-watchdog/pixi.toml",
    "--",
]

SNAKEMAKE_BASE_CMD = [
    *PIXI_RUN_PREFIX,
    "snakemake",
    "--workflow-profile",
    "/grz-watchdog/workflow/profiles/test",
    "--snakefile",
    "/grz-watchdog/workflow/Snakefile",
    "--directory",
    "/workdir",
    "--verbose",
]


@pytest.fixture(scope="session")
def project_root() -> Path:
    """Returns the grz-tools root directory."""
    return Path(__file__).parent.parent.parent.parent


@pytest.fixture(scope="session")
def test_data_dir(tmpdir_factory, version: str = "0.2.2"):
    """
    Downloads (with caching) and extracts all test data into a single session directory.
    Each dataset is placed in its own named subdirectory.
    """
    cache_dir = Path(__file__).parent / ".test_cache" / version
    cache_dir.mkdir(parents=True, exist_ok=True)

    session_data_dir = tmpdir_factory.mktemp("test_data_session")

    for what in ("panel", "references", "wgs", "wgs_lr"):
        cached_tarball_path = cache_dir / f"{what}.tgz"

        if not cached_tarball_path.exists():
            print(f"Downloading test data to {cached_tarball_path}…")
            url = f"https://github.com/twrightsman/grz-mini-test-data/releases/download/version/{version}/{what}.tgz"
            with requests.get(url, stream=True) as r:
                r.raise_for_status()
                with open(cached_tarball_path, "wb") as f:
                    for chunk in r.iter_content(chunk_size=8192):
                        f.write(chunk)
        else:
            print(f"Using cached test data from {cached_tarball_path}…")

        extract_dir = session_data_dir / what
        with tarfile.open(cached_tarball_path, "r:gz") as tar:
            tar.extractall(path=extract_dir, filter="data")

    return session_data_dir


@pytest.fixture(scope="session")
def setup_mc_alias(test_environment):
    """Sets up the S3 client alias in both containers and creates the buckets."""
    # the S3 server takes requests a few seconds after its start
    deadline = time.time() + 120
    while True:
        try:
            for service in {GRZ_WATCHDOG_SERVICE_NAME, GRZ_SUBMITTER_SERVICE_NAME}:
                run_in_container(
                    *PIXI_RUN_PREFIX,
                    "mc",
                    "alias",
                    "set",
                    "adm",
                    "http://s3:8333",
                    "minioadmin",
                    "minioadmin",
                    service=service,
                )
            for bucket in [BUCKET_INBOX, BUCKET_CONSENTED, BUCKET_NONCONSENTED, BUCKET_INTERROGATION]:
                run_in_container(*PIXI_RUN_PREFIX, "mc", "mb", "--ignore-existing", f"adm/{bucket}")
            break
        except subprocess.CalledProcessError as e:
            if time.time() > deadline:
                pytest.fail(f"Failed to set up the S3 client alias and the buckets. Error: {e.stderr}", pytrace=False)
            time.sleep(2)


@pytest.fixture(scope="session")
def test_environment(test_data_dir: Path, mock_api_certificates, s3_identities):
    """Starts/stops container environment."""
    try:
        print("Starting TEST container environment in detached mode…")
        subprocess.run(
            [*CONTAINER_COMPOSE_CMD, "-f", DOCKER_COMPOSE_FILE, "up", "--detach", "--build"],
            check=True,
            capture_output=True,
        )

        wait_for_services_ready(
            DOCKER_COMPOSE_FILE,
            services_to_check=[S3_SERVICE_NAME, GRZ_WATCHDOG_SERVICE_NAME, GRZ_SUBMITTER_SERVICE_NAME],
        )

        host_reference_path = test_data_dir / "references" / "references"
        host_wgs_data_path = test_data_dir / "wgs"

        container_data_root = "/workdir/test_data/grz-mini-test-data"
        container_reference_dest = f"{container_data_root}/references"
        container_wgs_dest = f"{container_data_root}/submissions/wgs"

        run_in_container("mkdir", "-p", str(Path(container_reference_dest).parent))
        run_in_container("mkdir", "-p", str(Path(container_wgs_dest).parent))

        subprocess.run(
            [
                CONTAINER_RUNTIME,
                "cp",
                str(host_reference_path),
                f"{GRZ_WATCHDOG_CONTAINER_NAME}:{container_reference_dest}",
            ],
            check=True,
        )
        subprocess.run(
            [CONTAINER_RUNTIME, "cp", str(host_wgs_data_path), f"{GRZ_WATCHDOG_CONTAINER_NAME}:{container_wgs_dest}"],
            check=True,
        )

        print("All services are up and ready for testing.")

        yield
    finally:
        print("Stopping TEST container environment…")
        subprocess.run([*CONTAINER_COMPOSE_CMD, "-f", DOCKER_COMPOSE_FILE, "down", "--volumes"], check=True)


@pytest.fixture(scope="function", autouse=True)
def container_test_env(test_environment, setup_mc_alias, request):
    test_path = Path(request.node.path)
    if "test_qc_strategy.py" in str(test_path):
        yield
        return
    try:
        print("Cleaning container state before test…")
        buckets_to_clean = [BUCKET_INBOX, BUCKET_CONSENTED, BUCKET_NONCONSENTED, BUCKET_INTERROGATION]
        for bucket in buckets_to_clean:
            run_in_container(*PIXI_RUN_PREFIX, "mc", "rm", "--recursive", "--force", f"adm/{bucket}")
            run_in_container(*PIXI_RUN_PREFIX, "mc", "mb", "--ignore-existing", f"adm/{bucket}")
        run_in_container(*PIXI_RUN_PREFIX, "rm", "-rf", "/workdir/results", "/workdir/.snakemake", "/tmp/*")
        run_in_container(*PIXI_RUN_PREFIX, "mkdir", "-p", "/workdir/results")

        grzctl_config_path_in_container = "/workdir/config/configs/grzctl.yaml"
        # grz-cli refuses to upload to an inbox without a version.json
        run_in_container(*PIXI_RUN_PREFIX, "grzctl", "--config", grzctl_config_path_in_container, "inbox", "push-version")

        print("Initializing a fresh database for the test...")
        try:
            run_in_container(
                *PIXI_RUN_PREFIX,
                "grzctl",
                "--config",
                grzctl_config_path_in_container,
                "db",
                "init",
            )
            print("Database initialization command completed successfully.")
        except subprocess.CalledProcessError as e:
            is_just_a_warning = "SyntaxWarning: invalid escape sequence" in e.stderr
            if e.returncode == 0 and is_just_a_warning:
                print(f"Database initialization succeeded with acceptable warnings:\n{e.stderr}")
            else:
                pytest.fail(
                    f"Failed to initialize the database for the test. Error: {e.stderr}",
                    pytrace=False,
                )

    except Exception as e:
        pytest.fail(f"Failed during pre-test cleanup: {e}")
    yield

    try:
        print("Cleaning container state after test…")
        buckets_to_clean = [BUCKET_INBOX, BUCKET_CONSENTED, BUCKET_NONCONSENTED, BUCKET_INTERROGATION]
        for bucket in buckets_to_clean:
            run_in_container(*PIXI_RUN_PREFIX, "mc", "rm", "--recursive", "--force", f"adm/{bucket}")
            run_in_container(*PIXI_RUN_PREFIX, "mc", "mb", "--ignore-existing", f"adm/{bucket}")
        run_in_container(*PIXI_RUN_PREFIX, "rm", "-rf", "/workdir/results", "/workdir/.snakemake", "/tmp/*")
    except Exception as e:
        pytest.warning(pytest.PytestWarning(f"Failed during post-test cleanup: {e}"))


@pytest.fixture(scope="session")
def mock_api_certificates(project_root: Path):
    """
    Generates self-signed certificates for the mock API service if they don't exist or expire within a day.
    """
    cert_dir = project_root / "packages/grz-watchdog/tests/generated"
    key_file = cert_dir / "key.pem"
    cert_file = cert_dir / "cert.pem"

    if key_file.exists() and cert_file.exists():
        still_valid = subprocess.run(
            ["openssl", "x509", "-checkend", "86400", "-noout", "-in", str(cert_file)], capture_output=True
        )
        if still_valid.returncode == 0:
            print("Mock API certificates already exist. Skipping generation.")
            return

    print(f"Generating Mock API certificates in {cert_dir}…")
    os.makedirs(cert_dir, exist_ok=True)

    try:
        subprocess.run(
            [
                "openssl",
                "req",
                "-x509",
                "-newkey",
                "rsa:4096",
                "-keyout",
                str(key_file),
                "-out",
                str(cert_file),
                "-sha256",
                "-days",
                "365",
                "-nodes",
                "-subj",
                "/CN=bfarm-mock-api",
                "-addext",
                "subjectAltName = DNS:bfarm-mock-api",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        print("Certificates generated successfully.")
    except (subprocess.CalledProcessError, FileNotFoundError) as e:
        pytest.fail(f"Failed to generate self-signed certificates with openssl.\nError: {e.stderr}", pytrace=False)


@pytest.fixture(scope="session")
def s3_identities(project_root: Path):
    """
    Generates the identities of the S3 server and the S3 credentials of the submitter, if they don't exist.
    So the repository holds no credentials for the submitter: grz-cli reads them from the environment.
    The admin keeps the credentials of the grzctl test config.
    """
    generated_dir = project_root / "packages/grz-watchdog/tests/generated"
    identities_file = generated_dir / "s3.json"
    submitter_env_file = generated_dir / "submitter.env"

    if identities_file.exists() and submitter_env_file.exists():
        print("S3 identities already exist. Skipping generation.")
        return

    print(f"Generating S3 identities in {generated_dir}…")
    os.makedirs(generated_dir, exist_ok=True)

    with open(project_root / "packages/grz-watchdog/config/configs/grzctl.yaml") as f:
        admin = yaml.safe_load(f)["archives"]["consented"]["s3"]
    submitter = {"accessKey": secrets.token_hex(10), "secretKey": secrets.token_hex(20)}
    identities = [
        {
            "name": "admin",
            "credentials": [{"accessKey": admin["access_key"], "secretKey": admin["secret"]}],
            "actions": ["Admin", "Read", "Write", "List", "Tagging"],
        },
        {
            "name": "submitter",
            "credentials": [submitter],
            # the submitter may only use the inbox
            "actions": [f"{action}:{BUCKET_INBOX}" for action in ("Read", "Write", "List")],
        },
    ]
    identities_file.write_text(json.dumps({"identities": identities}, indent=2))
    submitter_env_file.write_text(
        f"GRZ_S3__ACCESS_KEY={submitter['accessKey']}\nGRZ_S3__SECRET={submitter['secretKey']}\n"
    )


def run_in_container(
    *args: str, service: str = GRZ_WATCHDOG_SERVICE_NAME, env: dict | None = None
) -> subprocess.CompletedProcess:
    """Helper to execute a command inside the container via the compose service name."""
    env_args = []
    if env:
        for key, value in env.items():
            env_args.extend(["-e", f"{key}={value}"])

    command = [*CONTAINER_COMPOSE_CMD, "-f", DOCKER_COMPOSE_FILE, "exec", "-T", *env_args, service, *args]
    return subprocess.run(command, capture_output=True, text=True, check=True)


# workaround for missing "--wait" in podman: https://github.com/containers/podman-compose/issues/710
def wait_for_services_ready(docker_compose_file: str, services_to_check: list[str], timeout: int = 120):
    """
    Polls `podman-compose ps` until all specified services are in a 'running' state.
    """
    print(f"Waiting for services to become fully running: {services_to_check}")
    start_time = time.time()
    not_ready_yet = set(services_to_check)

    while time.time() - start_time < timeout:
        try:
            ps_result = subprocess.run(
                [*CONTAINER_COMPOSE_CMD, "-f", docker_compose_file, "ps", "--format", "json"],
                check=True,
                capture_output=True,
                text=True,
            )
            services_status = json.loads(ps_result.stdout)

            for service_state in services_status:
                service_name = service_state.get("Labels", {}).get("com.docker.compose.service")

                if service_name in not_ready_yet and service_state.get("State") == "running":
                    print(f"Service '{service_name}' is running.")
                    not_ready_yet.remove(service_name)

            if not not_ready_yet:
                print("All specified services are up and running.")
                return

            time.sleep(2)
        except (subprocess.CalledProcessError, json.JSONDecodeError, KeyError) as e:
            print(f"Waiting for services… (Encountered temporary error: {e})")
            time.sleep(2)

    pytest.fail(f"The following services did not become ready within the {timeout}s timeout: {list(not_ready_yet)}")


class BaseTest:
    """A base class for tests, containing reusable helper methods."""

    def _submit_data(self, local_data_path: Path):
        """Helper to submit a specific test dataset."""
        local_data_path = Path(local_data_path)
        container_data_path = f"/tmp/{local_data_path.name}"
        print(f"Submitting Data from {local_data_path.name}…")

        subprocess.run(
            [CONTAINER_RUNTIME, "cp", str(local_data_path), f"{GRZ_SUBMITTER_CONTAINER_NAME}:{container_data_path}"],
            check=True,
        )
        run_in_container(
            *PIXI_RUN_PREFIX,
            "grz-cli",
            "submit",
            "--submission-dir",
            container_data_path,
            "--config-file",
            "/workdir/config/grz-cli.config.yaml",
            service=GRZ_SUBMITTER_SERVICE_NAME,
        )

    def _corrupt_fastq(self, submission_dir: Path, submission_id: str):
        """Corrupt the first (encrypted) FASTQ file of a submitted submission in the inbox."""
        metadata_path = Path(submission_dir) / "metadata" / "metadata.json"
        with open(metadata_path) as f:
            metadata = GrzSubmissionMetadata(**json.load(f))

        file_to_corrupt_meta = None
        for donor in metadata.donors:
            for lab_datum in donor.lab_data:
                if lab_datum.sequence_data:
                    for file_meta in lab_datum.sequence_data.files:
                        if file_meta.file_type == FileType.fastq:
                            file_to_corrupt_meta = file_meta
                            break
                    if file_to_corrupt_meta:
                        break
            if file_to_corrupt_meta:
                break

        assert file_to_corrupt_meta is not None, "Could not find a FASTQ file to corrupt in the metadata."

        encrypted_file_key = f"files/{file_to_corrupt_meta.encrypted_file_path()}"

        s3_path_to_corrupt = f"adm/{BUCKET_INBOX}/{submission_id}/{encrypted_file_key}"
        container_temp_path = f"/tmp/{Path(encrypted_file_key).name}"

        run_in_container(*PIXI_RUN_PREFIX, "mc", "cp", s3_path_to_corrupt, container_temp_path)
        corruption_command = f"printf '\\1' | dd of={container_temp_path} bs=1 count=1 conv=notrunc"
        run_in_container("sh", "-c", corruption_command)
        run_in_container(*PIXI_RUN_PREFIX, "mc", "cp", container_temp_path, s3_path_to_corrupt)

    def _handle_watchdog_failure(self, e: subprocess.CalledProcessError):
        """Dump logs from a failed grz-watchdog run."""
        print(e.stderr)

        log_line_pattern = re.compile(r"^\s*log:\s*(.*?)\s*\(check log", re.MULTILINE)
        log_path_groups = log_line_pattern.findall(e.stderr)

        failed_logs = []
        for group in log_path_groups:
            paths = [path.strip() for path in group.split(",")]
            failed_logs.extend(paths)

        if not failed_logs:
            print("Could not automatically identify any specific log files for failed rules in Snakemake's stderr.")
            return

        print(f"Found {len(failed_logs)} log file(s) for failed rules: {', '.join(failed_logs)}")
        for log_path in failed_logs:
            try:
                full_path = f"/workdir/{log_path}"
                log_content = run_in_container("cat", full_path)
                print(f"\n--- CONTENTS OF FAILED RULE LOG: {log_path} ---")
                print(log_content.stdout)
            except subprocess.CalledProcessError as log_e:
                print(f"Could not retrieve {log_path}:\n{log_e.stderr}")

    def _build_snakemake_cmd(
        self, target: str, cores: int = 1, extra: list[str] | None = None, config_overrides: dict | None = None
    ) -> list[str]:
        extra = extra or []
        cmd = [*SNAKEMAKE_BASE_CMD, target, "--cores", str(cores), "--nocolor", "--force-use-threads", *extra]
        if config_overrides:
            with tempfile.NamedTemporaryFile(mode="w", delete=False, suffix=".yaml") as tmp:
                yaml.dump(config_overrides, tmp)
                local_temp_path = tmp.name
            hex = hashlib.sha256(str(config_overrides).encode()).hexdigest()
            container_temp_path = f"/tmp/{hex}.yaml"

            try:
                subprocess.run(
                    [CONTAINER_RUNTIME, "cp", local_temp_path, f"{GRZ_WATCHDOG_CONTAINER_NAME}:{container_temp_path}"],
                    check=True,
                    capture_output=True,
                )
            finally:
                os.remove(local_temp_path)

            cmd.extend(["--configfile", container_temp_path])
        return cmd

    def _run_watchdog(
        self,
        target: str,
        cores: int = 1,
        config_overrides: dict | None = None,
        extra: list[str] | None = None,
        env: dict | None = None,
    ) -> subprocess.CompletedProcess | None:
        """Run grz-watchdog and handle failures."""
        print(f"Running grz-watchdog for target: {target}…")
        cmd = self._build_snakemake_cmd(target, cores=cores, config_overrides=config_overrides, extra=extra)
        try:
            result = run_in_container(*cmd, env=env)
            return result
        except subprocess.CalledProcessError as e:
            self._handle_watchdog_failure(e)
            pytest.fail("grz-watchdog failed. See dumped log contents above for details.", pytrace=False)

    def _run_watchdog_expect_fail(
        self,
        target: str,
        cores: int = 1,
        config_overrides: dict | None = None,
        extra: list[str] | None = None,
        env: dict | None = None,
    ):
        """Run grz-watchdog and assert that it fails."""
        print(f"Running grz-watchdog for target: {target} (expecting failure)…")
        cmd = self._build_snakemake_cmd(target, cores=cores, config_overrides=config_overrides, extra=extra)
        with pytest.raises(subprocess.CalledProcessError) as excinfo:
            run_in_container(*cmd, env=env)

        self._handle_watchdog_failure(excinfo.value)
        return excinfo.value

    def start_background_process(self, command: list[str], env: dict | None = None) -> subprocess.Popen:
        """Starts a background process inside the container."""
        env_args = []
        for key, value in (env or {}).items():
            env_args.extend(["-e", f"{key}={value}"])
        full_command = [
            *CONTAINER_COMPOSE_CMD,
            "-f",
            DOCKER_COMPOSE_FILE,
            "exec",
            "-T",
            *env_args,
            GRZ_WATCHDOG_SERVICE_NAME,
            *command,
        ]
        process = subprocess.Popen(
            full_command,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
            universal_newlines=True,
        )
        return process

    def stop_background_process(self, process: subprocess.Popen, timeout: int = 10, force: bool = False):
        """
        Stops a running background process. By default, sends a SIGINT.
        If force=True, it sends SIGINT followed by SIGKILL	.
        """
        print(f"Stopping background process (PID {process.pid}). Forceful: {force}")

        if process.poll() is not None:
            print("Background process was already stopped.")
            return

        try:
            run_in_container("pkill", "-SIGINT", "-f", "snakemake")

            if not force:
                process.wait(timeout=timeout)
                print("Snakemake process terminated gracefully.")
            else:
                try:
                    process.wait(timeout=2)
                    print("Snakemake process terminated quickly after SIGINT.")
                except subprocess.TimeoutExpired:
                    print("Snakemake did not exit after SIGINT. Sending SIGKILL to force interruption.")
                    run_in_container("pkill", "-SIGKILL", "-f", "snakemake")
                    process.wait(timeout=timeout)
                    print("Snakemake process killed.")

        except subprocess.TimeoutExpired:
            print(f"Process did not terminate within {timeout}s, killing.")
            process.kill()
            process.wait()
        except subprocess.CalledProcessError as e:
            print(f"Could not send signal to snakemake process, it might have already exited. Error: {e.stderr}")
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                print("Process still running after pkill failed, killing.")
                process.kill()
                process.wait()

    def _verify_db_state(self, submission_id: str, expected_state: str):
        """Verifies the final state of a submission in the database."""
        print(f"Verifying database state for {submission_id}…")
        result = run_in_container(
            *PIXI_RUN_PREFIX, "grzctl", "--config", "/config/configs/grzctl.yaml", "db", "list", "--json"
        )
        submissions = json.loads(result.stdout)
        target = next((s for s in submissions if s.get("id") == submission_id), None)

        assert target is not None, f"Submission '{submission_id}' not found in the database."
        final_state = target.get("latest_state", {}).get("state") or ""
        assert final_state.casefold() == expected_state.casefold(), (
            f"Submission state was not '{expected_state}'. Actual state: '{final_state}'"
        )
        print(f"OK: Database state is '{final_state}'.")

    def _verify_inbox_cleaned(self, submission_id: str):
        """Verifies that the S3 inbox was cleaned correctly."""
        print(f"Verifying inbox state for {submission_id}…")

        result = run_in_container(
            *PIXI_RUN_PREFIX,
            f"mc ls --recursive adm/{BUCKET_INBOX}/{submission_id}",
            service=GRZ_WATCHDOG_SERVICE_NAME,
        )

        files = {line.split()[-1] for line in result.stdout.strip().split("\n")}
        expected_files = {"cleaned", "metadata/metadata.json"}

        assert files == expected_files, f"Inbox was not cleaned correctly. Found: {files}"
        print("OK: Inbox has been cleaned correctly.")

    def _verify_inbox_kept(self, submission_id: str):
        """Verifies that the S3 inbox still holds the files of a submission."""
        print(f"Verifying inbox state for {submission_id}…")
        result = run_in_container(*PIXI_RUN_PREFIX, "mc", "ls", f"adm/{BUCKET_INBOX}/{submission_id}")
        assert any("files/" in line for line in result.stdout.strip().splitlines()), (
            f"Inbox no longer holds the files. Found: {result.stdout}"
        )
        print("OK: Inbox still holds the files.")

    def _verify_archived(self, submission_id: str, bucket: str):
        """Verifies that a submission was correctly archived to the target bucket."""
        print(f"Verifying archive state for {submission_id} in bucket {bucket}...")
        archive_path = f"adm/{bucket}/{submission_id}"
        result = run_in_container(*PIXI_RUN_PREFIX, f"mc ls {archive_path}", service=GRZ_WATCHDOG_SERVICE_NAME)

        assert "metadata/" in result.stdout, "Archived submission missing metadata directory: " + result.stdout
        assert "files/" in result.stdout, "Archived submission missing files directory: " + result.stdout
        print(f"OK: Submission correctly archived in {bucket}.")

    def _verify_qc_results_populated(self, submission_id: str):
        """Verifies that detailed QC results were populated for a submission."""
        print(f"Verifying QC results for {submission_id} in database…")
        db_path = "/workdir/results/submissions.sqlite"
        query = f"SELECT COUNT(*) FROM detailed_qc_results WHERE submission_id='{submission_id}';"
        # the pixi environment has no sqlite3 command
        count_results = f'import sqlite3; print(sqlite3.connect("{db_path}").execute("{query}").fetchone()[0])'

        try:
            result = run_in_container(*PIXI_RUN_PREFIX, "python", "-c", count_results)
            count = int(result.stdout.strip())
            assert count > 0, f"No detailed QC results found in the database for submission '{submission_id}'."
            print(f"OK: Found {count} detailed QC result entries.")
        except (subprocess.CalledProcessError, ValueError, AssertionError) as e:
            pytest.fail(f"Failed to verify QC results for {submission_id}. Error: {e}")


def _create_variant_submission(base_dir: Path, variant_name_suffix: str, tmp_path: Path, initial: bool = False):
    """Create a modified submission with a different tanG.

    :param initial: Make it an initial submission instead of a test one, as only those take part in detailed QC.
    """
    base_dir, _tmp_dir = Path(base_dir), Path(tmp_path)
    variant_dir = tmp_path / f"{base_dir.name}_{variant_name_suffix}"
    if variant_dir.exists():
        shutil.rmtree(variant_dir)
    shutil.copytree(base_dir, variant_dir)

    metadata_path = variant_dir / "metadata" / "metadata.json"
    with open(metadata_path) as f:
        metadata = GrzSubmissionMetadata(**json.load(f))

    original_tang = metadata.submission.tan_g
    new_tang = hashlib.sha256(f"{original_tang}{variant_name_suffix}".encode()).hexdigest()
    metadata.submission.tan_g = new_tang
    if initial:
        metadata.submission.submission_type = SubmissionType.initial

    with open(metadata_path, "w") as f:
        f.write(metadata.model_dump_json(by_alias=True))

    submission_id = metadata.submission_id

    return variant_dir, submission_id

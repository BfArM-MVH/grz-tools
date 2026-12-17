import csv
import importlib.resources
import json
from datetime import UTC, date, datetime, time, timedelta
from operator import itemgetter
from pathlib import Path
from textwrap import dedent
from types import SimpleNamespace

import grzctl.cli
import pytest
import sqlalchemy
from click.testing import CliRunner
from grz_db.models.submission import Submission
from grz_pydantic_models.submission.metadata import GrzSubmissionMetadata, SubmissionType
from grz_pydantic_models_testing.example_metadata import grzctl as grzctl_metadata
from grzctl.commands.report import date_to_quarter_year
from grzctl.models.config import GrzctlConfig

TEST_METADATA_PATH = importlib.resources.files(grzctl_metadata).joinpath("metadata.json")


def test_quarter_determination():
    """Test that quarter determination works as expected."""
    dates = [
        ((1, 2025), date.fromisoformat("2025-01-01")),
        ((1, 2025), date.fromisoformat("2025-02-01")),
        ((1, 2025), date.fromisoformat("2025-03-01")),
        ((2, 2025), date.fromisoformat("2025-04-01")),
        ((2, 2025), date.fromisoformat("2025-05-01")),
        ((2, 2025), date.fromisoformat("2025-06-01")),
        ((3, 2025), date.fromisoformat("2025-07-01")),
        ((3, 2025), date.fromisoformat("2025-08-01")),
        ((3, 2025), date.fromisoformat("2025-09-01")),
        ((4, 2025), date.fromisoformat("2025-10-01")),
        ((4, 2025), date.fromisoformat("2025-11-01")),
        ((4, 2025), date.fromisoformat("2025-12-01")),
    ]
    for (expected_quarter, expected_year), check_date in dates:
        quarter, year = date_to_quarter_year(check_date)
        assert quarter == expected_quarter
        assert year == expected_year


def test_quarterly_empty(migrated_database_config_path: Path, tmp_path: Path):
    """Quarterly reports should work on an empty database."""
    env = {
        "GRZ_IDENTIFIERS__GRZ": "GRZX00000",
    }

    runner = CliRunner(env=env)
    cli = grzctl.cli.build_cli()

    with runner.isolated_filesystem(temp_dir=tmp_path) as report_tmp_dir:
        result_report = runner.invoke(
            cli,
            ["--config", migrated_database_config_path, "report", "quarterly", "--year", "2025", "--quarter", "3"],
            catch_exceptions=False,
        )
        assert result_report.exit_code == 0, result_report.output

    assert (Path(report_tmp_dir) / "1-Gesamtübersicht_GRZX00000_3_2025.tsv").exists()
    assert (Path(report_tmp_dir) / "2-Infos_zu_Datensätzen_GRZX00000_3_2025.tsv").exists()
    assert (Path(report_tmp_dir) / "3-Detailprüfung_GRZX00000_3_2025.tsv").exists()


@pytest.fixture
def quarterly_report_dir(migrated_database_config_path: Path, tmp_path: Path) -> Path:
    """Seed three submissions and generate the Q3 2025 quarterly report.

    Seeds: an initial submission whose basic QC passes; a second submitter's
    submission whose basic QC passes but detailed QC fails (with a populated QC
    report); and a correction submission for the first submitter that revokes the
    index patient's consent, alongside a deletion change request against the
    original submission.

    Returns the directory containing the three generated TSV files.
    """
    env = {
        "GRZ_IDENTIFIERS__GRZ": "GRZX00000",
    }

    runner = CliRunner(env=env)
    cli = grzctl.cli.build_cli()

    # add and populate first submission to database
    s1_metadata_raw = json.loads(TEST_METADATA_PATH.read_text())
    s1_metadata = GrzSubmissionMetadata.model_validate(s1_metadata_raw)
    s1_metadata_raw["submission"]["submissionType"] = "initial"
    result_add1 = runner.invoke(
        cli, ["--config", migrated_database_config_path, "db", "submission", "add", s1_metadata.submission_id]
    )
    assert result_add1.exit_code == 0, result_add1.output
    s1_metadata_path = tmp_path / "submission1.metadata.json"
    with open(s1_metadata_path, mode="w", encoding="utf-8") as s1_metadata_file:
        json.dump(s1_metadata_raw, s1_metadata_file)
    result_populate1 = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "populate",
            "--no-confirm",
            "--submission-date",
            "2025-09-15",
            s1_metadata.submission_id,
            str(s1_metadata_path),
        ],
    )
    assert result_populate1.exit_code == 0, result_populate1.output
    result_modify1 = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "modify",
            s1_metadata.submission_id,
            "basic_qc_passed",
            "yes",
        ],
    )
    assert result_modify1.exit_code == 0, result_modify1.output

    # add a single test submission from another submitter that fails detailed QC
    s2_metadata_raw = json.loads(TEST_METADATA_PATH.read_text())
    s2_metadata_raw["submission"]["submitterId"] = "987654321"
    s2_metadata_raw["submission"]["genomicStudyType"] = "single"
    s2_metadata_raw["submission"]["tanG"] = "d92f44b998916af883c7d4df8a94f06a9f3bf66e3e1c94753a5c310043b2cb24"
    del s2_metadata_raw["donors"][-1]
    s2_metadata_raw["donors"][0]["researchConsents"][0]["scope"] = None
    s2_metadata_raw["donors"][0]["researchConsents"][0]["noScopeJustification"] = "patient refuses to sign consent"
    s2_metadata = GrzSubmissionMetadata.model_validate(s2_metadata_raw)
    result_add2 = runner.invoke(
        cli, ["--config", migrated_database_config_path, "db", "submission", "add", s2_metadata.submission_id]
    )
    assert result_add2.exit_code == 0, result_add2.output
    s2_metadata_path = tmp_path / "submission2.metadata.json"
    with open(s2_metadata_path, mode="w", encoding="utf-8") as s2_metadata_file:
        json.dump(s2_metadata_raw, s2_metadata_file)
    result_populate2 = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "populate",
            "--no-confirm",
            "--submission-date",
            "2025-09-15",
            s2_metadata.submission_id,
            str(s2_metadata_path),
        ],
    )
    assert result_populate2.exit_code == 0, result_populate2.output
    result_modify2 = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "modify",
            s2_metadata.submission_id,
            "basic_qc_passed",
            "yes",
        ],
    )
    assert result_modify2.exit_code == 0, result_modify2.output
    result_modify2_2 = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "modify",
            s2_metadata.submission_id,
            "detailed_qc_passed",
            "no",
        ],
    )
    assert result_modify2_2.exit_code == 0, result_modify2_2.output
    report_csv_path = tmp_path / "submission2.report.csv"
    with open(report_csv_path, "w") as report_csv_file:
        report_csv_file.write(
            dedent("""\
            sampleId,donorPseudonym,labDataName,libraryType,sequenceSubtype,genomicStudySubtype,qualityControlStatus,meanDepthOfCoverage,meanDepthOfCoverageProvided,meanDepthOfCoverageRequired,meanDepthOfCoverageDeviation,meanDepthOfCoverageQCStatus,percentBasesAboveQualityThreshold,qualityThreshold,percentBasesAboveQualityThresholdProvided,percentBasesAboveQualityThresholdRequired,percentBasesAboveQualityThresholdDeviation,percentBasesAboveQualityThresholdQCStatus,targetedRegionsAboveMinCoverage,minCoverage,targetedRegionsAboveMinCoverageProvided,targetedRegionsAboveMinCoverageRequired,targetedRegionsAboveMinCoverageDeviation,targetedRegionsAboveMinCoverageQCStatus
            index0_germline0,index,Blood DNA normal,wes,germline,tumor+germline,PASS,45,50.0,30.0,-10,TOO LOW,90.65953529937444,30,88.0,85,3.022199203834591,PASS,1.0,20,1.0,0.8,0.0,PASS
            index0_somatic0,index,Blood DNA tumor,wes,somatic,tumor+germline,FAIL,49.84,50.0,30.0,-0.3199999999999932,PASS,90.65953529937444,30,88.0,85,3.022199203834591,PASS,1.0,20,1.0,0.8,0.0,PASS
            """)
        )
    result_qc_populate2 = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "populate-qc",
            s2_metadata.submission_id,
            str(report_csv_path),
            "--no-confirm",
            "--qc-workflow-version",
            "v1.0.0",
        ],
    )
    assert result_qc_populate2.exit_code == 0, result_qc_populate2.output

    # add correction submission that revokes consent of index patient in first submission, and add deletion change request for original submission
    s3_metadata_raw = json.loads(TEST_METADATA_PATH.read_text())
    s3_metadata_raw["submission"]["submissionType"] = "correction"
    s3_metadata_raw["submission"]["tanG"] = "e8bd8d543a8590d9baf7302dad693ecd77fe12a8760f92ce7be4dddb15681788"
    s3_metadata_raw["donors"][0]["researchConsents"][0]["scope"]["provision"]["provision"] = []
    s3_metadata = GrzSubmissionMetadata.model_validate(s3_metadata_raw)
    result_add3 = runner.invoke(
        cli, ["--config", migrated_database_config_path, "db", "submission", "add", s3_metadata.submission_id]
    )
    assert result_add3.exit_code == 0, result_add3.output
    s3_metadata_path = tmp_path / "submission3.metadata.json"
    with open(s3_metadata_path, mode="w", encoding="utf-8") as s3_metadata_file:
        json.dump(s3_metadata_raw, s3_metadata_file)
    result_populate3 = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "populate",
            "--no-confirm",
            "--submission-date",
            "2025-09-16",
            s3_metadata.submission_id,
            str(s3_metadata_path),
        ],
    )
    assert result_populate3.exit_code == 0, result_populate3.output
    result_modify3 = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "modify",
            s3_metadata.submission_id,
            "basic_qc_passed",
            "yes",
        ],
    )
    assert result_modify3.exit_code == 0, result_modify3.output
    result_change1 = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "change-request",
            s1_metadata.submission_id,
            "delete",
            "--data",
            json.dumps(
                {
                    "requester_name": "Test Requester",
                    "requester_email": "requester@example.com",
                    "requested_at": "2025-09-01",
                    "request_email_content": "Please delete this submission.",
                }
            ),
        ],
    )
    assert result_change1.exit_code == 0, result_change1.output

    # generate quarterly report
    with runner.isolated_filesystem(temp_dir=tmp_path) as report_tmp_dir:
        result_report = runner.invoke(
            cli,
            ["--config", migrated_database_config_path, "report", "quarterly", "--year", "2025", "--quarter", "3"],
            catch_exceptions=False,
        )
        assert result_report.exit_code == 0, result_report.output

    return Path(report_tmp_dir)


def test_quarterly_overview(quarterly_report_dir: Path):
    """The overview TSV should have one row per submitter with aggregate counts."""
    overview_output_path = quarterly_report_dir / "1-Gesamtübersicht_GRZX00000_3_2025.tsv"
    assert overview_output_path.exists()
    with open(overview_output_path, newline="", encoding="utf-8") as overview_file:
        overview_reader = csv.reader(overview_file, delimiter="\t")
        # ignore the header, sort by submitter ID
        rows = sorted(list(overview_reader)[1:], key=itemgetter(3))
    assert rows[0] == [
        "GRZK00007",
        "3",
        "2025",
        "260914050",
        "0",
        "0",
        "2",
        "0",
        "2",
        "0",
        "0",
        "0",
        "1",
        "0",
        "0",
        "1",
    ]
    assert rows[1] == [
        "GRZK00007",
        "3",
        "2025",
        "987654321",
        "1",
        "1",
        "1",
        "1",
        "0",
        "0",
        "1",
        "0",
        "0",
        "0",
        "0",
        "0",
    ]


def test_quarterly_dataset(quarterly_report_dir: Path):
    """The dataset TSV should have one row per submission with per-submission metadata."""
    dataset_output_path = quarterly_report_dir / "2-Infos_zu_Datensätzen_GRZX00000_3_2025.tsv"
    assert dataset_output_path.exists()
    with open(dataset_output_path, newline="", encoding="utf-8") as dataset_file:
        dataset_reader = csv.reader(dataset_file, delimiter="\t")
        rows = sorted(list(dataset_reader)[1:], key=itemgetter(3, 4))
    assert rows[0] == [
        "GRZK00007",
        "3",
        "2025",
        "260914050",
        "correction",
        "GKV",
        "oncological",
        "dna",
        "wes",
        "yes",
        "yes",
        "no",
        "NA",
        "not_performed",
        "duo",
        "tumor+germline",
        "index",
        "germline;somatic",
    ]
    assert rows[1] == [
        "GRZK00007",
        "3",
        "2025",
        "260914050",
        "initial",
        "GKV",
        "oncological",
        "dna",
        "wes",
        "yes",
        "yes",
        "yes",
        "NA",
        "not_performed",
        "duo",
        "tumor+germline",
        "index",
        "germline;somatic",
    ]
    assert rows[2] == [
        "GRZK00007",
        "3",
        "2025",
        "987654321",
        "test",
        "GKV",
        "oncological",
        "dna",
        "wes",
        "yes",
        "yes",
        "no",
        "patient refuses to sign consent",
        "no",
        "single",
        "tumor+germline",
        "index",
        "germline;somatic",
    ]


def test_quarterly_qc(quarterly_report_dir: Path):
    """The QC TSV should have one row per lab datum that failed detailed QC."""
    qc_output_path = quarterly_report_dir / "3-Detailprüfung_GRZX00000_3_2025.tsv"
    assert qc_output_path.exists()
    with open(qc_output_path, newline="", encoding="utf-8") as qc_file:
        qc_reader = csv.reader(qc_file, delimiter="\t")
        # sort by sequence subtype
        rows = sorted(list(qc_reader)[1:], key=itemgetter(11))
        # one failed submission with two lab datum
        assert len(rows) == 2

    assert rows[0][:13] == [
        "GRZK00007",
        "3",
        "2025",
        "987654321",
        "2025-09-15",
        "test",
        "oncological",
        "single",
        "tumor+germline",
        "index",
        "dna",
        "germline",
        "wes",
    ]

    # listed because a metric is below its threshold, not because of a deviation
    for row in rows:
        assert row[24] == "no"
        assert row[25] == "no"


def test_quarterly_migrated_database(migrated_database_config_path: Path, tmp_path: Path):
    """Quarterly reports should work on databases migrated from prior schema without backpopulating metadata."""
    # add some minimal test data
    config = GrzctlConfig.from_path(migrated_database_config_path)
    tan_g = "a2b6c3d9e8f7123456789abcdef0123456789abcdef0123456789abcdef01234"
    local_case_id = "CASE12345"
    submission_date = date(year=2025, month=9, day=14)
    submitter_id = "123456789"
    submission_id = f"{submitter_id}_{submission_date.isoformat()}_d0f805c5"
    engine = sqlalchemy.create_engine(config.db.database_url)
    with engine.connect() as connection:
        connection.execute(
            sqlalchemy.insert(Submission),
            {
                "tan_g": tan_g,
                "local_case_id": local_case_id,
                "id": submission_id,
                "submission_uploaded_date": submission_date,
                "submission_type": "initial",
                "submitter_id": submitter_id,
                "data_node_id": "GRZXYZ123",
            },
        )
        connection.commit()

    env = {
        "GRZ_IDENTIFIERS__GRZ": "GRZX00000",
    }

    runner = CliRunner(env=env)
    cli = grzctl.cli.build_cli()

    with runner.isolated_filesystem(temp_dir=tmp_path) as report_tmp_dir:
        result_report = runner.invoke(
            cli,
            ["--config", migrated_database_config_path, "report", "quarterly", "--year", "2025", "--quarter", "3"],
        )
        assert result_report.exit_code == 0, result_report.output

    overview_output_path = Path(report_tmp_dir) / "1-Gesamtübersicht_GRZX00000_3_2025.tsv"
    assert overview_output_path.exists()
    with open(overview_output_path, newline="", encoding="utf-8") as overview_file:
        overview_reader = csv.reader(overview_file, delimiter="\t")
        # header + single submitter
        assert len(list(overview_reader)) == 2

    dataset_output_path = Path(report_tmp_dir) / "2-Infos_zu_Datensätzen_GRZX00000_3_2025.tsv"
    assert dataset_output_path.exists()
    with open(dataset_output_path, newline="", encoding="utf-8") as dataset_file:
        dataset_reader = csv.reader(dataset_file, delimiter="\t")
        # header + single submission
        assert len(list(dataset_reader)) == 2

    qc_output_path = Path(report_tmp_dir) / "3-Detailprüfung_GRZX00000_3_2025.tsv"
    assert qc_output_path.exists()
    with open(qc_output_path, newline="", encoding="utf-8") as qc_file:
        qc_reader = csv.reader(qc_file, delimiter="\t")
        # header + no detailed QC failures
        assert len(list(qc_reader)) == 1


def test_quarterly_qc_includes_passing_submission_with_deviation(migrated_database_config_path: Path, tmp_path: Path):
    """A submission that passes detailed QC but deviates by more than 10% from the
    provided values on a metric must still appear in the quarterly QC report,
    without being counted as a failed QC (BfArM section B).
    """
    env = {
        "GRZ_IDENTIFIERS__GRZ": "GRZX00000",
    }

    runner = CliRunner(env=env)
    cli = grzctl.cli.build_cli()

    metadata_raw = json.loads(TEST_METADATA_PATH.read_text())
    metadata = GrzSubmissionMetadata.model_validate(metadata_raw)
    result_add = runner.invoke(
        cli, ["--config", migrated_database_config_path, "db", "submission", "add", metadata.submission_id]
    )
    assert result_add.exit_code == 0, result_add.output
    metadata_path = tmp_path / "submission.metadata.json"
    with open(metadata_path, mode="w", encoding="utf-8") as metadata_file:
        json.dump(metadata_raw, metadata_file)
    result_populate = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "populate",
            "--no-confirm",
            "--submission-date",
            "2025-09-15",
            metadata.submission_id,
            str(metadata_path),
        ],
    )
    assert result_populate.exit_code == 0, result_populate.output
    for field, value in (("basic_qc_passed", "yes"), ("detailed_qc_passed", "yes")):
        result_modify = runner.invoke(
            cli,
            [
                "--config",
                migrated_database_config_path,
                "db",
                "submission",
                "modify",
                metadata.submission_id,
                field,
                value,
            ],
        )
        assert result_modify.exit_code == 0, result_modify.output

    # detailed QC passed, but the computed germline depth deviates -42% from the provided value
    report_csv_path = tmp_path / "submission.report.csv"
    with open(report_csv_path, "w") as report_csv_file:
        report_csv_file.write(
            dedent("""\
            sampleId,donorPseudonym,labDataName,libraryType,sequenceSubtype,genomicStudySubtype,qualityControlStatus,meanDepthOfCoverage,meanDepthOfCoverageProvided,meanDepthOfCoverageRequired,meanDepthOfCoverageDeviation,meanDepthOfCoverageQCStatus,percentBasesAboveQualityThreshold,qualityThreshold,percentBasesAboveQualityThresholdProvided,percentBasesAboveQualityThresholdRequired,percentBasesAboveQualityThresholdDeviation,percentBasesAboveQualityThresholdQCStatus,targetedRegionsAboveMinCoverage,minCoverage,targetedRegionsAboveMinCoverageProvided,targetedRegionsAboveMinCoverageRequired,targetedRegionsAboveMinCoverageDeviation,targetedRegionsAboveMinCoverageQCStatus
            index0_germline0,index,Blut DNA normal,wes,germline,tumor+germline,PASS,35.0,60.0,30.0,-42.0,DEVIATION,90.65953529937444,30,88.0,85,3.022199203834591,PASS,1.0,20,1.0,0.8,0.0,PASS
            index0_somatic0,index,Blut DNA Tumor,wes,somatic,tumor+germline,PASS,110.0,112.0,100.0,-1.8,PASS,90.65953529937444,30,88.0,85,3.022199203834591,PASS,1.0,100,1.0,0.8,0.0,PASS
            """)
        )
    result_qc_populate = runner.invoke(
        cli,
        [
            "--config",
            migrated_database_config_path,
            "db",
            "submission",
            "populate-qc",
            metadata.submission_id,
            str(report_csv_path),
            "--no-confirm",
            "--qc-workflow-version",
            "v4.0.0",
        ],
    )
    assert result_qc_populate.exit_code == 0, result_qc_populate.output

    with runner.isolated_filesystem(temp_dir=tmp_path) as report_tmp_dir:
        result_report = runner.invoke(
            cli,
            ["--config", migrated_database_config_path, "report", "quarterly", "--year", "2025", "--quarter", "3"],
            catch_exceptions=False,
        )
        assert result_report.exit_code == 0, result_report.output

    # the submission appears in the QC report despite having passed detailed QC
    qc_output_path = Path(report_tmp_dir) / "3-Detailprüfung_GRZX00000_3_2025.tsv"
    with open(qc_output_path, newline="", encoding="utf-8") as qc_file:
        qc_reader = csv.reader(qc_file, delimiter="\t")
        # sort by sequence subtype: germline before somatic
        rows = sorted(list(qc_reader)[1:], key=itemgetter(11))
    assert len(rows) == 2
    germline_row, somatic_row = rows
    # the deviating metric is reported as not passed, with its deviation
    assert germline_row[18] == "no"
    assert float(germline_row[19]) == pytest.approx(-42.0)
    assert somatic_row[18] == "yes"

    # detailed QC passed throughout, so the deviation is the only reason the case is listed,
    # and only the deviating lab datum is flagged
    assert germline_row[24] == "yes"
    assert germline_row[25] == "yes"
    assert somatic_row[24] == "yes"
    assert somatic_row[25] == "no"

    # ...but it is not counted as a failed QC in the overview
    overview_output_path = Path(report_tmp_dir) / "1-Gesamtübersicht_GRZX00000_3_2025.tsv"
    with open(overview_output_path, newline="", encoding="utf-8") as overview_file:
        overview_rows = list(csv.reader(overview_file, delimiter="\t"))[1:]
    assert len(overview_rows) == 1
    assert overview_rows[0][10] == "0"  # number_of_failed_qcs


@pytest.mark.parametrize(
    ("submission_type", "basic_qc_passed", "state", "cases"),
    [
        # archived or reported, either is enough; ``grzctl process`` records Processed instead of Archived
        ("initial", "yes", "Archived", 1),
        ("initial", "yes", "Processed", 1),
        ("initial", "yes", "Reported", 1),
        ("initial", "yes", "Validated", 0),
        # an unset QC flag counts only once archived
        ("initial", None, "Archived", 1),
        ("initial", None, "Reported", 0),
        # neither state makes up for a failed basic QC or another submission type
        ("initial", "no", "Archived", 0),
        ("initial", "no", "Reported", 0),
        ("followup", "yes", "Archived", 0),
        ("test", "yes", "Archived", 0),
    ],
)
def test_monitoring_case_criteria(
    migrated_database_config_path: Path,
    tmp_path: Path,
    submission_type: str,
    basic_qc_passed: str | None,
    state: str,
    cases: int,
):
    """A case is a real initial submission that passed basic QC and was archived or reported."""
    runner = CliRunner()
    cli = grzctl.cli.build_cli()
    common = ["--config", str(migrated_database_config_path)]

    metadata_raw = json.loads(TEST_METADATA_PATH.read_text())
    metadata_raw["submission"]["submissionType"] = submission_type
    submission_id = GrzSubmissionMetadata.model_validate(metadata_raw).submission_id
    metadata_path = tmp_path / "metadata.json"
    metadata_path.write_text(json.dumps(metadata_raw))
    submission = ["db", "submission"]
    today = datetime.now(UTC).date().isoformat()
    for args in (
        ["add", submission_id],
        ["populate", "--no-confirm", "--submission-date", today, submission_id, str(metadata_path)],
        *([["modify", submission_id, "basic_qc_passed", basic_qc_passed]] if basic_qc_passed else []),
        ["update", submission_id, state],
    ):
        result = runner.invoke(cli, [*common, *submission, *args])
        assert result.exit_code == 0, result.output

    result = runner.invoke(cli, [*common, "report", "monitoring"], catch_exceptions=False)
    assert result.exit_code == 0, result.output
    assert sum(row["cases"] for row in json.loads(result.stdout)[1]["rows"]) == cases


def test_monitoring(migrated_database_config_path: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """The monitoring report counts cases per LE and sends them to the intake."""
    runner = CliRunner()
    cli = grzctl.cli.build_cli()
    common = ["--config", str(migrated_database_config_path)]
    # grzctl compares the UTC timestamps of the database with month ends in UTC
    today = datetime.now(UTC).date()
    last_month = today.replace(day=1) - timedelta(days=1)

    metadata_raw = json.loads(TEST_METADATA_PATH.read_text())
    metadata_raw["submission"]["submissionType"] = "initial"
    metadata = GrzSubmissionMetadata.model_validate(metadata_raw)
    # a second initial submission of the same case that failed basic QC: reported, but no case
    rejected_raw = json.loads(json.dumps(metadata_raw))
    rejected_raw["submission"]["tanG"] = "f" * 64
    rejected_id = GrzSubmissionMetadata.model_validate(rejected_raw).submission_id
    # a follow-up of the case that passed QC, archived and reported: data of the case, but no further case
    followup_raw = json.loads(json.dumps(metadata_raw))
    followup_raw["submission"].update(submissionType="followup", tanG="e" * 64)
    followup_id = GrzSubmissionMetadata.model_validate(followup_raw).submission_id
    submission_id = metadata.submission_id
    assert len({rejected_id, followup_id, submission_id}) == 3
    # the follow-up went through ``grzctl process``, which records Processed instead of Archived
    for name, raw, sid, qc, archived in (
        ("metadata", metadata_raw, submission_id, "yes", "Archived"),
        ("rejected", rejected_raw, rejected_id, "no", None),
        ("followup", followup_raw, followup_id, "yes", "Processed"),
    ):
        metadata_path = tmp_path / f"{name}.json"
        metadata_path.write_text(json.dumps(raw))
        for args in (
            ["db", "submission", "add", sid],
            [
                "db",
                "submission",
                "populate",
                "--no-confirm",
                "--submission-date",
                today.isoformat(),
                sid,
                str(metadata_path),
            ],
            ["db", "submission", "modify", sid, "basic_qc_passed", qc],
            *([["db", "submission", "update", sid, archived]] if archived else []),
            ["db", "submission", "update", sid, "Reported"],
        ):
            result = runner.invoke(cli, [*common, *args])
            assert result.exit_code == 0, result.output

    # upload timing as ``grzctl download`` records it: the ~1 MB submission in 1 s, the rejected one in 4 s
    finished = datetime.now(UTC).replace(microsecond=0)
    for sid, seconds in ((submission_id, 1), (rejected_id, 4)):
        for key, value in (
            ("upload_started_at", (finished - timedelta(seconds=seconds)).isoformat()),
            ("upload_finished_at", finished.isoformat()),
            ("upload_resumed", "no"),
        ):
            result = runner.invoke(cli, [*common, "db", "submission", "modify", sid, key, value])
            assert result.exit_code == 0, result.output

    # without a URL the report is printed: the month before and the running month, so that a month
    # keeps collecting what is recorded late; the configured LE without submissions gets a zero row
    result = runner.invoke(cli, [*common, "report", "monitoring"], catch_exceptions=False)
    assert result.exit_code == 0, result.output
    [before, payload] = json.loads(result.stdout)
    size = metadata.get_submission_size()
    assert payload["grz"] == "GRZK00007"
    assert (before["month"], payload["month"]) == (last_month.strftime("%Y-%m"), today.strftime("%Y-%m"))
    assert payload["reported_by"] == f"grzctl {grzctl.__version__} report monitoring"
    zero = {
        "submissions": 0,
        "cases": 0,
        "cases_with_size": 0,
        "case_bytes": 0,
        "archived": 0,
        "archived_with_size": 0,
        "archived_bytes_consented": 0,
        "archived_bytes_non_consented": 0,
        "archived_bytes_consent_unknown": 0,
    }
    no_speed = {
        "timed_uploads": 0,
        "timed_upload_bytes": 0,
        "timed_upload_seconds": 0,
        "upload_speed_median_mb_per_s": None,
        "upload_speed_min_mb_per_s": None,
        "upload_speed_max_mb_per_s": None,
        "upload_speed_sd_mb_per_s": None,
    }
    assert before["rows"] == [{"submitter_id": "000000000", **zero, **no_speed}]  # all of it happened this month
    [absent, present] = payload["rows"]
    assert absent == {"submitter_id": "000000000", **zero, **no_speed}
    assert present.keys() == absent.keys()  # the same shape for every row
    assert present["submitter_id"] == metadata.submission.submitter_id
    assert (present["submissions"], present["cases"], present["cases_with_size"], present["case_bytes"]) == (
        3,
        1,
        1,
        size,
    )
    # the case and its follow-up are archived (by ``grzctl archive`` and by ``grzctl process``), the rejected one is not
    assert (present["archived"], present["archived_with_size"]) == (2, 2)
    assert present["archived_bytes_consented"] + present["archived_bytes_non_consented"] == 2 * size
    assert present["archived_bytes_consent_unknown"] == 0
    # 1002287 bytes in 1 s and in 4 s: 1.00 and 0.25 MB/s
    assert size == 1002287
    assert (present["timed_uploads"], present["timed_upload_bytes"], present["timed_upload_seconds"]) == (
        2,
        2 * size,
        5,
    )
    assert (present["upload_speed_min_mb_per_s"], present["upload_speed_max_mb_per_s"]) == (0.25, 1.0)
    assert (present["upload_speed_median_mb_per_s"], present["upload_speed_sd_mb_per_s"]) == (0.63, 0.38)

    # a month before the submission: nothing reported or archived yet
    result = runner.invoke(cli, [*common, "report", "monitoring", "--month", "2025-01"], catch_exceptions=False)
    assert result.exit_code == 0, result.output
    [earlier] = json.loads(result.stdout)
    assert earlier["rows"] == [{"submitter_id": "000000000", **zero, **no_speed}]

    assert runner.invoke(cli, [*common, "report", "monitoring", "--month", "2025-13"]).exit_code == 2

    # with a URL the report goes to the intake, together with the token
    sent = []
    answer = {"status": 200, "appended": 3}

    def fake_post(url, json, timeout):
        sent.append((url, json))
        return SimpleNamespace(raise_for_status=lambda: None, json=lambda: answer)

    monkeypatch.setattr("grzctl.commands.report.requests.post", fake_post)
    env = {"GRZ_MONITORING_URL": "https://intake.example/exec", "GRZ_MONITORING_TOKEN": "s3cret"}
    result = runner.invoke(cli, [*common, "report", "monitoring"], env=env, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    assert [body["month"] for _, body in sent] == [before["month"], payload["month"]]
    assert sent[1] == ("https://intake.example/exec", {**payload, "token": "s3cret", "dry_run": False})

    # a rejected report fails the command, so cron reports it
    answer = {"status": 400, "error": "unknown submitter_id", "unknown": ["submitter_id 999999999"]}
    result = runner.invoke(cli, [*common, "report", "monitoring"], env=env)
    assert result.exit_code == 1
    assert "unknown submitter_id" in result.output
    # so does a reply that is JSON but no object, without a traceback
    answer = ["ok"]
    result = runner.invoke(cli, [*common, "report", "monitoring"], env=env)
    assert (result.exit_code, type(result.exception)) == (1, SystemExit)
    assert "no JSON object" in result.output

    # a resumed upload has no known duration, so it is left out of the timed uploads and the speed statistics
    result = runner.invoke(cli, [*common, "db", "submission", "modify", rejected_id, "upload_resumed", "yes"])
    assert result.exit_code == 0, result.output
    result = runner.invoke(cli, [*common, "report", "monitoring"], catch_exceptions=False)
    assert result.exit_code == 0, result.output
    [_, present] = json.loads(result.stdout)[1]["rows"]
    assert (present["timed_uploads"], present["timed_upload_seconds"]) == (1, 1)
    assert (present["upload_speed_median_mb_per_s"], present["upload_speed_sd_mb_per_s"]) == (1.0, 0.0)

    # an upload that finished last month, recorded only now (downloaded late): today's run still
    # sends last month, so the upload counts in the month it happened; the running month's sums include it
    upload_end = datetime.combine(last_month.replace(day=15), time(12), UTC)
    for key, value in (
        ("upload_started_at", (upload_end - timedelta(seconds=4)).isoformat()),
        ("upload_finished_at", upload_end.isoformat()),
        ("upload_resumed", "no"),
    ):
        result = runner.invoke(cli, [*common, "db", "submission", "modify", rejected_id, key, value])
        assert result.exit_code == 0, result.output
    result = runner.invoke(cli, [*common, "report", "monitoring"], catch_exceptions=False)
    assert result.exit_code == 0, result.output
    [before, payload] = json.loads(result.stdout)
    late = {
        "timed_uploads": 1,
        "timed_upload_bytes": size,
        "timed_upload_seconds": 4,
        "upload_speed_median_mb_per_s": 0.25,
        "upload_speed_min_mb_per_s": 0.25,
        "upload_speed_max_mb_per_s": 0.25,
        "upload_speed_sd_mb_per_s": 0.0,
    }
    assert before["rows"][1] == {"submitter_id": present["submitter_id"], **zero, **late}
    assert (payload["rows"][1]["timed_uploads"], payload["rows"][1]["upload_speed_median_mb_per_s"]) == (2, 1.0)

    engine = sqlalchemy.create_engine(GrzctlConfig.from_path(migrated_database_config_path).db.database_url)

    def running_month_after(sid: str, **values) -> dict:
        """The LE's row of the running month, after setting columns that only an old database leaves unset."""
        if values:
            with engine.begin() as connection:
                connection.execute(sqlalchemy.update(Submission).where(Submission.id == sid).values(**values))  # type: ignore[arg-type]
        result = runner.invoke(cli, [*common, "report", "monitoring", "--month", today.strftime("%Y-%m")])
        assert result.exit_code == 0, result.output
        [[_, row]] = [report["rows"] for report in json.loads(result.stdout)]
        return row

    # an unset QC flag still counts as a case once archived: older grzctl versions did not set it.
    # Unarchived it is no case (a failed submission is not archived), and False stays no case.
    assert running_month_after(submission_id, basic_qc_passed=None)["cases"] == 1
    assert running_month_after(rejected_id, basic_qc_passed=None)["cases"] == 1
    running_month_after(rejected_id, basic_qc_passed=False)

    # a missing size is not a size of 0: both counts show that the volume is incomplete
    present = running_month_after(submission_id, submission_size=None)
    assert (present["cases"], present["cases_with_size"], present["case_bytes"]) == (1, 0, 0)
    assert (present["archived"], present["archived_with_size"]) == (2, 1)
    assert present["archived_bytes_consented"] + present["archived_bytes_non_consented"] == size

    # an unset consent is neither consented nor non-consented
    present = running_month_after(followup_id, consented=None)
    assert present["archived_bytes_consent_unknown"] == size
    assert present["archived_bytes_consented"] == present["archived_bytes_non_consented"] == 0

    # a month that has not begun is refused: it would carry today's numbers
    next_month = (today.replace(day=28) + timedelta(days=4)).strftime("%Y-%m")
    result = runner.invoke(cli, [*common, "report", "monitoring", "--month", next_month])
    assert result.exit_code == 2
    assert "has not begun" in result.output

    # a test submission counts nowhere
    before = running_month_after(followup_id)
    present = running_month_after(followup_id, submission_type=SubmissionType.test)
    assert (present["submissions"], present["archived"]) == (before["submissions"] - 1, before["archived"] - 1)
    assert present["archived_bytes_consent_unknown"] == 0
    running_month_after(followup_id, submission_type=SubmissionType.followup)

    # a deleted submission, and one transferred to another GRZ, is no longer archived here
    request = {
        "requester_name": "Erika Mustermann",
        "requester_email": "demo.requester@example.org",
        "requested_at": today.isoformat(),
        "request_email_content": "Bitte bearbeiten.",
    }
    for sid, change, archived in ((followup_id, "Delete", 1), (submission_id, "Transfer", 0)):
        result = runner.invoke(
            cli, [*common, "db", "submission", "change-request", sid, change, "--data", json.dumps(request)]
        )
        assert result.exit_code == 0, result.output
        present = running_month_after(sid)
        assert (present["archived"], present["submissions"]) == (archived, before["submissions"])
    assert present["archived_bytes_consented"] + present["archived_bytes_non_consented"] == 0

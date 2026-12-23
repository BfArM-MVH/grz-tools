"""Command for determining whether a submission is consented for research."""

import datetime
import json
import logging
import sys
from pathlib import Path

import click
import grz_common.cli as grzcli
import rich.console
import rich.table
import rich.text
from grz_common.workers.submission import GrzSubmissionMetadata, SubmissionMetadata

log = logging.getLogger(__name__)


@click.command()
@grzcli.submission_dir
@grzcli.output_json
@grzcli.show_details
@click.option("--date", help="date for which to check consent validity in ISO format (default: today)")
def consent(submission_dir, output_json, show_details, date):
    """
    Check if a submission is consented for research.

    Returns 'true' if consented, 'false' if not.
    A submission is considered consented if all donors have consented for research, that is
    the FHIR MII IG Consent profiles all have a "permit" provision for code 2.16.840.1.113883.3.1937.777.24.5.3.1
    or 2.16.840.1.113883.3.1937.777.24.5.3.8
    """
    metadata = SubmissionMetadata(Path(submission_dir) / "metadata" / "metadata.json").content
    date = (
        datetime.datetime.combine(datetime.date.today(), datetime.time.min)
        if date is None
        else datetime.datetime.fromisoformat(date)
    )

    consents = {donor.donor_pseudonym: donor.consents_to_research(date, data_date) for donor in metadata.donors}
    overall_consent = all([permission[0] for permission in consents.values()])

    match output_json, show_details:
        case True, True:
            json.dump({k: v[0] for k, v in consents.items()}, sys.stdout)
        case True, False:
            json.dump(overall_consent, sys.stdout)
        case False, True:
            _print_rich_table(consents)
        case False, False:
            click.echo(str(overall_consent).lower())


def _print_rich_table(consents: dict[str, tuple[bool, str | None]]):
    console = rich.console.Console()
    table = rich.table.Table()
    table.add_column("Donor", no_wrap=True)
    table.add_column("Research Consent", no_wrap=True)
    table.add_column("Reason")
    for donor_pseudonym, consent_value in consents.items():
        research_consent = rich.text.Text(
            "True" if consent_value[0] else "False",
            style="green" if consent_value[0] else "red",
        )
        table.add_row(
            donor_pseudonym,
            research_consent,
            # Text keeps the brackets of researchConsents[0] from being read as markup
            rich.text.Text(consent_value[1] or ""),
        )
    console.print(table)

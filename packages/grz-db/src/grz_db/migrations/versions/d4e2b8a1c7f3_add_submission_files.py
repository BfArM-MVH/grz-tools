"""add submission files table

Revision ID: d4e2b8a1c7f3
Revises: fe9309db9fca
Create Date: 2026-12-07 00:00:00.000000+00:00

Adds ``submission_files``: one row per file a submission's metadata lists, with its checksum, so
that a new initial submission can be checked for the index donor's files already sent in another
initial submission. Existing rows are backfilled from ``submissions.submission_metadata``, which
keeps every file's checksum (redaction does not touch them).
"""

import json
from collections.abc import Sequence
from typing import Any

import sqlalchemy as sa
import sqlalchemy.dialects.postgresql as sa_psql
from alembic import op
from sqlmodel.sql.sqltypes import AutoString

# revision identifiers, used by Alembic.
revision: str = "d4e2b8a1c7f3"
down_revision: str | Sequence[str] | None = "fe9309db9fca"
branch_labels: str | Sequence[str] | None = None
depends_on: str | Sequence[str] | None = None


def _files(submission_id: str, metadata: dict[str, Any]) -> list[dict[str, str]]:
    """The files *metadata* lists.

    Mirrors ``SubmissionFile.from_metadata_dict``; copied so that the migration stays frozen.
    """
    rows = []
    for donor in metadata.get("donors") or []:
        pseudonym = "index" if donor.get("relation") == "index" else donor.get("donorPseudonym")
        for lab_datum in donor.get("labData") or []:
            for file in (lab_datum.get("sequenceData") or {}).get("files") or []:
                rows.append(
                    {
                        "submission_id": submission_id,
                        "donor_pseudonym": pseudonym,
                        "file_path": file["filePath"],
                        "file_type": file["fileType"],
                        "file_checksum": file["fileChecksum"].lower(),
                    }
                )
    return rows


def upgrade() -> None:
    """Upgrade schema."""
    submission_files = op.create_table(
        "submission_files",
        sa.Column("id", sa.Integer(), primary_key=True, autoincrement=True),
        sa.Column("submission_id", AutoString(), sa.ForeignKey("submissions.id"), nullable=False),
        sa.Column("donor_pseudonym", AutoString(), nullable=False),
        sa.Column("file_path", AutoString(), nullable=False),
        sa.Column("file_type", AutoString(), nullable=False),
        sa.Column("file_checksum", AutoString(), nullable=False),
    )
    op.create_index("ix_submission_files_submission_id", "submission_files", ["submission_id"])
    op.create_index("ix_submission_files_file_checksum", "submission_files", ["file_checksum"])

    submissions = sa.Table(
        "submissions",
        sa.MetaData(),
        sa.Column("id", AutoString()),
        sa.Column("submission_metadata", sa.JSON().with_variant(sa_psql.JSONB(), "postgresql")),
    )
    bind = op.get_bind()
    rows = []
    for submission_id, metadata in bind.execute(
        sa.select(submissions.c.id, submissions.c.submission_metadata).where(
            submissions.c.submission_metadata.is_not(None)
        )
    ):
        if isinstance(metadata, str):
            metadata = json.loads(metadata)
        if isinstance(metadata, dict):
            rows.extend(_files(submission_id, metadata))
    if rows:
        op.bulk_insert(submission_files, rows)


def downgrade() -> None:
    """Downgrade schema."""
    raise RuntimeError("Downgrades not supported.")

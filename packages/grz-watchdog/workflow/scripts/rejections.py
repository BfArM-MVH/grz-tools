import csv
import os
import sys
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

sys.path.append(os.path.dirname(__file__))
import shared

table = Path(snakemake.output.table)

with redirect_stdout(open(snakemake.log.stdout, "w")), redirect_stderr(open(snakemake.log.stderr, "w")):
    known = set()
    if table.exists():
        with open(table, newline="") as f:
            known = {tuple(row) for row in csv.reader(f, delimiter="\t")}

    new = [row for row in shared.rejections(snakemake.params.outcome, snakemake.params.process_log) if row not in known]
    # Snakemake keeps the table for this job, since the rule marks it with update().
    with open(table, "a", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        if not known:
            writer.writerow(shared.REJECTION_COLUMNS)
        writer.writerows(new)
    print(f"Added {len(new)} rejection(s) to {table}.")

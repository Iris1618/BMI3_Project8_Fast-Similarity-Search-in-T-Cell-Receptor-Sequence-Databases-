"""Prepare VDJdb references, annotations and controlled real-derived queries."""

import argparse
import gzip
import json
from pathlib import Path
import random

from .common import (
    QUERY_FIELDS, REFERENCE_FIELDS, query_row, sequence_id, valid_sequence, write_tsv,
)
from .prepare_synthetic import edit_sequence, query_types


def make_queries(sources, ids, args):
    """Make exact and edited queries from sources in the smallest subset."""
    operations = query_types(args.max_edits)

    # Reserve enough interior positions for the requested edits.
    eligible = []
    for source in sources:
        if len(source) >= args.max_edits + 2:
            eligible.append(source)
    source_count = (args.queries + len(operations) - 1) // len(operations)
    if source_count > len(eligible):
        raise ValueError("Not enough source templates; reduce queries or max-edits")
    source_rng = random.Random(args.seed + 1)
    selected = source_rng.sample(eligible, source_count)
    edit_rng = random.Random(args.seed + 2)

    queries = []
    seen = set()
    for source in selected:
        for operation, count in operations:
            for attempt in range(100):
                sequence, distance = edit_sequence(source, operation, count, edit_rng)
                if sequence in seen:
                    continue
                if count > 0 and sequence in ids:
                    continue  # An edited query must not exactly match another reference.
                break
            else:
                raise ValueError("Could not make a distinct query without an exact reference match")
            seen.add(sequence)
            row = query_row(f"REAL_Q{len(queries) + 1:04d}", sequence, operation,
                            source_id=ids[source], source=source,
                            edits=count, distance=distance)
            queries.append(row)
            if len(queries) == args.queries:
                return queries


def prepare(args, output):
    records = {}
    valid_rows = 0
    with args.input.open(encoding="utf-8-sig", newline="") as source:
        columns = source.readline().rstrip("\r\n").split("\t")
        if len(set(columns)) != len(columns):
            raise ValueError("Input column names must be unique")
        for field in ("gene", "species", "cdr3"):
            if field not in columns:
                raise ValueError("Input requires gene, species and cdr3 columns")

        for line_number, line in enumerate(source, start=2):
            # Split literal tabs: VDJdb annotation fields can contain quotes.
            values = line.rstrip("\r\n").split("\t")
            if len(values) != len(columns):
                raise ValueError(f"Malformed TSV row at line {line_number}")
            row = dict(zip(columns, values))

            if row["species"] != args.species or row["gene"] != args.gene:
                continue
            sequence = row["cdr3"].strip().upper()
            if not valid_sequence(sequence):
                continue

            valid_rows += 1
            # One reference sequence can have several annotation records.
            if sequence not in records:
                records[sequence] = []
            records[sequence].append({"source_line": line_number, "fields": row})

    sequences = sorted(records)
    if max(args.sizes) > len(sequences):
        raise ValueError(f"Requested subset exceeds {len(sequences)} available unique sequences")
    ids = {}
    reference_rows = []
    used_ids = set()
    for sequence in sequences:
        reference_id = sequence_id("VDJ_", sequence)
        if reference_id in used_ids:
            raise ValueError("Sequence ID collision")
        used_ids.add(reference_id)
        ids[sequence] = reference_id
        reference_rows.append({"reference_id": reference_id, "sequence": sequence})
    write_tsv(output / "reference_all.tsv", REFERENCE_FIELDS, reference_rows)

    with gzip.open(output / "annotations.jsonl.gz", "wt", encoding="utf-8") as handle:
        for sequence in sequences:
            row = {"reference_id": ids[sequence], "records": records[sequence]}
            handle.write(json.dumps(row, ensure_ascii=False) + "\n")

    # Shuffle once so the smaller reference sets are contained in the larger ones.
    reference_rng = random.Random(args.seed)
    reference_rng.shuffle(sequences)
    for size in args.sizes:
        subset_rows = []
        for sequence in sequences[:size]:
            subset_rows.append({"reference_id": ids[sequence], "sequence": sequence})
        write_tsv(output / f"reference_n{size}.tsv", REFERENCE_FIELDS, subset_rows)

    query_rows = make_queries(sequences[:min(args.sizes)], ids, args)
    write_tsv(output / "queries.tsv", QUERY_FIELDS, query_rows)

    print(f"Kept {valid_rows} records and {len(records)} unique sequences")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Path to vdjdb.slim.txt")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--sizes", nargs="+", type=int, default=[1000, 10000, 100000])
    parser.add_argument("--queries", type=int, default=100)
    parser.add_argument("--max-edits", type=int, default=3,
                        help="Largest source-query distance; use 0 for exact copies only")
    parser.add_argument("--seed", type=int, default=20261111)
    parser.add_argument("--species", default="HomoSapiens")
    parser.add_argument("--gene", default="TRB")
    args = parser.parse_args()
    args.sizes = sorted(set(args.sizes))
    if min(args.sizes) < 1 or args.queries < 1 or args.max_edits < 0:
        parser.error("Sizes and queries must be positive, and max-edits must be nonnegative")
    if args.out.exists() or args.out.is_symlink():
        parser.error("Output directory exists. Choose a new --out directory")
    try:
        prepare(args, args.out)
    except (OSError, ValueError) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    main()

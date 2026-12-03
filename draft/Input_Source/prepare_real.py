"""Prepare VDJdb references, annotations and controlled real-derived queries."""

import argparse
import gzip
import json
from pathlib import Path
import random

from .common import (
    QUERY_FIELDS, REFERENCE_FIELDS, query_row, sequence_id, valid_sequence, write_tsv,
)
from .prepare_synthetic import edit_sequence


def make_queries(sources, ids, args):
    """Make exact and edited queries from sources in the smallest subset."""
    operations = ["exact_copy"]
    if args.max_edits > 0:
        operations.extend(["substitution", "insertion", "deletion"])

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
    for number, source in enumerate(selected):
        for operation in operations:
            count = 0
            if operation != "exact_copy":
                # Cycle distances 1, 2, 3 across source templates.
                count = number % args.max_edits + 1
            for attempt in range(100):
                # Reuse the synthetic editor, including its DP distance check.
                sequence, events, distance = edit_sequence(source, operation, count, edit_rng)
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
                            edits=len(events), distance=distance)
            queries.append(row)
            if len(queries) == args.queries:
                return queries


def prepare(args, output):
    # READ records -> SELECT species and chain -> CLEAN CDR3 -> GROUP duplicates.
    records = {}
    counts = {
        "raw_rows": 0, "target_rows": 0, "valid_rows": 0,
        "missing_cdr3": 0, "invalid_amino_acid": 0,
        "normalised_rows": 0, "excluded_species_or_chain": 0,
    }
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
            row = {}
            for i in range(len(columns)):
                row[columns[i]] = values[i]
            counts["raw_rows"] += 1

            if row["species"] != args.species or row["gene"] != args.gene:
                counts["excluded_species_or_chain"] += 1
                continue
            counts["target_rows"] += 1
            sequence = row["cdr3"].strip().upper()
            if not valid_sequence(sequence):
                if sequence == "":
                    reason = "missing_cdr3"
                else:
                    reason = "invalid_amino_acid"
                counts[reason] += 1
                continue

            counts["valid_rows"] += 1
            if sequence != row["cdr3"]:
                counts["normalised_rows"] += 1
            if sequence not in records:
                records[sequence] = []
            records[sequence].append({"source_line": line_number, "fields": row})

    # ASSIGN IDs -> SAVE unique references and every original annotation record.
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

    # gzip keeps the annotation file small and compatible with the data package.
    with gzip.open(output / "annotations.jsonl.gz", "wt", encoding="utf-8") as handle:
        for sequence in sequences:
            row = {"reference_id": ids[sequence], "records": records[sequence]}
            handle.write(json.dumps(row, ensure_ascii=False) + "\n")
    # SHUFFLE once -> TAKE nested subsets -> EDIT templates from the smallest.
    reference_rng = random.Random(args.seed)
    reference_rng.shuffle(sequences)
    for size in args.sizes:
        subset_rows = []
        for sequence in sequences[:size]:
            subset_rows.append({"reference_id": ids[sequence], "sequence": sequence})
        write_tsv(output / f"reference_n{size}.tsv", REFERENCE_FIELDS, subset_rows)

    query_rows = make_queries(sequences[:min(args.sizes)], ids, args)
    write_tsv(output / "queries.tsv", QUERY_FIELDS, query_rows)

    print(f"Kept {counts['valid_rows']} records and {len(records)} unique sequences")


def main():
    # READ settings -> CHECK settings -> PREPARE files in a new directory.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Path to vdjdb.slim.txt")
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--sizes", nargs="+", type=int, default=[1000, 5000, 10000])
    parser.add_argument("--queries", type=int, default=120)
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

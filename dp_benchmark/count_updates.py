"""Count DP recurrence updates on the same candidate pairs as benchmark_dp.py."""

import argparse
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
import benchmark_dp as bench


def count_banded(query, reference, d, early_stop):
    """Return the thresholded distance and the number of cells updated."""
    if abs(len(query) - len(reference)) > d:
        return None, 0
    if len(reference) > len(query):
        query, reference = reference, query

    n = len(reference)
    outside_band = d + 1
    previous_row = [min(j, outside_band) for j in range(n + 1)]
    current_row = [outside_band] * (n + 1)
    updates = 0

    for i, query_char in enumerate(query, start=1):
        first_column = max(0, i - d)
        last_column = min(n, i + d)
        if first_column == 0:
            current_row[0] = i
        else:
            current_row[first_column - 1] = outside_band
        if last_column < n:
            current_row[last_column + 1] = outside_band

        # Count only recurrence evaluations, excluding row and column initialisation.
        for j in range(max(1, first_column), last_column + 1):
            cost = 0 if query_char == reference[j - 1] else 1
            deletion = previous_row[j] + 1
            insertion = current_row[j - 1] + 1
            match_or_substitution = previous_row[j - 1] + cost
            current_row[j] = min(deletion, insertion, match_or_substitution)
            updates += 1

        if early_stop and min(current_row[first_column:last_column + 1]) > d:
            return None, updates
        previous_row, current_row = current_row, previous_row

    distance = previous_row[-1]
    return (distance if distance <= d else None), updates


def count_updates(pairs, d):
    """Check both counted variants against the original and optimized verifiers."""
    full_total = band_total = stop_total = 0
    for query_id, reference_id, query, reference in pairs:
        expected = bench.basic_verify(query, reference, d)
        band, band_updates = count_banded(query, reference, d, early_stop=False)
        stopped, stop_updates = count_banded(query, reference, d, early_stop=True)
        if band != expected or stopped != expected or bench.verify(query, reference, d) != expected:
            raise ValueError(f"correctness check failed for {query_id}/{reference_id} at d={d}")

        # Full DP evaluates every cell except the initial row and column.
        full_total += len(query) * len(reference)
        band_total += band_updates
        stop_total += stop_updates
    return [full_total, band_total, stop_total]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    data = bench.PROJECT_ROOT / "data/real"
    parser.add_argument("--reference", type=Path, default=data / "reference_n10000.tsv")
    parser.add_argument("--queries", type=Path, default=data / "queries.tsv")
    parser.add_argument("--d", type=bench.integer_at_least(0), default=1)
    parser.add_argument("--output-dir", type=Path, default=bench.SCRIPT_ROOT / "results")
    args = parser.parse_args()

    try:
        output = args.output_dir / "recurrence_counts.json"
        if output.exists() or output.is_symlink():
            raise ValueError("recurrence counts already exist; choose a new --output-dir")
        references, queries, pairs = bench.prepare_pairs(args.reference, args.queries, args.d)
        print(f"Counting updates for {len(pairs)} candidate pairs at d={args.d}.", flush=True)
        totals = count_updates(pairs, args.d)
        results = {
            "settings": {
                "k": bench.SEED_LENGTH, "d": args.d, "placement": bench.SEED_STRATEGY,
                "references": len(references), "queries": len(queries),
            },
            "verified_pairs": len(pairs),
            "method_order": ["full", "banded rolling rows", "banded rolling rows with early stopping"],
            "updates": totals,
            "mismatches": 0,
        }
        args.output_dir.mkdir(parents=True, exist_ok=True)
        with output.open("x", encoding="utf-8", newline="\n") as file:
            json.dump(results, file, indent=2)
            file.write("\n")

        for method, total in zip(results["method_order"], totals):
            print(f"{method}: {total:,} updates ({total / len(pairs):.2f} per pair)")
        print(f"Saved {output}")
        return 0
    except (OSError, ValueError, RuntimeError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

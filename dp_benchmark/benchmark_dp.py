"""Compare both DP versions on candidate pairs generated from the input files."""

import argparse
import csv
import gc
import statistics
import sys
import time
import tracemalloc
from pathlib import Path

# Import the existing project modules without creating __pycache__ files.
sys.dont_write_bytecode = True
SCRIPT_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_ROOT.parent / "TCR_Search"
sys.path.insert(0, str(PROJECT_ROOT))

from basic_dp import verification_basic
from tcr_search.data_input import read_sequences
from tcr_search.inverted_index import InvertedIndex
from tcr_search.verification import verify

# Use the configuration selected in the main parameter experiment.
SEED_LENGTH = 4
SEED_STRATEGY = "prefix"


def basic_verify(query, reference, d):
    """Apply the same threshold to the original full-matrix DP result."""
    distance = verification_basic(query, reference)
    return distance if distance <= d else None


METHODS = {"basic": basic_verify, "optimized": verify}


def prepare_pairs(reference_path, query_path, d):
    """Freeze the actual candidate pairs before validation or timing."""
    references = read_sequences(reference_path, "reference_id")
    queries = read_sequences(query_path, "query_id")
    if not references or not queries:
        raise ValueError("reference and query files must not be empty")
    index = InvertedIndex(references, SEED_LENGTH)
    pairs = []
    for query_id, query in queries.items():
        candidates = index.generate_candidates(query, d, SEED_STRATEGY)
        # Stable ordering makes both versions process an identical sequence of pairs.
        for reference_id in sorted(candidates.candidate_ids):
            pairs.append((query_id, reference_id, query, references[reference_id]))
    if not pairs:
        raise ValueError("no candidate pairs to benchmark for these inputs and threshold")
    return references, queries, pairs


def validate(pairs, d):
    """Require the optimized verifier to match the full DP before timing."""
    for query_id, reference_id, query, reference in pairs:
        distance = verification_basic(query, reference)
        expected = distance if distance <= d else None
        if verify(query, reference, d) != expected:
            raise ValueError(f"correctness check failed for {query_id}/{reference_id} at d={d}")


def benchmark(pairs, d, repeats, reference_count, query_count):
    """Measure median time and, separately, peak Python allocation."""
    if tracemalloc.is_tracing():
        raise RuntimeError("stop tracemalloc before running the benchmark")

    # Warm up both methods on the complete batch.
    for operation in METHODS.values():
        for _, _, query, reference in pairs:
            operation(query, reference, d)

    samples = {name: [] for name in METHODS}
    names = list(METHODS)
    for repeat in range(repeats):
        # Alternate execution order while keeping the sequence pairs identical.
        order = names if repeat % 2 == 0 else names[::-1]
        for name in order:
            operation = METHODS[name]
            start = time.perf_counter()
            for _, _, query, reference in pairs:
                operation(query, reference, d)
            elapsed = time.perf_counter() - start
            samples[name].append(elapsed * 1_000_000 / len(pairs))

    rows = []
    for name, operation in METHODS.items():
        # Measure memory after timing, using a separate tracing run per method.
        gc.collect()
        tracemalloc.start()
        try:
            for _, _, query, reference in pairs:
                result = operation(query, reference, d)
                del result
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        rows.append({
            "method": name, "reference_count": reference_count, "query_count": query_count,
            "pair_count": len(pairs), "d": d, "k": SEED_LENGTH,
            "strategy": SEED_STRATEGY, "repeats": repeats,
            "median_us_per_pair": statistics.median(samples[name]),
            "peak_python_kib": peak / 1024, "validation_mismatch_count": 0,
        })
    return add_ratios(rows)


def add_ratios(rows):
    """Express each method's time and memory relative to the basic DP."""
    basic = next(row for row in rows if row["method"] == "basic")
    basic_time = float(basic["median_us_per_pair"])
    basic_memory = float(basic["peak_python_kib"])
    for row in rows:
        current_time = float(row["median_us_per_pair"])
        current_memory = float(row["peak_python_kib"])
        row["time_speedup"] = basic_time / current_time if current_time else None
        row["memory_reduction_factor"] = basic_memory / current_memory if current_memory else None
    return rows


def integer_at_least(minimum):
    """Check the lower bound of an integer command-line argument."""
    def parse(value):
        parsed = int(value)
        if parsed < minimum:
            raise argparse.ArgumentTypeError(f"must be an integer >= {minimum}")
        return parsed
    return parse


def main():
    parser = argparse.ArgumentParser(description="Compare basic and optimized DP on the same search candidates.")
    parser.add_argument("--reference", type=Path, default=PROJECT_ROOT / "data/real/reference_n10000.tsv",
                        help="reference TSV; default: supplied 10,000-reference subset")
    parser.add_argument("--queries", type=Path, default=PROJECT_ROOT / "data/real/queries.tsv",
                        help="query TSV; default: supplied 100 real-data queries")
    parser.add_argument("--d", type=integer_at_least(0), default=1,
                        help="maximum edit distance; default: 1")
    parser.add_argument("--repeats", type=integer_at_least(2), default=5,
                        help="timing repetitions; default: 5")
    parser.add_argument("--output-dir", type=Path, default=SCRIPT_ROOT / "results",
                        help="new or empty output directory; default: dp_benchmark/results")
    parser.add_argument("--validate-only", action="store_true",
                        help="check correctness without measuring performance or writing files")
    args = parser.parse_args()

    try:
        if not args.validate_only and args.output_dir.exists():
            if not args.output_dir.is_dir() or any(args.output_dir.iterdir()):
                raise ValueError("output directory must be new or empty; choose a new --output-dir")
        references, queries, pairs = prepare_pairs(args.reference, args.queries, args.d)
        print(f"Prepared {len(pairs)} candidate pairs from {len(references)} references "
              f"and {len(queries)} queries (d={args.d}, k={SEED_LENGTH}, {SEED_STRATEGY}).", flush=True)
        validate(pairs, args.d)
        print(f"Correctness: {len(pairs)} pairs checked at d={args.d}; 0 mismatches.")
        if args.validate_only:
            return 0

        print(f"Timing both versions over {args.repeats} repetitions, then measuring memory.", flush=True)
        rows = benchmark(pairs, args.d, args.repeats, len(references), len(queries))
        args.output_dir.mkdir(parents=True, exist_ok=True)
        output = args.output_dir / "comparison.csv"
        with output.open("x", encoding="utf-8-sig", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

        for row in rows:
            print(f"{row['method']}: {row['median_us_per_pair']:.3f} us/pair, "
                  f"{row['peak_python_kib']:.3f} KiB peak Python allocation")
        basic, optimized = rows
        if optimized["time_speedup"] is not None:
            print(f"Speedup (basic / optimized): {optimized['time_speedup']:.2f}x")
        if optimized["memory_reduction_factor"] is not None:
            print(f"Memory factor (basic / optimized): {optimized['memory_reduction_factor']:.2f}x")
        if basic["peak_python_kib"]:
            reduction = 100 * (1 - optimized["peak_python_kib"] / basic["peak_python_kib"])
            print(f"Peak Python allocation reduction: {reduction:.1f}%")
        print(f"Saved {output}")
        return 0
    except (OSError, ValueError, RuntimeError, csv.Error) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

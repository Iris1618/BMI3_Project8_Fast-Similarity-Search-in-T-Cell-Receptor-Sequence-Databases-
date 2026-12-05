"""
Validate and benchmark indexed search against exhaustive search.

Both methods use the final verifier in verification.py.

References for three modules:
https://docs.python.org/3.12/library/time.html#time.perf_counter
https://docs.python.org/3.12/library/tracemalloc.html
https://docs.python.org/3.12/library/gc.html#gc.collect
"""

import csv
import gc
import json
import math
import platform
import re
import statistics
import time
import tracemalloc
from pathlib import Path, PurePosixPath

from .exhaustive_search import exhaustive_matches
from .inverted_index import InvertedIndex
from .data_input import check_id, require_integer

COMPARISONS = {
    "parameters": ("k", "strategy"),
    "gqe": (),
    "size": ("reference_count",),
    "length": ("query_path", "query_ids"),
    "distance": ("d",),
    "seed_length": ("k",),
    "strategy": ("strategy",),
}

#checks whether indexed search gives the same results as exhaustive search.
def validation_rows(references, queries, index, d, indexed_search, strategy="spread"):
    """Compare exact IDs and distances, including queries with no matches."""
    rows = []
    for query_id, query in queries.items():
        expected = exhaustive_matches(query, references, d)
        observed = indexed_search(index, query, d, strategy)
        candidates = index.generate_candidates(query, d, strategy)
        missing = sorted(expected.keys() - observed.keys())
        unexpected = sorted(observed.keys() - expected.keys())
        wrong = sorted(
            (rid, expected[rid], observed[rid])
            for rid in expected.keys() & observed.keys()
            if expected[rid] != observed[rid]
        )
        rows.append({
            "query_id": query_id, "query_sequence": query, "d": d, "strategy": strategy,
            "comparison": "indexed_vs_exhaustive",
            "expected_matches": len(expected), "observed_matches": len(observed),
            "match": not (missing or unexpected or wrong),
            "missing_ids": json.dumps(missing),
            "unexpected_ids": json.dumps(unexpected),
            "wrong_distances": json.dumps(wrong),
            "candidate_count": len(candidates.candidate_ids),
            "length_eligible_count": candidates.length_eligible_count,
            "index_mode": candidates.mode,
        })
    return rows


def controlled_validation_rows(references, queries, index, d, indexed_search, expected, strategy="spread"):
    """Check both methods against predefined reference IDs and edit distances."""
    if not isinstance(expected, dict):
        raise ValueError("expected matches must be a JSON object")
    maximum = expected.get("max_distance")
    require_integer(maximum, "expected max_distance", 0)
    if d > maximum:
        raise ValueError(f"expected matches are only defined through distance {maximum}")
    answers = expected.get("queries")
    if not isinstance(answers, dict) or not answers:
        raise ValueError("expected queries must be a nonempty object")

    rows = []
    for qid, matches in answers.items():
        check_id(qid)
        if qid not in queries or not isinstance(matches, dict):
            raise ValueError(f"invalid expected query: {qid}")
        for rid, distance in matches.items():
            check_id(rid)
            require_integer(distance, "expected distance", 0)
            if rid not in references or distance > maximum:
                raise ValueError(f"invalid expected reference or distance: {rid}")
        known = {rid: distance for rid, distance in matches.items() if distance <= d}
        exhaustive = exhaustive_matches(queries[qid], references, d)
        indexed = indexed_search(index, queries[qid], d, strategy)
        rows.append({
            "query_id": qid, "d": d,
            "expected_matches": len(known), "exhaustive_matches": len(exhaustive),
            "indexed_matches": len(indexed), "match": known == exhaustive == indexed,
            "expected_ids_and_distances": json.dumps(known, sort_keys=True),
            "exhaustive_ids_and_distances": json.dumps(exhaustive, sort_keys=True),
            "indexed_ids_and_distances": json.dumps(indexed, sort_keys=True),
        })
    return rows


#checks that the two search methods agree before the benchmark continues.
def _require_matching_results(references, queries, index, d, indexed_search, strategy):
    rows = validation_rows(references, queries, index, d, indexed_search, strategy)
    failures = sum(not row["match"] for row in rows)
    if failures:
        raise ValueError(
            f"Correctness check failed for {failures} queries; run validate"
        )
    return rows


#measure the time to process a batch of queries for a method and the average time for a single query
def _batch_time(queries, operation):
    start = time.perf_counter()
    for query in queries.values():
        operation(query)
    return (time.perf_counter() - start) * 1000 / len(queries)


#the main comparison between exhaustive search and indexed search
def benchmark(references, queries, d, k, repeats, indexed_search, strategy="spread", expected=None):
    """Validate results, time both methods, then measure memory separately."""
    if not references or not queries or type(repeats) is not int or repeats < 2:
        raise ValueError("benchmark needs non-empty inputs and at least two repeats")

    index = InvertedIndex(references, k)
    validation = _require_matching_results(references, queries, index, d, indexed_search, strategy)
    controlled = []
    if expected is not None:
        controlled = controlled_validation_rows(references, queries, index, d, indexed_search, expected, strategy)
        if any(not row["match"] for row in controlled):
            raise ValueError("Search results differ from the predefined expected matches")

    build_ms = []
    for _ in range(repeats):
        start = time.perf_counter()
        index = InvertedIndex(references, k)
        build_ms.append((time.perf_counter() - start) * 1000)

    operations = {
        "exhaustive": lambda query: exhaustive_matches(query, references, d),
        "indexed": lambda query: indexed_search(index, query, d, strategy),
    }
    first_query = next(iter(queries.values()))
    for operation in operations.values():
        operation(first_query)
    samples = {name: [] for name in operations}
    names = list(operations)
    for repeat in range(repeats):
        # Alternate execution order while keeping the query batch identical.
        order = names if repeat % 2 == 0 else names[::-1]
        for name in order:
            samples[name].append(_batch_time(queries, operations[name]))

    # Reuse candidate statistics collected during correctness validation.
    eligible_total = sum(
        row["length_eligible_count"] for row in validation
    )
    candidate_total = sum(
        row["candidate_count"] for row in validation
    )
    fallback_count = sum(
        row["index_mode"] == "fallback" for row in validation
    )
    # Compare the number of DP checks with length-filtered exhaustive search.
    metadata = {
        "reference_count": len(references), "query_count": len(queries),
        "average_reference_length": statistics.mean(map(len, references.values())),
        "average_query_length": statistics.mean(map(len, queries.values())),
        "query_ids": list(queries), "d": d, "k": k, "strategy": strategy,
        "repeats": repeats,
        "validation_query_count": len(validation), "validation_mismatch_count": 0,
        # All IDs and distances must agree before timing; undefined with no true matches.
        "retrieval_recall": 1.0 if any(row["expected_matches"] for row in validation) else None,
        "fallback_count": fallback_count,
        "candidate_count_total": candidate_total,
        "length_eligible_count_total": eligible_total,
        "dp_reduction_fraction": 1 - candidate_total / eligible_total if eligible_total else None,
        "index_build_ms_samples": build_ms,
        "index_build_median_ms": statistics.median(build_ms),
        "python_version": platform.python_version(), "platform": platform.platform(),
        "verifier": "verification.verify for both methods",
        "timing_scope": (
            "Data loading, validation and output excluded; whole-search includes "
            "candidate generation and result construction. Index build reported separately."
        ),
        "memory_scope": (
            "Incremental Python allocations after inputs are loaded; indexed includes "
            "one index build and the query batch; not total process memory or RSS. "
            "Measured in separate tracing runs after timing, outside all timing samples."
        ),
    }
    if controlled:
        metadata["controlled_validation"] = controlled
    # Calculate the standard error of the mean from repeated batch timings.
    rows = [{
        "method": name, "unit": "ms_per_query",
        "observations_per_repeat": len(queries),
        "mean": statistics.mean(values), "median": statistics.median(values),
        "standard_error": statistics.stdev(values) / math.sqrt(len(values)),
        "samples": json.dumps(values),
    } for name, values in samples.items()]
    # Memory is measured separately so tracing does not affect the timing samples.
    memory_by_method = {
        row["method"]: row
        for row in memory_comparison(references, queries, d, k, indexed_search, strategy)
    }
    for row in rows:
        memory = memory_by_method[row["method"]]
        row["incremental_peak_python_bytes"] = memory["incremental_peak_python_bytes"]
        row["python_bytes_retained_at_end"] = memory["python_bytes_retained_at_end"]
    return metadata, rows


def memory_comparison(references, queries, d, k, indexed_search, strategy="spread"):
    """Measure incremental Python allocations after loading the input data.

    Each method uses a separate tracing run. Indexed search includes one index
    build and the query batch. These peaks exclude preloaded inputs and are not
    total process memory or RSS.
    """
    if not references or not queries:
        raise ValueError("memory comparison requires non-empty inputs")
    if tracemalloc.is_tracing():
        raise RuntimeError("memory comparison requires tracemalloc to be stopped initially")
    index = InvertedIndex(references, k)
    _require_matching_results(references, queries, index, d, indexed_search, strategy)
    del index

    rows = []
    for method in ("exhaustive", "indexed"):
        # Run garbage collection before each memory measurement to use the same preparation step for both methods.
        gc.collect()
        tracemalloc.start()
        try:
            index = InvertedIndex(references, k) if method == "indexed" else None
            for query in queries.values():
                if method == "exhaustive":
                    result = exhaustive_matches(query, references, d)
                else:
                    result = indexed_search(index, query, d, strategy)
                del result
            # These values are traced Python allocations
            current, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        rows.append({
            "method": method, "reference_count": len(references),
            "query_count": len(queries), "d": d, "k": k, "strategy": strategy,
            "incremental_peak_python_bytes": peak,
            "python_bytes_retained_at_end": current,
            "scope": (
                "Python allocations after inputs are loaded; indexed includes "
                "build and query batch; not RSS"
            ),
        })
        del index
    return rows


def write_csv(path, rows):
    """Write a new results CSV without overwriting an existing file."""
    if not rows:
        raise ValueError("no rows to write")
    with open(path, "x", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def summarize_benchmarks(input_dir, vary):
    """Return one summary row for each saved benchmark run."""
    metadata_files = sorted(Path(input_dir).glob("*.metadata.json"))
    if not metadata_files:
        raise ValueError(f"no benchmark metadata files found in {input_dir}")

    summary_rows = []
    first_metadata = None
    settings = ("query_path", "query_ids", "query_count", "reference_count",
                "d", "k", "repeats", "strategy")
    settings = [setting for setting in settings if setting not in COMPARISONS[vary]]
    if vary in ("distance", "seed_length", "strategy", "parameters"):
        settings.append("reference_path")

    for metadata_file in metadata_files:
        # Read the metadata and its matching benchmark CSV.
        with metadata_file.open(encoding="utf-8-sig") as file:
            metadata = json.load(file)
        # Reports saved before the strategy option always used spread.
        metadata.setdefault("strategy", "spread")
        csv_file = metadata_file.with_name(
            metadata_file.name.removesuffix(".metadata.json") + ".csv")
        with csv_file.open(encoding="utf-8-sig", newline="") as file:
            method_rows = list(csv.DictReader(file))
        methods = {row["method"]: row for row in method_rows}
        if len(method_rows) != 2 or set(methods) != {"exhaustive", "indexed"}:
            raise ValueError(f"{csv_file}: expected one indexed and one exhaustive row")

        # Compare runs that use the same queries and experiment settings.
        if first_metadata is None:
            first_metadata = metadata
        for setting in settings:
            if metadata[setting] != first_metadata[setting]:
                raise ValueError(f"{metadata_file}: benchmark inputs differ in {setting}")
        if vary == "length":
            variable = metadata.get("length_variable", "reference")
            if variable not in ("query", "reference") or variable != first_metadata.get("length_variable", "reference"):
                raise ValueError(f"{metadata_file}: length experiments vary different inputs")
            if variable == "query" and metadata["reference_path"] != first_metadata["reference_path"]:
                raise ValueError(f"{metadata_file}: query-length comparisons require the same reference")

        # Calculate speedup and the average number of candidates per query.
        exhaustive_time = float(methods["exhaustive"]["median"])
        indexed_time = float(methods["indexed"]["median"])
        query_count = metadata["query_count"]
        candidate_count = metadata["candidate_count_total"]
        speedup = exhaustive_time / indexed_time if indexed_time else None
        exhaustive_memory = int(methods["exhaustive"]["incremental_peak_python_bytes"])
        indexed_memory = int(methods["indexed"]["incremental_peak_python_bytes"])
        memory_ratio = indexed_memory / exhaustive_memory if exhaustive_memory else None

        reference_name = PurePosixPath(metadata["reference_path"].replace("\\", "/")).stem
        summary_row = {
            "condition": "", "d": metadata["d"], "k": metadata["k"],
            "strategy": metadata["strategy"], "comparison": vary,
            "reference": reference_name,
            "retrieval_recall": metadata.get("retrieval_recall"),
            "validation_mismatch_count": metadata.get("validation_mismatch_count"),
        }
        if vary in ("strategy", "parameters"):
            summary_row["dp_reduction_fraction"] = metadata.get("dp_reduction_fraction")
        if vary == "gqe":
            # This label is only relevant to the GQE frequency experiment.
            percentage = reference_name.removeprefix("reference_gqe_").removesuffix("pct")
            if percentage.isdigit():
                summary_row["gqe_percentage"] = int(percentage)
            elif re.fullmatch(r"\d+p\d+", percentage):
                # Filenames use p as a decimal point, e.g. 0p6pct means 0.6%.
                summary_row["gqe_percentage"] = float(percentage.replace("p", "."))
            else:
                summary_row["gqe_percentage"] = None

        if vary == "gqe":
            percentage = summary_row["gqe_percentage"]
            summary_row["condition"] = f"GQE={percentage:g}%" if percentage is not None else reference_name
        elif vary == "length":
            length_column = "average_query_length" if variable == "query" else "average_reference_length"
            length = metadata.get(length_column)
            summary_row["condition"] = f"length{length:g}" if length is not None else reference_name
        else:
            summary_row["condition"] = {
                "parameters": f"k{metadata['k']}_{metadata['strategy']}",
                "size": f"n{metadata['reference_count']}",
                "distance": f"d={metadata['d']}",
                "seed_length": f"k={metadata['k']}",
                "strategy": metadata["strategy"],
            }[vary]

        summary_row.update({
            "reference_count": metadata["reference_count"], "query_count": query_count,
            "average_reference_length": metadata.get("average_reference_length"),
            "average_query_length": metadata.get("average_query_length"),
            "fallback_count": metadata.get("fallback_count"),
            "exhaustive_median_ms_per_query": exhaustive_time,
            "indexed_median_ms_per_query": indexed_time,
            "search_speedup": speedup,
            "average_candidates_per_query": candidate_count / query_count,
            "index_build_median_ms": metadata["index_build_median_ms"],
            "exhaustive_incremental_peak_python_mib": exhaustive_memory / 1024**2,
            "indexed_incremental_peak_python_mib": indexed_memory / 1024**2,
            "memory_ratio": memory_ratio,
        })
        summary_rows.append(summary_row)

    # Sort by the condition changed in this experiment.
    if vary == "parameters":
        summary_rows.sort(key=lambda row: (row["k"], row["strategy"]))
    else:
        sort_column = {"gqe": "gqe_percentage", "size": "reference_count",
                       "length": "average_query_length" if first_metadata.get("length_variable") == "query" else "average_reference_length",
                       "distance": "d",
                       "seed_length": "k", "strategy": "strategy"}[vary]
        summary_rows.sort(key=lambda row: (
            row[sort_column] is None, row[sort_column] or 0, row["reference"]))
    return summary_rows

"""Compare exhaustive search, seed-and-verify search, and Pyrepseq SymdelDB."""
import argparse
import csv
import gc
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
import tracemalloc
from importlib.metadata import version
from itertools import permutations
from pathlib import Path
from statistics import median

from pyrepseq.nn import SymdelDB
from rapidfuzz.distance.Levenshtein import distance as levenshtein


METHODS = ("exhaustive", "project_index", "symdel")


def conditions():
    cases = []
    for size in (1000, 10000, 100000):
        cases.append((f"real_{size}", f"real/reference_n{size}.tsv",
                      "real/queries.tsv", 1, 4, "prefix"))
    folder = "synthetic/similar_sequences"
    for d in (1, 2):
        cases.append((f"synthetic_d{d}", f"{folder}/reference.tsv",
                      f"{folder}/queries.tsv", d, 3, "spread"))
    return cases


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def build_index(method, search, references, k, d):
    # Pseudocode: Build the selected index once for all queries in this batch.
    if method == "project_index":
        return search.InvertedIndex(references, k)
    if method == "symdel":
        database = SymdelDB(list(references.values()), max_edits=d)
        return database, list(references)
    return None  # Exhaustive search reads the references directly.


def symdel_batch(index, queries, d, distance_function=None):
    database, reference_ids = index
    if distance_function is None:
        hits = database.lookup(queries, output_type="triplets")
    else:
        hits = database.lookup(queries, output_type="triplets",
                               custom_distance=distance_function, max_custom_distance=d)

    # Pseudocode: Start every query with no matches. For each hit, translate the
    # reference position back to the original TSV ID and record its distance.
    results = []
    for _ in queries:
        results.append({})
    for ref_position, query_position, distance in hits:
        ref_id = reference_ids[ref_position]
        matches = results[query_position]
        if ref_id in matches:
            raise ValueError("Duplicate reference ID returned for a single query")
        matches[ref_id] = distance
    return results


def search_batch(method, search, index, references, queries, d, strategy):
    if method == "symdel":
        return symdel_batch(index, queries, d)
    results = []
    for query in queries:
        if method == "exhaustive":
            matches = search.exhaustive_matches(query, references, d)
        else:
            matches = search.indexed_matches(index, query, d, strategy)
        results.append(matches)
    return results


def run_trial(method, search, references, queries, query_ids, truth, d, k, strategy):
    # Pseudocode: Time the build, warm up on one query, then time the full batch.
    gc.collect()
    start = time.perf_counter()
    index = build_index(method, search, references, k, d)
    build_ms = (time.perf_counter() - start) * 1000
    if method == "exhaustive":
        build_ms = 0.0

    search_batch(method, search, index, references, queries[:1], d, strategy)
    start = time.perf_counter()
    found = search_batch(method, search, index, references, queries, d, strategy)
    batch_ms = (time.perf_counter() - start) * 1000

    # Pseudocode: After timing, check every query's IDs AND distances against
    # exhaustive search. An empty result must also agree.
    if len(found) != len(truth):
        raise ValueError(f"{method} returned the wrong number of query results")
    for i, query_id in enumerate(query_ids):
        if found[i] != truth[i]:
            raise ValueError(f"{method}/{query_id}: {found[i]} != {truth[i]}")
    return build_ms, batch_ms


class DistanceCounter:
    """Symdel calls this distance function once per candidate."""
    def __init__(self):
        self.calls = 0

    def distance(self, first, second):
        self.calls += 1
        return levenshtein(first, second)


def count_candidates(method, index, references, queries, truth, d, strategy):
    counts = []
    lengths = []
    if method == "exhaustive":
        lengths = [len(sequence) for sequence in references.values()]
    for i, query in enumerate(queries):
        if method == "exhaustive":
            count = 0
            for length in lengths:
                if abs(len(query) - length) <= d:
                    count += 1
        elif method == "project_index":
            candidates = index.generate_candidates(query, d, strategy)
            count = len(candidates.candidate_ids)
        else:
            counter = DistanceCounter()
            found = symdel_batch(index, [query], d, counter.distance)
            if found[0] != truth[i]:
                raise ValueError("Counting distance checks changed the search result")
            count = counter.calls
        counts.append(count)
    return counts


def verifier_control(case, search, index, queries, truth, d, repeats):
    # Pseudocode: Keep the Symdel index fixed. Alternate its default distance
    # function and the project's DP verifier on exactly the same queries.
    def project_distance(first, second):
        distance = search.verify(first, second, d)
        if distance is None:
            return d + 1  # Symdel discards distances above d.
        return distance

    verifiers = [("rapidfuzz", None), ("project_dp", project_distance)]
    for _, function in verifiers:
        symdel_batch(index, queries[:1], d, function)
    rows = []
    for round_number in range(1, repeats + 1):
        for name, function in verifiers:
            start = time.perf_counter()
            found = symdel_batch(index, queries, d, function)
            elapsed_ms = (time.perf_counter() - start) * 1000
            if found != truth:
                raise ValueError(f"{case}/{name}: verifier results differ from exhaustive search")
            rows.append(dict(condition=case, round=round_number, verifier=name,
                             ms_per_query=elapsed_ms / len(queries)))
        verifiers.reverse()
    return rows


def summary_metrics(truth, counts, timings):
    truth_pairs = 0
    positive_queries = 0
    for matches in truth:
        truth_pairs += len(matches)
        if matches:
            positive_queries += 1

    builds = []
    per_query = []
    totals = []
    for trial in timings:
        builds.append(trial["build_ms"])
        per_query.append(trial["ms_per_query"])
        totals.append(trial["build_ms"] + trial["batch_ms"])
    return dict(truth_pairs=truth_pairs, positive_queries=positive_queries, mismatched_queries=0,
                recall=1.0 if truth_pairs else "", mean_verifier_calls=sum(counts) / len(truth),
                median_build_ms=median(builds), median_ms_per_query=median(per_query),
                median_build_plus_batch_ms=median(totals))


def compare(project, output, repeats):
    # Use the search functions and inputs from the checkout selected by --project.
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(project))
    import main as search

    trials = []
    summaries = []
    details = []
    controls = []
    commit = subprocess.check_output(["git", "-C", str(project), "rev-parse", "HEAD"], text=True)
    metadata = {
        "python": sys.version,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "repeats": repeats,
        "inputs": {},
        "versions": {"pyrepseq": version("pyrepseq"), "rapidfuzz": version("rapidfuzz")},
        "hash_seed": os.getenv("PYTHONHASHSEED"),
        "project_commit": commit.strip(),
    }
    orders = list(permutations(METHODS))  # All six possible orders of three methods.

    for case, reference_file, query_file, d, k, strategy in conditions():
        for name in (reference_file, query_file):
            path = project / "data" / name
            metadata["inputs"][name] = hashlib.sha256(path.read_bytes()).hexdigest()
        references = search.read_sequences(project / "data" / reference_file, "reference_id")
        query_map = search.read_sequences(project / "data" / query_file, "query_id")
        query_ids = list(query_map)
        queries = list(query_map.values())

        # Pseudocode: Compute the expected matches once. For each round, run
        # the three methods on the same input in the next order from the list.
        print(f"{case}: computing exhaustive truth for {len(queries)} queries", flush=True)
        truth = search_batch("exhaustive", search, None, references, queries, d, strategy)
        case_trials = {"exhaustive": [], "project_index": [], "symdel": []}
        for rep in range(repeats):
            order = orders[rep % len(orders)]
            for position, method in enumerate(order, start=1):
                build_ms, batch_ms = run_trial(
                    method, search, references, queries, query_ids, truth, d, k, strategy)
                row = dict(condition=case, method=method, round=rep + 1, position=position,
                           build_ms=build_ms, batch_ms=batch_ms, ms_per_query=batch_ms / len(queries),
                           mismatched_queries=0)
                trials.append(row)
                case_trials[method].append(row)
            print(f"{case}: validated timing round {rep + 1}/{repeats}", flush=True)

        # Pseudocode: Outside the timing trials, measure memory during a fresh
        # build and count the candidates verified for each query.
        for method in METHODS:
            gc.collect()
            tracemalloc.start()
            try:
                index = build_index(method, search, references, k, d)
                _, peak_bytes = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()
            counts = count_candidates(method, index, references, queries, truth, d, strategy)
            if method == "symdel":
                controls.extend(verifier_control(case, search, index, queries, truth, d, repeats))
            del index
            for i, query_id in enumerate(query_ids):
                details.append(dict(condition=case, method=method, query_id=query_id,
                                    truth_matches=len(truth[i]), verifier_calls=counts[i],
                                    agrees_all_ids_and_distances=True))
            summary = dict(condition=case, references=len(references), queries=len(queries),
                           d=d, k="", strategy="", method=method)
            if method == "project_index":
                summary["k"] = k
                summary["strategy"] = strategy
            summary.update(summary_metrics(truth, counts, case_trials[method]))
            summary["build_peak_python_mib"] = ""
            if method != "exhaustive":
                summary["build_peak_python_mib"] = peak_bytes / (1024 * 1024)
            summaries.append(summary)
        write_csv(output / "trials.csv", trials)
        write_csv(output / "summary.csv", summaries)
        write_csv(output / "query_checks.csv", details)
        write_csv(output / "symdel_verifier_control.csv", controls)
        (output / "environment.json").write_text(json.dumps(metadata, indent=2) + "\n")
        print(f"{case}: diagnostics and results saved", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, default=Path(__file__).resolve().parent,
                        help="TCR_Search checkout containing the inputs and project algorithms")
    parser.add_argument("--out", type=Path, required=True, help="New directory for result files")
    parser.add_argument("--repeats", type=int, default=6)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    args.out.mkdir(parents=True, exist_ok=False)
    compare(args.project.resolve(), args.out, args.repeats)

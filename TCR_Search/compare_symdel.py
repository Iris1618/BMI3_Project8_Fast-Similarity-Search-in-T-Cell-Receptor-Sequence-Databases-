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
    for size in (1000, 10000, 100000):
        yield (f"real_{size}", f"real/reference_n{size}.tsv",
               "real/queries.tsv", 1, 4, "prefix")
    folder = "synthetic/similar_sequences"
    for d in (1, 2):
        yield (f"synthetic_d{d}", f"{folder}/reference.tsv",
               f"{folder}/queries.tsv", d, 3, "spread")


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def compare(project, output, repeats):
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(project))
    from main import indexed_matches
    from tcr_search.data_input import read_sequences
    from tcr_search.exhaustive_search import exhaustive_matches
    from tcr_search.inverted_index import InvertedIndex
    from tcr_search.verification import verify

    trials, summaries, details, controls = [], [], [], []
    metadata = dict(python=sys.version, platform=platform.platform(),
                    machine=platform.machine(), repeats=repeats, inputs={},
                    versions={p: version(p) for p in ("pyrepseq", "rapidfuzz")},
                    hash_seed=os.getenv("PYTHONHASHSEED"),
                    project_commit=subprocess.check_output(
                        ["git", "-C", str(project), "rev-parse", "HEAD"], text=True).strip())
    orders = list(permutations(METHODS))
    for case, reference_file, query_file, d, k, strategy in conditions():
        for name in (reference_file, query_file):
            path = project / "data" / name
            metadata["inputs"][name] = hashlib.sha256(path.read_bytes()).hexdigest()
        references = read_sequences(project / "data" / reference_file, "reference_id")
        query_map = read_sequences(project / "data" / query_file, "query_id")
        queries = list(query_map.values())
        query_ids = list(query_map)

        def build(method):
            if method == "project_index":
                return InvertedIndex(references, k)
            if method == "symdel":
                # Include both the API's sequence array and the reference-ID mapping.
                return SymdelDB(list(references.values()), d), list(references)
            return None

        def query_batch(method, index, query_strings, **symdel_options):
            if method == "exhaustive":
                return [exhaustive_matches(q, references, d) for q in query_strings]
            if method == "project_index":
                return [indexed_matches(index, q, d, strategy) for q in query_strings]
            db, reference_ids = index
            result = [{} for _ in query_strings]
            for r, q, dist in db.lookup(query_strings, output_type="triplets", **symdel_options):
                rid = reference_ids[r]
                if rid in result[q]:
                    raise ValueError("Duplicate reference ID returned for a single query")
                result[q][rid] = dist
            return result

        print(f"{case}: computing exhaustive truth for {len(queries)} queries", flush=True)
        truth = query_batch("exhaustive", None, queries)
        truth_count = sum(map(len, truth))
        for rep in range(repeats):
            # A method occupies each position twice per complete block of six rounds.
            for position, method in enumerate(orders[rep % len(orders)], start=1):
                gc.collect()
                t0 = time.perf_counter_ns()
                index = build(method)
                build_ms = (time.perf_counter_ns() - t0) / 1e6 if method != "exhaustive" else 0.0
                query_batch(method, index, queries[:1])
                t0 = time.perf_counter_ns()
                found = query_batch(method, index, queries)
                query_ms = (time.perf_counter_ns() - t0) / 1e6
                for qid, got, expected in zip(query_ids, found, truth, strict=True):
                    if got != expected:
                        raise ValueError(f"{case}/{method}/{qid}: {got!r} != {expected!r}")
                trials.append(dict(condition=case, method=method, round=rep + 1,
                                   position=position, build_ms=build_ms, batch_ms=query_ms,
                                   ms_per_query=query_ms/len(queries), mismatched_queries=0))
                del found, index
            print(f"{case}: validated timing round {rep + 1}/{repeats}", flush=True)

        for method in METHODS:
            gc.collect()
            tracemalloc.start()
            index = build(method)
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            calls = []
            if method == "exhaustive":
                lengths = [len(s) for s in references.values()]
                calls = [sum(abs(len(q) - n) <= d for n in lengths) for q in queries]
            elif method == "project_index":
                calls = [len(index.generate_candidates(q, d, strategy).candidate_ids)
                         for q in queries]
            else:
                # Untimed diagnostic using the same verifier as SymdelDB's default.
                db, reference_ids = index
                for q, expected in zip(queries, truth, strict=True):
                    count = 0

                    def counting_distance(a, b):
                        nonlocal count
                        count += 1
                        return levenshtein(a, b)

                    hits = db.lookup([q], custom_distance=counting_distance,
                                     max_custom_distance=d, output_type="triplets")
                    if {reference_ids[r]: dist for r, _, dist in hits} != expected:
                        raise ValueError("Counting hook disagrees with exhaustive truth")
                    calls.append(count)
                # Repeat the same lookup with each verifier on the same Symdel index.
                def project_distance(a, b):
                    distance = verify(a, b, d)
                    return d + 1 if distance is None else distance

                options = {"rapidfuzz": {},
                           "project_dp": {"custom_distance": project_distance,
                                          "max_custom_distance": d}}
                for opts in options.values():
                    query_batch(method, index, queries[:1], **opts)
                for rep in range(repeats):
                    order = list(options) if rep % 2 == 0 else list(reversed(options))
                    for verifier in order:
                        t0 = time.perf_counter_ns()
                        checked = query_batch(method, index, queries, **options[verifier])
                        elapsed = time.perf_counter_ns() - t0
                        if checked != truth:
                            raise ValueError("Verifier control disagrees with exhaustive truth")
                        controls.append(dict(condition=case, round=rep + 1, verifier=verifier,
                                             ms_per_query=elapsed / 1e6 / len(queries)))
                        del checked
                del db, reference_ids
            del index
            for qid, hits, count in zip(query_ids, truth, calls, strict=True):
                details.append(dict(condition=case, method=method, query_id=qid,
                                    truth_matches=len(hits), verifier_calls=count,
                                    agrees_all_ids_and_distances=True))
            rows = [r for r in trials if r["condition"] == case and r["method"] == method]
            summaries.append(dict(condition=case, references=len(references), queries=len(queries),
                                  d=d, k=k if method == "project_index" else "",
                                  strategy=strategy if method == "project_index" else "",
                                  method=method, truth_pairs=truth_count,
                                  positive_queries=sum(bool(hits) for hits in truth),
                                  mismatched_queries=0, recall=1.0 if truth_count else "",
                                  mean_verifier_calls=sum(calls)/len(queries),
                                  median_build_ms=median(r["build_ms"] for r in rows),
                                  median_ms_per_query=median(r["ms_per_query"] for r in rows),
                                  median_build_plus_batch_ms=median(
                                      r["build_ms"] + r["batch_ms"] for r in rows),
                                  build_peak_python_mib=peak / 2**20 if method != "exhaustive" else ""))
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

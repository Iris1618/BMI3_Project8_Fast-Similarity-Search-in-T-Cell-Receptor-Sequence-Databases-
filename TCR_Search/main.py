"""Run indexed/exhaustive search and compare their performance."""

import argparse
import json
import sys
from pathlib import Path

# Do not create __pycache__ when importing the project modules.
sys.dont_write_bytecode = True

from tcr_search.benchmark import COMPARISONS, benchmark, memory_comparison, summarize_benchmarks, validation_rows, write_csv
from tcr_search.data_input import STRATEGIES, read_annotations, read_records, read_sequences
from tcr_search.exhaustive_search import exhaustive_matches
from tcr_search.inverted_index import InvertedIndex
from tcr_search.verification import verify

PROJECT_ROOT = Path(__file__).resolve().parent
RESULTS = PROJECT_ROOT / "results"


def indexed_matches(index, query, d, strategy="spread"):
    """Return verified matches from the index candidates."""
    candidates = index.generate_candidates(query, d, strategy)
    matches = {}
    for reference_id in candidates.candidate_ids:
        distance = verify(query, index.references[reference_id], d)
        if distance is not None:
            matches[reference_id] = distance
    return matches


def integer_at_least(minimum):
    """Check the lower bound of an integer command-line argument."""
    def parse(value):
        parsed = int(value)
        if parsed < minimum:
            raise argparse.ArgumentTypeError(f"must be an integer >= {minimum}")
        return parsed
    return parse


def build_parser():
    parser = argparse.ArgumentParser(
        description="Search TCR sequences within an inclusive edit-distance threshold.",
        epilog="Choose a command, then specify --reference and --queries. Use search --help for details.",
    )
    commands = parser.add_subparsers(dest="command", required=True)
    summary = commands.add_parser("summarize", help="combine saved benchmark reports into one CSV")
    summary.add_argument("--input-dir", type=Path, required=True, help="directory of benchmark CSV/metadata pairs")
    summary.add_argument("--output", type=Path, required=True, help="new summary CSV; existing files are not overwritten")
    summary.add_argument("--vary", choices=COMPARISONS, default="gqe")

    report = commands.add_parser("report", help="draw figures and generate an HTML report from saved benchmarks")
    report.add_argument("--input-dir", type=Path, required=True, help="results directory, or one experiment directory")
    report.add_argument("--output-dir", type=Path, required=True, help="new or empty directory for the report and figures")

    # These commands share the input and distance arguments.
    for name in ("search", "validate", "benchmark", "memory"):
        command = commands.add_parser(name)
        nargs = "+" if name == "benchmark" else None
        command.add_argument("--reference", type=Path, required=True,
                             nargs=nargs,
                             help="reference TSV; benchmark accepts one or more files")
        command.add_argument("--queries", type=Path, required=True,
                             nargs=nargs,
                             help="query TSV; length comparisons accept multiple files with one shared reference")
        command.add_argument("--d", "--distance", type=integer_at_least(0),
                             nargs=nargs,
                             default=[1] if name == "benchmark" else 1)
        command.add_argument("--k", type=integer_at_least(1),
                             nargs=nargs,
                             default=[3] if name == "benchmark" else 3)
        command.add_argument("--strategy", choices=STRATEGIES, nargs=nargs,
                             default=["spread"] if name == "benchmark" else "spread",
                             help="seed placement; multiple values require --vary strategy or parameters")
        command.add_argument("--limit", type=integer_at_least(1))
        outputs = command.add_mutually_exclusive_group()
        outputs.add_argument("--output", type=Path, help="new output file; existing files are not overwritten")
        if name == "search":
            command.add_argument("--method", choices=("indexed", "exhaustive"), default="indexed")
            command.add_argument(
                "--annotations", type=Path,
                help="annotation JSONL or JSONL.gz; defaults to annotations.jsonl.gz or "
                     "annotations.jsonl beside the reference TSV when present",
            )
        if name == "benchmark":
            outputs.add_argument("--output-dir", type=Path,
                                 help="empty directory for benchmark reports and an automatic summary.csv")
            command.add_argument("--repeats", type=integer_at_least(2), default=5)
            command.add_argument("--metadata", type=Path)
            command.add_argument("--expected", type=Path,
                                 help="JSON with predefined matches for controlled queries; checked before timing")
            command.add_argument("--vary", choices=COMPARISONS, default="gqe",
                                 help="condition to vary; parameters compares k x strategy at one fixed distance")
    return parser


def prepare_outputs(paths):
    """Check all output paths before creating their parent directories."""
    resolved = [path.resolve() for path in paths]
    if len(resolved) != len(set(resolved)):
        raise ValueError("output paths must be different")
    for path in paths:
        if path.exists() or path.is_symlink():
            raise ValueError(f"output already exists: {path}; choose a new --output path")
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)


def run_benchmarks(args):
    """Run one comparison, keeping inputs and non-varied settings fixed."""
    query_length_comparison = args.vary == "length" and len(args.reference) == 1
    if not query_length_comparison and len(args.queries) not in (1, len(args.reference)):
        raise ValueError("provide one shared query file, or one per reference in matching order")
    if args.vary == "length" and not query_length_comparison and len(args.queries) != len(args.reference):
        raise ValueError("length comparisons require one query file per reference, in matching order")
    if len(args.queries) > 1 and args.vary != "length":
        raise ValueError("multiple query files are only used with --vary length")
    if len(args.reference) > 1 and args.vary not in ("gqe", "size", "length"):
        raise ValueError("use one reference file when varying distance or seed settings")
    for values, comparison in ((args.d, "distance"), (args.k, "seed_length"),
                               (args.strategy, "strategy")):
        joint_parameter = args.vary == "parameters" and comparison in ("seed_length", "strategy")
        if len(values) > 1 and args.vary != comparison and not joint_parameter:
            raise ValueError(f"multiple {comparison} values require --vary {comparison}"
                             + (" or parameters" if comparison != "distance" else ""))
    reference_files = args.reference * len(args.queries) if query_length_comparison else args.reference
    query_files = args.queries if len(args.queries) > 1 else args.queries * len(reference_files)
    run_count = len(reference_files) * len(args.d) * len(args.k) * len(args.strategy)
    if run_count > 1 and args.output_dir is None:
        raise ValueError("multiple benchmark runs require --output-dir")
    if args.output_dir is not None and args.metadata is not None:
        raise ValueError("--metadata is only used with a single --output file")
    if args.output_dir is not None and args.output_dir.exists() and any(args.output_dir.iterdir()):
        raise ValueError("output directory must be empty; choose a new --output-dir")
    expected = None
    if args.expected is not None:
        with args.expected.open(encoding="utf-8-sig") as file:
            expected = json.load(file)
        if not isinstance(expected, dict):
            raise ValueError("expected matches must be a JSON object")

    # Load each distinct input once, including references shared by query groups.
    databases = {path: read_sequences(path, "reference_id") for path in dict.fromkeys(reference_files)}
    query_sets = {path: read_sequences(path, "query_id") for path in dict.fromkeys(query_files)}
    if args.limit is not None:
        query_sets = {path: dict(list(queries.items())[:args.limit])
                      for path, queries in query_sets.items()}
    if any(not records for records in [*databases.values(), *query_sets.values()]):
        raise ValueError("reference and query files must not be empty")
    if args.vary != "size" and len({len(references) for references in databases.values()}) > 1:
        raise ValueError("reference files must have the same size for a batch summary")
    if len({len(queries) for queries in query_sets.values()}) > 1:
        raise ValueError("query files must have the same number of queries")
    query_lengths = {}
    if query_length_comparison:
        for path, queries in query_sets.items():
            lengths = set(map(len, queries.values()))
            if len(lengths) != 1:
                raise ValueError("query-length comparisons require one fixed length per query file")
            query_lengths[path] = lengths.pop()

    # Check every output path before starting the benchmarks.
    runs = [(reference, query, d, k, strategy)
            for reference, query in zip(reference_files, query_files)
            for d in args.d for k in args.k for strategy in args.strategy]
    if args.output_dir is not None:
        output_files = []
        for reference, query, d, k, strategy in runs:
            name = reference.stem.removeprefix("reference_")
            if args.vary == "length":
                name = f"length{query_lengths[query]}" if query_length_comparison else reference.parent.name
            elif args.vary == "distance":
                name = f"d{d}"
            elif args.vary == "seed_length":
                name = f"k{k}"
            elif args.vary == "strategy":
                name = strategy
            elif args.vary == "parameters":
                name = f"k{k}_{strategy}"
            output_files.append(args.output_dir / (name + ".csv"))
    else:
        output_files = [args.output if args.output is not None else RESULTS / "benchmark.csv"]
    metadata_files = [args.metadata if args.metadata is not None else
                      path.with_name(path.stem + ".metadata.json") for path in output_files]
    summary_file = args.output_dir / "summary.csv" if args.output_dir is not None else None
    prepare_outputs(output_files + metadata_files + ([summary_file] if summary_file else []))

    for (reference_path, query_path, d, k, strategy), output, metadata_path in zip(
            runs, output_files, metadata_files):
        metadata, rows = benchmark(databases[reference_path], query_sets[query_path], d, k,
                                   args.repeats, indexed_matches, strategy, expected)
        metadata.update(reference_path=str(reference_path.resolve()), query_path=str(query_path.resolve()))
        if args.expected is not None:
            metadata["expected_path"] = str(args.expected.resolve())
        if query_length_comparison:
            metadata["length_variable"] = "query"
        write_csv(output, rows)
        with metadata_path.open("x", encoding="utf-8") as handle:
            json.dump(metadata, handle, indent=2, ensure_ascii=False)
            handle.write("\n")
        print(f"Benchmark results: {output}; metadata: {metadata_path}")

    if summary_file is not None:
        write_csv(summary_file, summarize_benchmarks(args.output_dir, args.vary))
        print(f"Summary: {summary_file}")
    return 0


def run_search(args, references, query_records, annotations):
    """Build the index once, search every query, and output matching records."""
    index = InvertedIndex(references, args.k) if args.method == "indexed" else None
    output = sys.stdout
    if args.output is not None:
        prepare_outputs([args.output])
        output = args.output.open("x", encoding="utf-8", newline="\n")
    total_matches = 0
    try:
        for query_id, record in query_records.items():
            query = record["sequence"]
            if index is not None:
                matches = indexed_matches(index, query, args.d, args.strategy)
            else:
                matches = exhaustive_matches(query, references, args.d)
            row = {
                "query_id": query_id,
                "query_sequence": query,
                "query_metadata": {key: value for key, value in record.items()
                                   if key not in ("query_id", "sequence")},
                "matches": [
                    {"reference_id": rid, "sequence": references[rid],
                     "distance": matches[rid], "annotations": annotations.get(rid, [])}
                    for rid in sorted(matches)
                ],
            }
            total_matches += len(matches)
            print(json.dumps(row, ensure_ascii=False), file=output)
    finally:
        if output is not sys.stdout:
            output.close()
    print(f"method={args.method}; references={len(references)}; "
          f"queries={len(query_records)}; matches={total_matches}", file=sys.stderr)
    return 0


def main(argv=None):
    parser = build_parser()
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        parser.print_help()
        return 0
    args = parser.parse_args(argv)
    try:
        if args.command == "report":
            from tcr_search.report_generation import generate_report
            output = generate_report(args.input_dir, args.output_dir)
            print(f"Report: {output}")
            return 0
        if args.command == "summarize":
            rows = summarize_benchmarks(args.input_dir, args.vary)
            prepare_outputs([args.output])
            write_csv(args.output, rows)
            print(f"Summarized {len(rows)} benchmark runs: {args.output}")
            return 0
        if args.command == "benchmark":
            return run_benchmarks(args)
        references = read_sequences(args.reference, "reference_id")
        query_records = read_records(args.queries, "query_id")
        if args.limit is not None:
            query_records = dict(list(query_records.items())[:args.limit])
        if not references or not query_records:
            raise ValueError("reference and query files must not be empty")
        if args.command == "search":
            # Prefer the compressed annotations when both formats exist.
            annotations_path = args.annotations
            if annotations_path is None:
                for name in ("annotations.jsonl.gz", "annotations.jsonl"):
                    path = args.reference.parent / name
                    if path.is_file():
                        annotations_path = path
                        break
            if annotations_path is None:
                annotations = {}
            else:
                annotations = read_annotations(annotations_path, references)
            return run_search(args, references, query_records, annotations)

        queries = {qid: record["sequence"] for qid, record in query_records.items()}

        output = args.output if args.output is not None else RESULTS / f"{args.command}.csv"
        # Validation and memory comparison share the same CSV output steps.
        prepare_outputs([output])
        if args.command == "validate":
            rows = validation_rows(references, queries, InvertedIndex(references, args.k),
                                   args.d, indexed_matches, args.strategy)
        else:
            rows = memory_comparison(references, queries, args.d, args.k,
                                     indexed_matches, args.strategy)
        write_csv(output, rows)

        if args.command == "validate":
            failures = sum(not row["match"] for row in rows)
            print(f"Checked {len(rows)} comparisons; mismatches: {failures}. Details: {output}")
            return 1 if failures else 0

        print(f"Memory results: {output} (incremental Python allocations; not process RSS)")
        return 0

    except (OSError, ValueError) as error:
        parser.exit(2, f"error: {error}\n")
    except KeyboardInterrupt:
        print("\nCancelled.", file=sys.stderr)
        return 130


if __name__ == "__main__":
    raise SystemExit(main())

"""Prepare synthetic data for the query-length, GQE and distance experiments."""

import argparse
from pathlib import Path
import random

try:
    from ..tcr_search.data_input import read_records, read_sequences
    from ..tcr_search.verification import verify
except ImportError:
    # Support running from inside TCR_Search with -m data_preparation.
    from tcr_search.data_input import read_records, read_sequences
    from tcr_search.verification import verify
from .common import (
    AMINO_ACIDS, QUERY_FIELDS, REFERENCE_FIELDS, query_row, sequence_id, write_json, write_tsv,
)

MOTIF = "GQE"


def make_pool(length, size, motif, present, rng):
    sequences = []
    seen = set()
    motif_start = (length - len(motif)) // 2
    for attempt in range(max(10000, size * 1000)):
        letters = ["C"]
        for position in range(length - 2):
            letters.append(rng.choice(AMINO_ACIDS))
        letters.append("F")
        sequence = "".join(letters)

        if present:
            sequence = sequence[:motif_start] + motif + sequence[motif_start + len(motif):]
        if (motif in sequence) != present:
            continue
        if sequence in seen:
            continue
        seen.add(sequence)
        sequences.append(sequence)
        if len(sequences) == size:
            return sequences
    raise ValueError("Too few distinct sequences for these size, length and motif settings")


def query_types(max_edits):
    """List the query types and edit counts for one template."""
    operations = [("exact_copy", 0)]
    for operation in ("substitution", "insertion", "deletion"):
        for count in range(1, max_edits + 1):
            operations.append((operation, count))
    return operations


def edit_sequence(source, operation, count, rng):
    """Return the edited sequence and its verified distance to the source."""
    for attempt in range(100):
        sequence = source
        if operation == "substitution":
            for position in rng.sample(range(1, len(source) - 1), count):
                letter = rng.choice(AMINO_ACIDS.replace(sequence[position], ""))
                sequence = sequence[:position] + letter + sequence[position + 1:]
        elif operation == "insertion":
            for _ in range(count):
                position = rng.randrange(1, len(sequence))
                letter = rng.choice(AMINO_ACIDS)
                sequence = sequence[:position] + letter + sequence[position:]
        elif operation == "deletion":
            for _ in range(count):
                position = rng.randrange(1, len(sequence) - 1)
                sequence = sequence[:position] + sequence[position + 1:]

        # The minimum distance can be smaller than the number of edits made.
        distance = verify(source, sequence, count)
        if distance == count:
            return sequence, distance
    raise ValueError("Could not produce a query at the requested source distance")


def write_queries(directory, references, pools, args, length):
    """Make equal-sized groups at the final query length."""
    rng = random.Random(args.seed + length * 10 + 3)
    cases = [("exact_copy", 0, length)]
    for distance in range(1, args.max_edits + 1):
        cases.append(("substitution", distance, length))
    if args.max_edits > 0:
        cases.append(("insertion", 1, length - 1))
        cases.append(("deletion", 1, length + 1))
    cases.append(("no_match", None, None))

    queries = []
    seen = set()
    for category, count, source_length in cases:
        for _ in range(args.anchors):
            for attempt in range(500):
                if category == "no_match":
                    source = None
                    sequence = make_pool(length, 1, MOTIF, False, rng)[0]
                else:
                    source = rng.choice(pools[source_length])
                    sequence, distance = edit_sequence(source, category, count, rng)

                if sequence in seen or MOTIF in sequence:
                    continue
                # Only the named template may match. For a negative, check every reference.
                if any(verify(sequence, other, args.max_edits) is not None
                       for other in references if other != source):
                    continue
                break
            else:
                raise ValueError(f"Could not generate enough length-{length} {category} queries")

            seen.add(sequence)
            query_id = f"LEN{length}_Q{len(queries) + 1:03d}"
            if source is None:
                row = query_row(query_id, sequence, category)
            else:
                row = query_row(query_id, sequence, category, source_id=references[source],
                                source=source, edits=count, distance=distance)
            queries.append(row)
    write_tsv(directory / f"queries_len{length}.tsv", QUERY_FIELDS, queries)


def write_length_experiment(directory, args):
    rng = random.Random(args.seed)
    # Include neighbors on either side of each query length for thresholds up to 3.
    padding = max(3, args.max_edits)
    lengths = range(max(3, min(args.lengths) - padding), max(args.lengths) + padding + 1)
    per_length, remainder = divmod(args.size, len(lengths))
    pools = {}
    sequences = []
    for i, length in enumerate(lengths):
        number = per_length + int(i < remainder)
        if not number:
            continue
        if number > 20 ** (length - 2):
            raise ValueError(f"Too many distinct length-{length} references requested")
        pools[length] = make_pool(length, number, MOTIF, False, rng)
        sequences.extend(pools[length])

    for length in args.lengths:
        if len(pools.get(length, [])) < args.anchors:
            raise ValueError(f"Too few length-{length} templates. Increase --size or lower --anchors")
        if args.max_edits and (length - 1 not in pools or length + 1 not in pools):
            raise ValueError("Increase --size to provide templates for insertions and deletions")

    rng.shuffle(sequences)
    references = save_references(directory / "reference.tsv", sequences)
    for length in args.lengths:
        write_queries(directory, references, pools, args, length)


def make_probes(output, length, sources, existing, args):
    if args.probe_count == 0:
        return
    motif_start = (length - len(MOTIF)) // 2
    templates = []
    for source in sources:
        if source.count(MOTIF) == 1:
            templates.append(source)
    templates.sort()
    rng = random.Random(args.probe_seed + length)
    rng.shuffle(templates)
    queries = []
    if not templates:
        raise ValueError("No shared GQE templates. Increase the size or motif percentage")

    # A 0.6% library has only six GQE templates at size 1,000.
    # Reuse templates in turn, while keeping all query sequences distinct.
    for number in range(args.probe_count):
        source = templates[number % len(templates)]
        options = []
        for position in range(1, length - 1):
            if motif_start <= position < motif_start + len(MOTIF):
                continue
            for letter in AMINO_ACIDS:
                if letter == source[position]:
                    continue
                query = source[:position] + letter + source[position + 1:]
                if query in existing or query.count(MOTIF) != 1:
                    continue
                options.append(query)
        if not options:
            continue
        query = rng.choice(options)
        existing.add(query)
        query_id = f"GQE_L{length:02d}_Q{len(queries) + 1:02d}"
        row = query_row(query_id, query, "motif_probe", source_id=sequence_id("SYN_", source),
                        source=source, edits=1, distance=1)
        queries.append(row)
        if len(queries) == args.probe_count:
            write_tsv(output / f"length{length}_gqe_frequency" / "queries_gqe.tsv", QUERY_FIELDS, queries)
            return
    raise ValueError("Too few distinct GQE queries. Reduce --probe-count or increase --size")


def save_references(path, sequences):
    references = {}
    rows = []
    used_ids = set()
    for sequence in sequences:
        reference_id = sequence_id("SYN_", sequence)
        if reference_id in used_ids:
            raise ValueError("Duplicate reference ID or sequence")
        used_ids.add(reference_id)
        references[sequence] = reference_id
        rows.append({"reference_id": reference_id, "sequence": sequence})
    write_tsv(path, REFERENCE_FIELDS, rows)
    return references


def write_similar_sequences(directory, source_dir, args):
    """Add ten neighbors per exact-copy template, preserving size and lengths."""
    length = args.lengths[len(args.lengths) // 2]
    query_path = source_dir / f"queries_len{length}.tsv"
    references = read_sequences(source_dir / "reference.tsv", "reference_id")
    queries = list(read_records(query_path, "query_id").values())
    templates = [row for row in queries if row["category"] == "exact_copy"]
    sources = {row["source_id"] for row in queries}
    negatives = [row["sequence"] for row in queries if row["category"] == "no_match"]
    backgrounds = [rid for rid, sequence in references.items()
                   if len(sequence) == length and rid not in sources]
    if len(backgrounds) < 10 * len(templates):
        raise ValueError("Too few unused references for neighbors; increase size or reduce anchors")

    rng = random.Random(args.seed + length * 10 + 4)
    seen = set(references.values()) | {row["sequence"] for row in queries}
    neighbors = []
    expected = {}
    for row in templates:
        template = row["sequence"]
        matches = {row["source_id"]: 0}
        options = [template[:i] + letter + template[i + 1:]
                   for i in range(1, length - 1) for letter in AMINO_ACIDS
                   if letter != template[i]]
        rng.shuffle(options)
        count = 0
        for sequence in options:
            if sequence in seen or MOTIF in sequence:
                continue
            if any(verify(sequence, query, args.max_edits) is not None for query in negatives):
                continue
            neighbors.append(sequence)
            matches[sequence_id("SYN_", sequence)] = 1
            seen.add(sequence)
            count += 1
            if count == 10:
                break
        if count < 10:
            raise ValueError("Too few distinct single-substitution neighbors")
        expected[row["query_id"]] = matches

    # Replace only unused, equal-length backgrounds; keep every query source.
    removed = set(rng.sample(backgrounds, len(neighbors)))
    sequences = [sequence for rid, sequence in references.items() if rid not in removed]
    sequences.extend(neighbors)
    rng.shuffle(sequences)
    references = save_references(directory / "reference.tsv", sequences)
    # Predefined answers apply through d=4; reject any extra background matches.
    for row in templates:
        matches = expected[row["query_id"]]
        if any(verify(row["sequence"], sequence, 4) is not None
               for sequence, rid in references.items() if rid not in matches):
            raise ValueError("Unexpected background match within distance 4; choose another seed")
    (directory / "queries.tsv").write_bytes(query_path.read_bytes())
    write_json(directory / "expected_matches.json", {"max_distance": 4, "queries": expected})


def write_gqe_experiment(output, args):
    length = args.gqe_length
    absent_rng = random.Random(args.seed + length * 10)
    absent = make_pool(length, args.size, MOTIF, False, absent_rng)
    present_rng = random.Random(args.seed + length * 10 + 1)
    present = make_pool(length, args.size, MOTIF, True, present_rng)
    directory = output / f"length{length}_gqe_frequency"
    motif_counts = []
    for percentage in args.motif_percentages:
        motif_count = round(args.size * percentage / 100)
        motif_counts.append(motif_count)
        sequences = absent[:args.size - motif_count] + present[:motif_count]
        shuffle_rng = random.Random(args.seed + length * 10 + 2)
        shuffle_rng.shuffle(sequences)
        label = f"{percentage:g}".replace(".", "p")
        save_references(directory / f"reference_gqe_{label}pct.tsv", sequences)

    positive_counts = []
    for count in motif_counts:
        if count > 0:
            positive_counts.append(count)
    shared_count = min(positive_counts) if positive_counts else 0
    existing = set(absent)
    existing.update(present[:max(motif_counts)])
    make_probes(output, length, present[:shared_count], existing, args)


def prepare(args, output):
    write_length_experiment(output / "query_length_comparison", args)
    write_gqe_experiment(output, args)
    write_similar_sequences(output / "similar_sequences", output / "query_length_comparison", args)
    print("Created query-length, GQE-frequency and distance-threshold inputs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    parser.add_argument("--size", type=int, default=1000)
    parser.add_argument("--lengths", nargs="+", type=int, default=[13, 14, 17], help="Final query lengths")
    parser.add_argument("--gqe-length", type=int, help="GQE experiment length; defaults to the middle requested length")
    parser.add_argument("--motif-percentages", nargs="+", type=float, default=[0.0, 0.6, 6.0])
    parser.add_argument("--anchors", type=int, default=5, help="Queries per case at each length")
    parser.add_argument("--max-edits", type=int, default=2, help="Distance threshold for the query-length experiment")
    parser.add_argument("--probe-count", type=int, default=30)
    parser.add_argument("--seed", type=int, default=20262111)
    parser.add_argument("--probe-seed", type=int, default=20261113)
    args = parser.parse_args()
    args.lengths = sorted(set(args.lengths))
    args.motif_percentages = sorted(set(args.motif_percentages))
    if args.gqe_length is None:
        args.gqe_length = args.lengths[len(args.lengths) // 2]
    if args.gqe_length not in args.lengths:
        parser.error("GQE length must be one of --lengths")

    if args.size < 1 or not 1 <= args.anchors <= args.size:
        parser.error("Size and anchors must be positive, and anchors must fit in the library")
    if args.probe_count < 0:
        parser.error("Probe count must be nonnegative")
    if min(args.lengths) < 6:
        parser.error("Lengths must be at least 6 to fit GQE and the C/F ends")
    if not 0 <= args.max_edits <= min(args.lengths) - 2:
        parser.error("Requested edits must fit the interior of the shortest sequence")
    # Each free position has 20 choices: do not request more than the pool can hold.
    if args.size > 20 ** (args.gqe_length - len(MOTIF) - 2):
        parser.error("Size exceeds the possible distinct motif sequences at the GQE experiment length")
    has_positive_library = False
    for percentage in args.motif_percentages:
        if not 0 <= percentage <= 100:
            parser.error("Percentages must be between 0 and 100")
        motif_count = round(args.size * percentage / 100)
        if motif_count > 0:
            has_positive_library = True
    if args.probe_count > 0 and not has_positive_library:
        parser.error("Motif probes require a library with positive motif percentage")
    if args.out.exists() or args.out.is_symlink():
        parser.error("Output directory exists. Choose a new --out directory")
    try:
        prepare(args, args.out)
    except (OSError, ValueError) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    main()

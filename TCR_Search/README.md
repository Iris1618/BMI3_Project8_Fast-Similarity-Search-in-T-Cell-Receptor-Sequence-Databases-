# TCR Similarity Search

Requires Python 3.10 or newer. The project's indexed and exhaustive methods use the standard library.
Run the commands below from TCR_Search/.

## Data structure

```text
data_preparation/
├── prepare_real.py
├── prepare_synthetic.py
├── common.py
└── README.md
data/
├── README.md
├── real/
│   ├── annotations.jsonl.gz
│   ├── queries.tsv
│   ├── reference_all.tsv
│   ├── reference_n1000.tsv
│   ├── reference_n10000.tsv
│   └── reference_n100000.tsv
└── synthetic/
    ├── length14_gqe_frequency/
    │   ├── queries_gqe.tsv
    │   ├── reference_gqe_0pct.tsv
    │   ├── reference_gqe_0p6pct.tsv
    │   └── reference_gqe_6pct.tsv
    ├── query_length_comparison/
    │   ├── reference.tsv
    │   ├── queries_len13.tsv
    │   ├── queries_len14.tsv
    │   └── queries_len17.tsv
    └── similar_sequences/  # reference.tsv and queries.tsv
```

See the [data README](data/README.md) for sources, cleaning rules, file counts,
fields, query construction and generation settings.

## Run

With no arguments, search the shared reference using the 30 length-14 queries, d=1 and k=3.

```bash
python3 main.py
```

### External search method (Pyrepseq SymdelDB)

Install Pyrepseq in the Python environment used to run the following commands.
From `TCR_Search/`, search the 100,000-reference subset at edit distance 1:

```bash
python3 -m pip install pyrepseq==1.6
python3 main.py search --method symdel --d 1 --reference data/real/reference_n100000.tsv --queries data/real/queries.tsv --output results/symdel_n100000.jsonl
```

Use `--method exhaustive` with the same inputs and a different output filename
to compare all match IDs and distances. Each method writes one JSONL record
per query, including an empty match list for a query with no neighbors.

**Pseudocode**

```text
Read the reference and query TSV files, preserving their IDs in input order.
Build one SymdelDB index from the reference sequences using edit threshold d.
Initialize an empty match list for every query ID.
Look up the full query batch in the index.
    SymdelDB finds candidates that share a deletion variant with the query.
    It keeps candidates whose Levenshtein distance from the query is at most d.
For each returned (reference position, query position, distance):
    Recover the reference ID and query ID from the two ordered ID lists.
    Record the reference ID and distance for that query ID.
Write every query and its matches, ordered by reference ID.
```

See the [Pyrepseq SymdelDB API](https://pyrepseq.readthedocs.io/en/latest/api.html#pyrepseq.nn.SymdelDB).

### Compare all three search methods

Run the external comparison from `TCR_Search/` using the Python environment with Pyrepseq installed.
Choose a new output directory for each run.

```bash
python3 compare_symdel.py --out results/symdel_comparison --repeats 6
```

The real-data comparison uses the same 100 queries at edit distance 1 with 1,000,
10,000, and 100,000 reference sequences. The synthetic comparison uses the
checkout's `similar_sequences` inputs at edit distances 1 and 2. This branch
has 11 synthetic references and one query. To use the final project's
1,000-reference, 30-query synthetic set and its search implementation, pass
`--project /path/to/final-checkout/TCR_Search` (final commit `8380aab`).
Open `summary.csv` for median build
and query times, verified candidate counts, and peak Python allocations during
index construction. `trials.csv` contains each timing observation.

**Benchmark pseudocode**

```text
For each reference set, query set, and distance threshold:
    Compute all expected reference IDs and distances by exhaustive search.
    For each round, choose the next ordering of the three methods.
        For each method in that order:
            Time index construction if the method uses an index.
            Warm up on the first query, then time the complete query batch.
            Compare every query's reference IDs and distances to the expected results.
            Stop and identify the query if any result differs.
    Measure index allocation and count distance checks outside the timed trials.
    Save the per-round measurements and the median batch time per query.
```

### Project benchmarks

To benchmark query length, run the same 1,000 references against each group
of 30 queries. Use a new output filename for each run.

```bash
data=data/synthetic/query_length_comparison
for length in 13 14 17; do
  python3 main.py benchmark --reference "$data/reference.tsv" \
    --queries "$data/queries_len${length}.tsv" --k 3 --d 2 --strategy spread \
    --output "results/query_length/len${length}.csv"
done
```

To test a query shorter than one seed, run `python3 tests/test_short_query.py`.
The following command compares fallback with exhaustive search on the length-14 group.

```bash
data=data/synthetic/query_length_comparison
python3 main.py validate --reference "$data/reference.tsv" --queries "$data/queries_len14.tsv" \
  --k 5 --d 2 --output results/query_length/len14_fallback.csv
```

All 30 queries use fallback. The same 25 queries should each return one match,
and the other five should return none.

For the GQE experiment:

```bash
python3 main.py search \
  --reference data/synthetic/length14_gqe_frequency/reference_gqe_0p6pct.tsv \
  --queries data/synthetic/length14_gqe_frequency/queries_gqe.tsv \
  --k 3 --d 2 --strategy spread
```

Repeat with reference_gqe_0pct.tsv and reference_gqe_6pct.tsv, keeping the query
file and settings fixed. k=3, d=2 and spread select the central GQE seed in these
inputs; compare other settings as part of the benchmark.

For real data:

```bash
python3 main.py search --reference data/real/reference_n1000.tsv \
  --queries data/real/queries.tsv --d 1 --k 3
```

--d is the maximum edit distance; --k is seed length. --method exhaustive selects
the exhaustive search. --output saves results to a new file. Existing output
files are not overwritten.

## Input, output and validation

Reference TSVs require reference_id and sequence. Query TSVs require query_id
and sequence; extra metadata columns are allowed. IDs must be unique and contain
no whitespace. Sequences use the 20 uppercase amino-acid letters.

Search prints one JSON object per query, with matching reference IDs, sequences,
edit distances and an annotations field. No hits are returned as matches=[].
The data directory contains no saved truth or reports. Run main.py validate to
compare indexed results with exhaustive search; run main.py benchmark to measure
performance. Both accept the same --reference, --queries, --d and --k arguments.

[Input generation and parameter basis](data_preparation/README.md).

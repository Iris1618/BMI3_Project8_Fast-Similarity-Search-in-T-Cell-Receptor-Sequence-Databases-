# TCR Similarity Search

Requires Python 3.10 or newer. No additional packages are needed.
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

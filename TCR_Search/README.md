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
│   ├── reference_n5000.tsv
│   └── reference_n10000.tsv
└── synthetic/
    ├── length14_gqe_frequency/
    │   ├── queries_gqe.tsv
    │   ├── reference_gqe_0pct.tsv
    │   ├── reference_gqe_0p6pct.tsv
    │   └── reference_gqe_6pct.tsv
    ├── similar_sequences/  # reference.tsv and queries.tsv
    └── sequence_length_comparison/
        ├── length13/  # reference.tsv and queries.tsv
        ├── length14/  # reference.tsv and queries.tsv
        └── length17/  # reference.tsv and queries.tsv
```

See the [data README](data/README.md) for sources, cleaning rules, file counts,
fields, query construction and generation settings.

## Run

With no arguments, search the length-14 comparison inputs using d=1 and k=3:

```bash
python3 main.py
```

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

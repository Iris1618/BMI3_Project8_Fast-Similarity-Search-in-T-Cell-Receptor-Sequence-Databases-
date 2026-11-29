# TCR Similarity Search

Search TCR sequences using an inverted index and edit-distance verification.

Python 3.10+, standard library only. Run commands in PowerShell from `TCR_Search/`.

## Project structure

```text
TCR_Search/
├── main.py                  # Command-line entry point
├── tcr_search/
│   ├── data_input.py        # Read input files
│   ├── inverted_index.py    # Build the index and select candidates
│   ├── verification.py      # Verify edit distances
│   ├── exhaustive_search.py # Exhaustive search
│   └── benchmark.py         # Measure performance and generate summaries
├── data/
│   ├── real/                # Real reference subsets, queries and annotations
│   └── synthetic/
│       ├── length12_gqe_frequency/
│       └── sequence_length_comparison/
│           ├── length8/
│           ├── length12/
│           └── length18/
├── results/                 # Generated results
└── README.md
```

## Search

Reference TSV: `reference_id`, `sequence`. Query TSV: `query_id`, `sequence`.

```powershell
python main.py search `
  --reference data/real/reference_n1000.tsv --queries data/real/queries.tsv `
  --annotations data/real/annotations.jsonl.gz `
  --d 1 --k 3 --output results/real_n1000.jsonl
```

Output: one JSONL record per query, including matches, distances and annotations. Add `--method exhaustive` to search without the index.

## Benchmark

Compare indexed and exhaustive search using the same DP verifier. `d`: maximum edit distance; `k`: seed length; `repeats`: timing repetitions.

### 1. Database size

Same 100 real queries; 1,000, 5,000 and 10,000 reference sequences.

```powershell
python main.py benchmark `
  --vary size `
  --reference data/real/reference_n1000.tsv data/real/reference_n5000.tsv data/real/reference_n10000.tsv `
  --queries data/real/queries.tsv `
  --d 1 --k 3 --repeats 5 `
  --output-dir results/real_size
```

### 2. GQE frequency

1,000 length-12 references; 0%, 50% or 90% contain GQE. Shared queries select GQE as a seed.

```powershell
$data = "data/synthetic/length12_gqe_frequency"
python main.py benchmark `
  --vary gqe `
  --reference "$data/reference_gqe_0pct.tsv" "$data/reference_gqe_50pct.tsv" "$data/reference_gqe_90pct.tsv" `
  --queries "$data/queries_gqe.tsv" `
  --d 2 --k 3 --repeats 5 `
  --output-dir results/gqe_frequency
```

### 3. Sequence length

Lengths 8, 12 and 18; 1,000 references and 61 queries per group, with 0% GQE. Reference and query files are paired in order.

```powershell
$data = "data/synthetic/sequence_length_comparison"
python main.py benchmark `
  --vary length `
  --reference "$data/length8/reference.tsv" "$data/length12/reference.tsv" "$data/length18/reference.tsv" `
  --queries "$data/length8/queries.tsv" "$data/length12/queries.tsv" "$data/length18/queries.tsv" `
  --d 2 --k 3 --repeats 5 `
  --output-dir results/sequence_length
```

### 4. Distance threshold

```powershell
$data = "data/synthetic/sequence_length_comparison/length12"
python main.py benchmark `
  --vary distance `
  --reference "$data/reference.tsv" --queries "$data/queries.tsv" `
  --d 0 1 2 3 --k 3 --repeats 5 `
  --output-dir results/distance_threshold
```

### 5. Seed length

```powershell
$data = "data/synthetic/sequence_length_comparison/length12"
python main.py benchmark `
  --vary seed_length `
  --reference "$data/reference.tsv" --queries "$data/queries.tsv" `
  --d 2 --k 2 3 4 --repeats 5 `
  --output-dir results/seed_length
```

### Output

Each batch produces a CSV and `.metadata.json` per condition, plus an automatic `summary.csv`. Use a new or empty output directory.

- `search_speedup` = exhaustive time ÷ indexed time; above 1 means indexed is faster.
- `memory_ratio` = indexed memory ÷ exhaustive memory; above 1 means indexed uses more memory.

Speedup excludes index construction. Memory is incremental Python allocations, including index construction for indexed search.

Queries shorter than `k * (d + 1)` fall back to checking all length-eligible references.

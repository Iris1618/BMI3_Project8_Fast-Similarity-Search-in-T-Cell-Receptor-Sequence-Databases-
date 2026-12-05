# TCR Similarity Search

Search TCR sequences using an inverted index and edit-distance verification.

Python 3.10+. Search and benchmark use the standard library; report generation also uses Matplotlib. Run commands in PowerShell from `TCR_Search/`.

## Project structure

```text
TCR_Search/
├── main.py                  # Command-line entry point
├── tcr_search/
│   ├── data_input.py        # Read input files
│   ├── inverted_index.py    # Build the index and select candidates
│   ├── verification.py      # Verify edit distances
│   ├── exhaustive_search.py # Exhaustive search
│   ├── benchmark.py         # Measure performance and generate summaries
│   └── report_generation.py # Draw figures and generate an HTML report
├── data_preparation/        # Offline cleaning and data generation code
├── data/
│   ├── README.md            # Data sources, fields and preparation commands
│   ├── real/                # Real reference subsets, queries and annotations
│   └── synthetic/
│       ├── length14_gqe_frequency/
│       ├── query_length_comparison/
│       │   ├── reference.tsv
│       │   ├── queries_len13.tsv
│       │   ├── queries_len14.tsv
│       │   └── queries_len17.tsv
│       └── similar_sequences/
├── results/                 # Generated results
└── README.md
```

## Search

Search all 111,414 real references with 100 queries constructed from real sequences:
10 exact copies and 90 variants with substitutions, insertions or deletions.
See [data/README.md](data/README.md) for input fields and data sources.

```powershell
python main.py search `
  --reference data/real/reference_all.tsv --queries data/real/queries.tsv `
  --annotations data/real/annotations.jsonl.gz `
  --d 1 --k 4 --strategy prefix --output results/real_all.jsonl
```

Output: one JSONL record per query, including matches, distances and annotations. Add `--method exhaustive` to search without the index.

## Benchmark

Compare indexed and exhaustive search using the same DP verifier. `d`: maximum edit distance; `k`: seed length; `repeats`: timing repetitions.

Each run checks indexed match IDs and distances against exhaustive search before
timing. Any mismatch stops the run.

### 1. Real data: seed length and placement strategy

Same 10,000 real references and 100 queries; compare six combinations of `k=2,3,4`
and `prefix,spread`, with `d=1` fixed.

```powershell
python main.py benchmark `
  --vary parameters `
  --reference data/real/reference_n10000.tsv --queries data/real/queries.tsv `
  --d 1 --k 2 3 4 --strategy prefix spread --repeats 5 `
  --output-dir results/real_parameters
```

Each combination saves indexed and exhaustive results plus metadata. `summary.csv`
compares their query times, memory, speedup, average candidates and correctness.

### 2. Real data: database size

Same 100 queries; 1,000, 10,000 and 100,000 references. Keep the configuration
selected in experiment 1 fixed across all sizes.

```powershell
python main.py benchmark `
  --vary size `
  --reference data/real/reference_n1000.tsv data/real/reference_n10000.tsv data/real/reference_n100000.tsv `
  --queries data/real/queries.tsv `
  --d 1 --k 4 --strategy prefix --repeats 5 `
  --output-dir results/real_size
```

### 3. Synthetic data: query length

Same 1,000 mixed-length references; 30 queries per group with final lengths
13, 14 and 17, matching the 10th, 50th and 90th percentiles of the cleaned VDJdb
lengths. Each group has the same edit types and source-distance distribution.

```powershell
$data = "data/synthetic/query_length_comparison"
python main.py benchmark `
  --vary length `
  --reference "$data/reference.tsv" `
  --queries "$data/queries_len13.tsv" "$data/queries_len14.tsv" "$data/queries_len17.tsv" `
  --d 2 --k 3 --strategy spread --repeats 5 `
  --output-dir results/sequence_length
```

### 4. Synthetic data: GQE frequency

GQE occurs in about 0.57% of the cleaned VDJdb references. Compare 0% (control),
0.6% (rounded baseline) and 6% (10 times that baseline), with 1,000 length-14
references per group and the same 30 queries.

Using `d=2`, `k=3` and `spread` ensures the central GQE is selected as a seed in
these length-14 queries.

```powershell
$data = "data/synthetic/length14_gqe_frequency"
python main.py benchmark `
  --vary gqe `
  --reference "$data/reference_gqe_0pct.tsv" "$data/reference_gqe_0p6pct.tsv" "$data/reference_gqe_6pct.tsv" `
  --queries "$data/queries_gqe.tsv" `
  --d 2 --k 3 --strategy spread --repeats 5 `
  --output-dir results/gqe_frequency
```

### 5. Synthetic data: distance threshold

Same 1,000 mixed-length references and 30 length-14 queries; vary `d=0,1,2,3`,
keeping `k=3` and `spread` fixed.

```powershell
$data = "data/synthetic/query_length_comparison"
python main.py benchmark `
  --vary distance `
  --reference "$data/reference.tsv" --queries "$data/queries_len14.tsv" `
  --d 0 1 2 3 --k 3 --strategy spread --repeats 5 `
  --output-dir results/distance_threshold
```

### Output

Use a new or empty output directory. Each experiment saves:

- `<condition>.csv`: timing samples and memory results, with one row per method (`exhaustive`, `indexed`).
- `<condition>.metadata.json`: inputs, parameters and correctness checks.
- `summary.csv`: one row per condition for comparing results.

Key columns in `summary.csv`:

| Column | Meaning |
| --- | --- |
| `condition` | Experiment setting for this row, such as `d=2` or `k4_prefix`. |
| `retrieval_recall` | Fraction of exhaustive matches recovered; blank if there are no true matches. |
| `validation_mismatch_count` | Queries with different match IDs or distances; 0 means all agree. |
| `exhaustive_median_ms_per_query` | Median exhaustive time (ms/query). |
| `indexed_median_ms_per_query` | Median indexed time (ms/query). |
| `search_speedup` | Exhaustive / indexed query time; above 1 means indexed is faster. |
| `average_candidates_per_query` | Average reference candidates sent to DP per indexed query. |
| `index_build_median_ms` | Median index build time (ms). |
| `memory_ratio` | Indexed / exhaustive peak memory; above 1 means indexed uses more. |
| `fallback_count` | Queries too short for seeding; all length-eligible references are checked. |

Query times exclude index construction. Memory covers additional Python
allocations; indexed memory includes the index.

## Generate report

Generate figures and an HTML report from the saved benchmark results.

```powershell
python main.py report --input-dir results --output-dir results/report
```

Open `results/report/index.html` in a browser. PNG and SVG figures are saved in `results/report/figures/`. Use a new or empty output directory.

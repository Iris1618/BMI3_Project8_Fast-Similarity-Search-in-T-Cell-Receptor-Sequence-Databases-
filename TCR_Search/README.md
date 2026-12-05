# TCR Similarity Search

Search TCR sequences using an inverted index and edit-distance verification.

Python 3.10+; tested with Python 3.13.0 on Windows 11.
Search and benchmark use the standard library; report generation additionally uses Matplotlib (tested with version 3.10.1).
Run commands from `TCR_Search/`. The examples below use PowerShell syntax.
On macOS (zsh/bash), adapt the commands as follows:

- Use `python3` instead of `python`, with Python 3.10 or newer.
- Replace the backtick at the end of each continued line with a backslash (`\`), keeping it as the last character on the line.
- Change assignments such as `$data = "..."` to `data="..."` (no `$` or spaces around `=`). Keep `$data` references and `/` in file paths unchanged.

These conventions also apply to the preparation commands in [data/README.md](data/README.md#reproduce).

The commands below save new outputs under `results_rerun/`. Supplied results are
in `results/`; open `results/report/index.html` to view the existing report.
For another rerun, choose a fresh output root and update all command paths consistently.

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
  --d 1 --k 4 --strategy prefix --output results_rerun/real_all.jsonl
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
  --output-dir results_rerun/real_parameters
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
  --output-dir results_rerun/real_size
```

### 3. Synthetic data: distance threshold and validation with controlled edits

Same 1,000 mixed-length references and 30 length-14 queries from `similar_sequences`;
vary `d=0,1,2,3,4`, keeping `k=3` and `spread` fixed. Five templates each have
ten single-substitution neighbors.

Predefined answers cover the five template queries: one match at `d=0` and eleven
at `d=1–4`. `--expected` checks both methods against these IDs and distances before timing.

At `d=4`, the queries are too short for five disjoint length-3 seeds
(`14 < 3 * (4 + 1)`). All 30 queries fall back to checking every length-eligible
reference, demonstrating retrieval completeness when seed filtering cannot be used.

```powershell
$data = "data/synthetic/similar_sequences"
python main.py benchmark `
  --vary distance `
  --reference "$data/reference.tsv" --queries "$data/queries.tsv" `
  --expected "$data/expected_matches.json" `
  --d 0 1 2 3 4 --k 3 --strategy spread --repeats 5 `
  --output-dir results_rerun/distance_threshold
```

### 4. Synthetic data: query length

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
  --output-dir results_rerun/sequence_length
```

### 5. Synthetic data: GQE frequency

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
  --output-dir results_rerun/gqe_frequency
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

After rerunning all five benchmark experiments above, generate figures and an
HTML report from `results_rerun/`.

```powershell
python main.py report --input-dir results_rerun --output-dir results_rerun/report
```

Open `results_rerun/report/index.html` in a browser. PNG and SVG figures are saved in `results_rerun/report/figures/`. Use a new or empty output directory.

Experiment 3 also shows expected, exhaustive and indexed match counts.
Per-query checks are saved in `results_rerun/report/distance_threshold.validation.csv`.

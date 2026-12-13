# DP Verification Benchmark

Compare the original full-matrix DP with the optimized verifier in
[`verification.py`](../TCR_Search/tcr_search/verification.py).

Python 3.10+. Benchmarking uses the standard library; figure generation requires
Matplotlib (tested version 3.10.1). Run commands from `dp_benchmark/`.
On macOS/Linux, use `python3` if needed.

The [saved results](results/comparison.csv) reproduce the report's 7.53× speedup
and 84.9% reduction in peak Python allocation. The commands below keep these
files intact. Use a fresh output directory for each rerun.

## Project structure

```text
dp_benchmark/
├── basic_dp.py         # Original full-matrix DP
├── benchmark_dp.py     # Compare time, memory and correctness
├── count_updates.py    # Count DP updates with and without early stopping
├── generate_figure.py  # Draw figures from saved results
├── README.md
└── results/
    ├── comparison.csv
    ├── recurrence_counts.json
    └── figure2/        # Report figure in PDF and PNG formats
```

## Benchmark

Use 10,000 references and 100 constructed queries with `d=1`, `k=4`, `prefix`
seed placement and five timing repetitions:

```powershell
python benchmark_dp.py --output-dir results_rerun
```

Both versions process the same candidates generated from the input files.
Correctness is checked before timing. Timing covers only DP verification;
memory is measured separately as additional Python allocations, not process RSS.

Use `--reference`, `--queries`, `--d` and `--repeats` to customize the run.
Input formats follow [data/README.md](../TCR_Search/data/README.md).
Add `--validate-only` to check correctness without measuring or saving results.

## Output

`comparison.csv` contains two rows: `basic` and `optimized`.
It records dataset sizes, settings and these key measurements:

| Column | Meaning |
| --- | --- |
| `median_us_per_pair` | Median verification time (microseconds/pair). |
| `time_speedup` | Basic time / this method's time. |
| `peak_python_kib` | Peak additional Python allocation (KiB). |
| `memory_reduction_factor` | Basic peak allocation / this method's peak allocation. |
| `validation_mismatch_count` | Inconsistent results; 0 means all agree. |

Both factors are 1 for basic DP; values above 1 indicate improvement for optimized DP.

## Generate figure

To draw a two-panel comparison from the supplied CSV, run the following command.

```powershell
python generate_figure.py --input results/comparison.csv --output-dir redraw/figures
```

The script saves `figure_dp_comparison.png` and `figure_dp_comparison.pdf`
in `redraw/figures/`.

## Reproduce Figure 2

To redraw [Figure 2](results/figure2/dp_benchmark.pdf) without rerunning the
benchmark, use the default input `results/comparison.csv` and the adjacent
`recurrence_counts.json`.

```powershell
python generate_figure.py --report --output-dir redraw/figure2
```

To recompute all three panels from the input files, run the following commands
in order. Skip the first command if you already ran the benchmark above.
Use the same `--reference`, `--queries` and `--d` for the first two commands
if you change the defaults.

```powershell
python benchmark_dp.py --output-dir results_rerun
python count_updates.py --output-dir results_rerun
python generate_figure.py --report --input results_rerun/comparison.csv --output-dir results_rerun/figure2
```

`count_updates.py` uses the same candidate pairs as the benchmark. It saves
`recurrence_counts.json` beside `comparison.csv` after checking every result
against the original and optimized verifiers.

| Top panel | Updates counted per pair |
| --- | --- |
| Full matrix | Query length multiplied by reference length. |
| Band only | Cells updated inside the band using rolling rows. |
| Band + stop | Same calculation with early stopping, including the last row evaluated. |

Initialization and row-minimum checks are excluded. The plot divides each total
by the number of pairs. Only the full and optimized versions are timed and
measured for memory. These measurements can vary between runs.

The script writes `dp_benchmark.pdf` for LaTeX and `dp_benchmark.png` for preview.
The report copies are in [results/figure2/](results/figure2/).

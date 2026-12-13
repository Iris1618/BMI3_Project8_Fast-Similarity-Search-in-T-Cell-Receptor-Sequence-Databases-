"""Draw the DP comparison figure from saved benchmark results."""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

SCRIPT_ROOT = Path(__file__).resolve().parent


def read_results(path):
    """Read one basic row and one optimized row from comparison.csv."""
    with path.open(encoding="utf-8-sig", newline="") as file:
        rows = list(csv.DictReader(file))
    methods = {row.get("method"): row for row in rows}
    if len(rows) != 2 or set(methods) != {"basic", "optimized"}:
        raise ValueError("expected one basic row and one optimized row")
    for row in rows:
        for field in ("median_us_per_pair", "peak_python_kib"):
            value = float(row[field])
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"invalid {field}")
            row[field] = value
    for field in ("reference_count", "query_count", "pair_count", "d", "k", "strategy", "repeats"):
        if methods["basic"][field] != methods["optimized"][field]:
            raise ValueError(f"the two methods have different {field}")
    return methods


def draw_figure(methods, output_dir, plt):
    """Make two bar charts using the main report's method colours."""
    basic, optimized = methods["basic"], methods["optimized"]
    labels = ["Basic DP", "Optimized DP"]
    colours = ["#64748b", "#087f8c"]
    times = [row["median_us_per_pair"] for row in (basic, optimized)]
    memory = [row["peak_python_kib"] for row in (basic, optimized)]
    plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42})
    figure, axes = plt.subplots(1, 2, figsize=(8, 4))

    for axis, values, title, ylabel in (
        (axes[0], times, "A  Verification time", "Median time (microseconds per pair)"),
        (axes[1], memory, "B  Peak Python allocation", "Peak allocation (KiB)"),
    ):
        bars = axis.bar(labels, values, width=0.55, color=colours)
        axis.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=12)
        axis.set_ylabel(ylabel)
        axis.set_ylim(0, max(1, max(values)) * 1.4)
        axis.grid(axis="y", alpha=0.18)
        axis.set_axisbelow(True)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)
        for bar, value in zip(bars, values):
            axis.annotate(f"{value:.2f}", (bar.get_x() + bar.get_width() / 2, value),
                          xytext=(0, 5), textcoords="offset points", ha="center")

    if times[1]:
        axes[0].text(0.5, 0.94, f"{times[0] / times[1]:.2f}x speedup",
                     transform=axes[0].transAxes, ha="center", color=colours[1])
    if memory[0]:
        reduction = 100 * (1 - memory[1] / memory[0])
        direction = "lower" if reduction >= 0 else "higher"
        axes[1].text(0.5, 0.94, f"{abs(reduction):.1f}% {direction} peak allocation",
                     transform=axes[1].transAxes, ha="center", color=colours[1])

    figure.text(0.5, 0.075,
                f"{int(basic['reference_count']):,} references; {int(basic['query_count']):,} queries; "
                f"{int(basic['pair_count']):,} candidate pairs",
                ha="center", fontsize=9, color="#475569")
    figure.text(0.5, 0.025,
                f"d={basic['d']}, k={basic['k']}, {basic['strategy']}; "
                f"time: median of {basic['repeats']} runs; memory measured separately",
                ha="center", fontsize=8, color="#475569")
    figure.tight_layout(rect=(0, 0.13, 1, 1), w_pad=2)
    for extension in ("png", "pdf"):
        figure.savefig(output_dir / f"figure_dp_comparison.{extension}", dpi=300)
    plt.close(figure)


def read_update_means(path, methods):
    """Check that the saved update counts describe the same benchmark."""
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    row = methods["basic"]
    pairs = int(row["pair_count"])
    settings = {
        "references": int(row["reference_count"]),
        "queries": int(row["query_count"]),
        "k": int(row["k"]),
        "d": int(row["d"]),
        "placement": row["strategy"],
    }
    if pairs <= 0 or data["verified_pairs"] != pairs or data["settings"] != settings:
        raise ValueError("update counts and comparison CSV have different settings or pair counts")
    if data["mismatches"] != 0 or any(int(r["validation_mismatch_count"]) for r in methods.values()):
        raise ValueError("report figure requires matching validation results")
    order = ["full", "banded rolling rows", "banded rolling rows with early stopping"]
    updates = data["updates"]
    if data["method_order"] != order or not isinstance(updates, list) or len(updates) != len(order):
        raise ValueError("expected update counts for full, banded and early-stopping DP in order")
    if any(type(n) is not int or n < 0 for n in updates):
        raise ValueError("update counts must be non-negative integers")
    return [n / pairs for n in updates]


def draw_report_figure(methods, means, output_dir, plt):
    """Draw the single-column report figure using the saved aggregates."""
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    ink, grid = "#182f42", "#d5dfe4"
    full, band, final = "#637989", "#52a39e", "#006b68"
    plt.rcParams.update({"font.size": 7.5, "pdf.fonttype": 42, "text.color": ink,
                         "xtick.color": ink, "ytick.color": ink})
    fig = plt.figure(figsize=(3.48, 2.45), facecolor="white")
    fig.text(0.02, 0.933, "Mean recurrence updates per pair", weight="bold", fontsize=8.4)
    top = fig.add_axes([0.27, 0.555, 0.72, 0.34])
    top.barh([2, 1, 0], means, height=0.54, color=[full, band, final])
    top.set_xlim(0, max(1, max(means)) * 1.28)
    top.set_ylim(-0.5, 2.5)
    top.set_axis_off()
    for y, label, value in zip([2, 1, 0], ["Full matrix", "Band only", "Band + stop"], means):
        top.annotate(label, (0, y), xytext=(-5, 0), textcoords="offset points",
                     va="center", ha="right")
        top.annotate(f"{value:.2f}", (value, y), xytext=(4, 0), textcoords="offset points",
                     va="center", weight="bold")
    fig.add_artist(Line2D([0.02, 0.98], [0.525, 0.525], transform=fig.transFigure,
                          color=grid, linewidth=0.65))

    # Time and memory were measured for the two endpoints only.
    for left, field, title in (
        (0.075, "median_us_per_pair", "Time per pair (μs)"),
        (0.565, "peak_python_kib", "Peak allocation (KiB)"),
    ):
        axis = fig.add_axes([left, 0.095, 0.41, 0.315])
        values = [methods[name][field] for name in ("basic", "optimized")]
        bars = axis.bar(["Full matrix", "Optimised"], values, width=0.57, color=[full, final])
        axis.set_title(title, fontsize=7.7, weight="bold", pad=5)
        axis.set_ylim(0, max(1, max(values)) * 1.23)
        axis.set_xlim(-0.55, 1.55)
        axis.yaxis.set_major_locator(MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]))
        axis.tick_params(length=0, labelsize=6.7, pad=2.8)
        axis.grid(axis="y", color=grid, linewidth=0.45)
        axis.set_axisbelow(True)
        axis.spines[:].set_visible(False)
        axis.bar_label(bars, fmt="%.2f", padding=1.6, fontsize=7.2, weight="bold",
                       bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5})
    fig.savefig(output_dir / "dp_benchmark.pdf", metadata={"CreationDate": None})
    fig.savefig(output_dir / "dp_benchmark.png", dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Draw the figure from saved DP benchmark results.")
    parser.add_argument("--input", type=Path, default=SCRIPT_ROOT / "results/comparison.csv")
    parser.add_argument("--output-dir", type=Path, default=SCRIPT_ROOT / "results/figures")
    parser.add_argument("--report", action="store_true",
                        help="draw Figure 2 using recurrence_counts.json beside the input CSV")
    args = parser.parse_args()
    try:
        stem = "dp_benchmark" if args.report else "figure_dp_comparison"
        outputs = [args.output_dir / f"{stem}.{extension}" for extension in ("png", "pdf")]
        if any(path.exists() or path.is_symlink() for path in outputs):
            raise ValueError("figure already exists; choose a new --output-dir")
        methods = read_results(args.input)
        if args.report:
            means = read_update_means(args.input.with_name("recurrence_counts.json"), methods)
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        args.output_dir.mkdir(parents=True, exist_ok=True)
        if args.report:
            draw_report_figure(methods, means, args.output_dir, plt)
        else:
            draw_figure(methods, args.output_dir, plt)
        for path in outputs:
            print(f"Saved {path}")
        return 0
    except ImportError:
        print("error: install Matplotlib with python -m pip install matplotlib==3.10.1", file=sys.stderr)
        return 1
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

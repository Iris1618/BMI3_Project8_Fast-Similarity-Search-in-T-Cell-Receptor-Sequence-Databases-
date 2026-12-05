"""Draw benchmark figures and write a static HTML report from saved results."""

import csv
from html import escape
import json
import math
import os
from pathlib import Path, PurePosixPath


EXPERIMENTS = {
    "parameters": ("1. Real data: seed length and strategy", "k", "Seed length and placement"),
    "seed_length": ("Seed length comparison", "k", "Seed length (amino acids)"),
    "strategy": ("Seed placement strategy comparison", "strategy", "Seed placement strategy"),
    "size": ("2. Real data: database size", "reference_count", "Reference sequences"),
    "distance": ("3. Synthetic data: distance threshold and validation with controlled edits", "d", "Maximum edit distance"),
    "length": ("4. Synthetic data: sequence length", "average_reference_length", "Reference sequence length"),
    "gqe": ("5. Synthetic data: GQE frequency", "gqe_percentage", "References containing GQE (%)"),
}


def experiment_labels(comparison, length_variable="reference"):
    if comparison == "length" and length_variable == "query":
        return ("4. Synthetic data: query length", "average_query_length", "Query length (amino acids)")
    return EXPERIMENTS[comparison]


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def run_key(record):
    """Match a summary row to its saved metadata, including length comparisons."""
    reference = record.get("reference")
    if reference is None:
        reference = PurePosixPath(record["reference_path"].replace("\\", "/")).stem
    return (reference, float(record["average_reference_length"]),
            int(record["d"]), int(record["k"]), record.get("strategy", "spread"),
            float(record.get("average_query_length") or 0))


def read_experiments(input_dir):
    """Read summaries, their timing samples and metadata without running searches."""
    paths = sorted(input_dir.glob("*/summary.csv"))
    if (input_dir / "summary.csv").is_file():
        paths = [input_dir / "summary.csv"]
    if not paths:
        raise ValueError(f"no summary.csv files found in {input_dir}")

    experiments = []
    for path in paths:
        rows = read_csv(path)
        if not rows:
            raise ValueError(f"{path}: summary is empty")
        comparison = rows[0]["comparison"]
        if comparison not in EXPERIMENTS:
            raise ValueError(f"{path}: unknown comparison {comparison}")
        metadata_files = {}
        for metadata_path in sorted(path.parent.glob("*.metadata.json")):
            with metadata_path.open(encoding="utf-8-sig") as file:
                metadata = json.load(file)
            metadata.setdefault("strategy", "spread")
            key = run_key(metadata)
            if key in metadata_files:
                raise ValueError(f"{path}: duplicate benchmark condition")
            metadata_files[key] = (metadata, metadata_path)
        if not metadata_files:
            raise ValueError(f"{path}: no benchmark metadata found")

        length_variables = {metadata.get("length_variable", "reference")
                            for metadata, _ in metadata_files.values()}
        if comparison == "length" and len(length_variables) != 1:
            raise ValueError(f"{path}: length experiments vary different inputs")
        length_variable = next(iter(length_variables))
        fixed_strategy = next(iter(metadata_files))[4]
        conditions = []
        for row in rows:
            if row["comparison"] != comparison:
                raise ValueError(f"{path}: mixed comparison types")
            row.setdefault("strategy", fixed_strategy)
            if run_key(row) not in metadata_files:
                raise ValueError(f"{path}: no matching metadata for {row['reference']}")
            metadata, metadata_path = metadata_files[run_key(row)]
            timing_path = metadata_path.with_name(
                metadata_path.name.removesuffix(".metadata.json") + ".csv")
            timing_rows = read_csv(timing_path)
            methods = {item["method"]: item for item in timing_rows}
            if len(timing_rows) != 2 or set(methods) != {"exhaustive", "indexed"}:
                raise ValueError(f"{timing_path}: expected indexed and exhaustive rows")
            samples = {}
            for method in ("exhaustive", "indexed"):
                samples[method] = json.loads(methods[method]["samples"])
                if len(samples[method]) != metadata["repeats"]:
                    raise ValueError(f"{timing_path}: sample count differs from repeats")
                if not all(math.isfinite(value) and value >= 0 for value in samples[method]):
                    raise ValueError(f"{timing_path}: invalid timing sample")
                median = float(row[f"{method}_median_ms_per_query"])
                if not math.isclose(median, float(methods[method]["median"]), rel_tol=1e-9):
                    raise ValueError(f"{path}: summary differs from {timing_path.name}")
            for check in metadata.get("controlled_validation", []):
                answers = [json.loads(check[f"{method}_ids_and_distances"])
                           for method in ("expected", "exhaustive", "indexed")]
                counts = [check[f"{method}_matches"] for method in ("expected", "exhaustive", "indexed")]
                if counts != list(map(len, answers)) or check["d"] != metadata["d"]:
                    raise ValueError(f"{metadata_path}: inconsistent controlled validation counts or distance")
                if check["match"] != (answers[0] == answers[1] == answers[2]):
                    raise ValueError(f"{metadata_path}: inconsistent controlled validation result")
            column = experiment_labels(comparison, length_variable)[1]
            label = row.get("condition")
            if not label:  # Older summaries do not have a condition column.
                if comparison == "parameters":
                    label = f"k={row['k']} / {row['strategy']}"
                elif comparison == "seed_length":
                    label = f"k={int(row['k'])}"
                elif comparison == "strategy":
                    label = row["strategy"]
                else:
                    label = f"{float(row[column]):g}"
            conditions.append({"label": label, "summary": row,
                               "metadata": metadata, "samples": samples})
        experiments.append({"comparison": comparison, "summary_path": path,
                            "name": path.parent.name, "conditions": conditions,
                            "length_variable": length_variable})
    # Follow the numbered README order rather than the folder names.
    ordered = []
    for comparison in EXPERIMENTS:
        for experiment in experiments:
            if experiment["comparison"] == comparison:
                ordered.append(experiment)
    return ordered


def draw_experiment(experiment, figure_dir, plt):
    """Make one four-panel figure with the same colours for both methods."""
    conditions = experiment["conditions"]
    title, column, xlabel = experiment_labels(experiment["comparison"], experiment.get("length_variable", "reference"))
    positions = list(range(len(conditions)))
    labels = [item["label"].replace(" / ", "\n") for item in conditions]
    if experiment["comparison"] == "parameters":
        labels = [label.replace("_", "\n") for label in labels]
    figure, axes = plt.subplots(2, 2, figsize=(12, 8))
    time_axis, speed_axis = axes[0]
    candidate_axis, memory_axis = axes[1]
    colours = {"exhaustive": "#64748b", "indexed": "#087f8c"}
    time_values, memory_values = [], []

    for method, offset in (("exhaustive", -0.18), ("indexed", 0.18)):
        x = [position + offset for position in positions]
        times = [float(item["summary"][f"{method}_median_ms_per_query"]) for item in conditions]
        memory = [float(item["summary"][f"{method}_incremental_peak_python_mib"])
                  for item in conditions]
        time_axis.bar(x, times, width=0.32, color=colours[method],
                      alpha=0.75, label=method.capitalize())
        memory_axis.bar(x, memory, width=0.32, color=colours[method],
                        label=method.capitalize())
        for position, item in zip(x, conditions):
            values = item["samples"][method]
            dots = [position + (i - (len(values) - 1) / 2) * 0.025
                    for i in range(len(values))]
            time_axis.scatter(dots, values, color=colours[method],
                              edgecolor="white", linewidth=0.5, s=22, zorder=3)
            time_values.extend(values)
        memory_values.extend(memory)

    time_axis.set_title("Query time")
    time_axis.set_ylabel("Milliseconds per query")
    memory_axis.set_title("Incremental peak Python memory")
    memory_axis.set_ylabel("MiB")
    for axis, values in ((time_axis, time_values), (memory_axis, memory_values)):
        if min(values) > 0 and max(values) / min(values) >= 20:
            axis.set_yscale("log")
            axis.set_ylabel(axis.get_ylabel() + " (log scale)")

    speedups = [float(item["summary"]["search_speedup"])
                if item["summary"]["search_speedup"] else 0 for item in conditions]
    speed_axis.bar(positions, speedups, width=0.55, color=colours["indexed"])
    speed_axis.axhline(1, color="#64748b", linestyle="--", linewidth=1)
    speed_axis.set_title("Query speedup")
    speed_axis.set_ylabel("Exhaustive time / indexed time")
    speed_axis.set_ylim(0, max(1, max(speedups)) * 1.2)
    for position, value, item in zip(positions, speedups, conditions):
        label = f"{value:.2f}x" if item["summary"]["search_speedup"] else "N/A"
        speed_axis.annotate(label, (position, value), xytext=(0, 5),
                            textcoords="offset points", ha="center", fontsize=9)

    candidates = [float(item["summary"]["average_candidates_per_query"]) for item in conditions]
    candidate_axis.bar(positions, candidates, width=0.55, color=colours["indexed"])
    candidate_axis.set_title("Candidates sent to verification")
    candidate_axis.set_ylabel("Average candidates per query")
    candidate_axis.set_ylim(0, max(1, max(candidates)) * 1.2)
    for position, value in zip(positions, candidates):
        candidate_axis.annotate(f"{value:.2f}", (position, value), xytext=(0, 5),
                                textcoords="offset points", ha="center", fontsize=9)

    for axis in (time_axis, speed_axis, candidate_axis, memory_axis):
        axis.set_xticks(positions, labels)
        axis.set_xlabel(xlabel)
        axis.grid(axis="y", alpha=0.18)
        axis.set_axisbelow(True)
        axis.spines["top"].set_visible(False)
        axis.spines["right"].set_visible(False)

    settings = []
    for field, name in (("d", "d"), ("k", "k"), ("strategy", "strategy"),
                        ("reference_count", "references"), ("query_count", "queries"),
                        ("repeats", "repeats")):
        values = []
        for item in conditions:
            value = str(item["metadata"].get(field, "N/A"))
            if value not in values:
                values.append(value)
        settings.append(name + "=" + ",".join(values))
    figure.suptitle(title + "\n" + "; ".join(settings), fontsize=13)
    handles, method_names = time_axis.get_legend_handles_labels()
    figure.legend(handles, method_names, loc="upper center", bbox_to_anchor=(0.5, 0.88),
                  ncol=2, frameon=False, fontsize=10)
    figure.text(0.07, 0.045,
                "Time bars: medians. Dots: repeated batch averages. Speedup excludes index construction.",
                fontsize=9, color="#475569")
    figure.text(0.07, 0.02,
                "Memory excludes preloaded inputs; indexed includes index construction. Values are not process RSS.",
                fontsize=9, color="#475569")
    figure.tight_layout(rect=(0, 0.07, 1, 0.87), h_pad=2.5, w_pad=2)
    for extension in ("png", "svg"):
        figure.savefig(figure_dir / f"{experiment['name']}.{extension}", dpi=220)
    plt.close(figure)


def write_controlled_validation(experiment, parts, output_dir):
    """Show predefined answers beside both methods and export per-query checks."""
    headings = ("d", "Queries checked", "Expected matches/query", "Exhaustive matches/query",
                "Indexed matches/query", "Mismatched queries")
    parts.append('<h3>Validation with controlled edits</h3>')
    parts.append('<p>Expected reference IDs and distances are predefined during data preparation. '
                 'Counts are per controlled query; ranges are shown when counts differ. '
                 'Validation checks complete IDs and distances.</p>')
    parts.append('<div class="table"><table><thead><tr>')
    parts.extend(f'<th>{heading}</th>' for heading in headings)
    parts.append('</tr></thead><tbody>')
    exported = []
    for condition in experiment["conditions"]:
        checks = condition["metadata"].get("controlled_validation", [])
        if not checks:
            continue
        counts = []
        for method in ("expected", "exhaustive", "indexed"):
            values = sorted({row[f"{method}_matches"] for row in checks})
            counts.append(str(values[0]) if len(values) == 1 else f"{values[0]}–{values[-1]}")
        values = (condition["metadata"]["d"], len(checks), *counts,
                  sum(not row["match"] for row in checks))
        parts.append('<tr>' + ''.join(f'<td>{escape(str(value))}</td>' for value in values) + '</tr>')
        exported.extend({"condition": condition["label"], **row} for row in checks)
    parts.append('</tbody></table></div>')
    name = experiment["name"] + ".validation.csv"
    with (output_dir / name).open("x", encoding="utf-8-sig", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=exported[0])
        writer.writeheader()
        writer.writerows(exported)
    parts.append(f'<p><a href="{escape(name, quote=True)}">Per-query validation CSV</a></p>')


def write_html(experiments, output_dir):
    """Arrange the figures and parameter tables in an offline HTML document."""
    parts = [
        '<!doctype html><html lang="en"><head><meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        '<title>TCR benchmark report</title><style>',
        'body{font-family:Arial,sans-serif;max-width:1200px;margin:32px auto;padding:0 20px;color:#243447}',
        'h1,h2{color:#164e63}section{margin:36px 0}img{width:100%;height:auto}',
        'table{border-collapse:collapse;width:100%;font-size:14px}',
        'th,td{padding:8px;text-align:left;border-bottom:1px solid #dbe3e8}',
        'th{background:#eef5f6}a{color:#087f8c}.table{overflow-x:auto}',
        '</style></head><body><h1>TCR benchmark report</h1>',
        '<p>Figures and tables from saved benchmark results. No searches are rerun.</p>',
        '<p>Speedup compares median query times and excludes index construction. ',
        'Timing dots show repeated batch averages, not individual query times. ',
        'Memory shows incremental Python allocations after loading inputs; indexed memory includes the index.</p>',
        '<p>Correctness compares match IDs and edit distances. Recall is N/A when there are no true matches.</p>',
    ]
    condition_count = sum(len(item["conditions"]) for item in experiments)
    parts.append(f'<p>{len(experiments)} experiments; {condition_count} benchmark conditions.</p>')
    headings = ("Condition", "References", "Queries", "d", "k", "Strategy", "Repeats",
                "Fallback", "Recall (%)", "Mismatched queries", "Exhaustive (ms/query)", "Indexed (ms/query)",
                "Query speedup", "Average candidates/query", "Index build (ms)")
    for experiment in experiments:
        title = experiment_labels(experiment["comparison"], experiment.get("length_variable", "reference"))[0]
        name = escape(experiment["name"], quote=True)
        summary_link = escape(os.path.relpath(experiment["summary_path"], output_dir).replace("\\", "/"), quote=True)
        parts.append(f'<section><h2>{escape(title)}</h2>')
        parts.append(f'<p><a href="{summary_link}">Source summary CSV</a> | '
                     f'<a href="figures/{name}.png">PNG</a> | '
                     f'<a href="figures/{name}.svg">SVG</a></p>')
        if any(item["metadata"].get("controlled_validation") for item in experiment["conditions"]):
            write_controlled_validation(experiment, parts, output_dir)
            parts.append('<h3>Performance</h3>')
        parts.append(f'<img src="figures/{name}.png" alt="{escape(title, quote=True)}">')
        parts.append('<div class="table"><table><thead><tr>')
        for heading in headings:
            parts.append(f'<th>{heading}</th>')
        parts.append('</tr></thead><tbody>')
        for condition in experiment["conditions"]:
            row, metadata = condition["summary"], condition["metadata"]
            recall = metadata.get("retrieval_recall")
            values = (condition["label"], metadata["reference_count"], metadata["query_count"],
                      metadata["d"], metadata["k"], metadata.get("strategy", "spread"),
                      metadata["repeats"], metadata.get("fallback_count", "N/A"),
                      f"{recall * 100:.1f}" if recall is not None else "N/A",
                      metadata.get("validation_mismatch_count", "N/A"),
                      f'{float(row["exhaustive_median_ms_per_query"]):.4f}',
                      f'{float(row["indexed_median_ms_per_query"]):.4f}',
                      f'{float(row["search_speedup"]):.2f}x' if row["search_speedup"] else "N/A",
                      f'{float(row["average_candidates_per_query"]):.2f}',
                      f'{float(row["index_build_median_ms"]):.3f}')
            parts.append('<tr>')
            for value in values:
                parts.append(f'<td>{escape(str(value))}</td>')
            parts.append('</tr>')
        parts.append('</tbody></table></div></section>')
    parts.append('</body></html>')
    with (output_dir / "index.html").open("x", encoding="utf-8") as file:
        file.write("\n".join(parts) + "\n")


def generate_report(input_dir, output_dir):
    """Create PNG/SVG figures and HTML in a new or empty output directory."""
    input_dir, output_dir = Path(input_dir), Path(output_dir)
    if output_dir.exists() and (not output_dir.is_dir() or any(output_dir.iterdir())):
        raise ValueError("report output directory must be empty; choose a new --output-dir")
    try:
        experiments = read_experiments(input_dir)
    except (KeyError, TypeError) as error:
        raise ValueError(f"missing or invalid benchmark field: {error}") from error

    # Only the report command needs Matplotlib. Search and benchmark use the standard library.
    try:
        import matplotlib
    except ImportError as error:
        raise ValueError("report generation needs Matplotlib; run: python -m pip install matplotlib") from error
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figure_dir = output_dir / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)
    for experiment in experiments:
        draw_experiment(experiment, figure_dir, plt)
    write_html(experiments, output_dir)
    return output_dir / "index.html"

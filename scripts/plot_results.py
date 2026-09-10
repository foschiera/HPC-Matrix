#!/usr/bin/env python3
"""Generate portfolio-ready charts from an HPC-Matrix benchmark CSV file."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

try:
    import matplotlib.pyplot as plt
except ModuleNotFoundError as error:
    raise SystemExit(
        "Matplotlib is required. Install it with: "
        "python3 -m pip install -r scripts/requirements.txt"
    ) from error


def read_results(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as source:
        rows = list(csv.DictReader(source))
    if not rows:
        raise ValueError(f"no benchmark rows found in {path}")
    return rows


def series_label(row: dict[str, str]) -> str:
    if row["algorithm"] == "threaded":
        return f"threaded ({row['threads']} threads)"
    return row["algorithm"]


def plot_metric(
    rows: list[dict[str, str]],
    metric: str,
    ylabel: str,
    title: str,
    destination: Path,
) -> None:
    series: dict[str, list[tuple[int, float]]] = defaultdict(list)
    for row in rows:
        series[series_label(row)].append((int(row["size"]), float(row[metric])))

    figure, axis = plt.subplots(figsize=(9, 5.5))
    for label, points in sorted(series.items()):
        points.sort()
        axis.plot(
            [point[0] for point in points],
            [point[1] for point in points],
            marker="o",
            linewidth=2,
            label=label,
        )
    axis.set(title=title, xlabel="Square matrix size (N)", ylabel=ylabel)
    axis.grid(alpha=0.25)
    axis.legend()
    figure.tight_layout()
    figure.savefig(destination, dpi=180)
    plt.close(figure)


def plot_thread_scaling(rows: list[dict[str, str]], destination: Path) -> None:
    threaded: dict[int, list[tuple[int, float]]] = defaultdict(list)
    for row in rows:
        if row["algorithm"] == "threaded":
            threaded[int(row["size"])].append(
                (int(row["threads"]), float(row["speedup"]))
            )
    if not threaded:
        return

    figure, axis = plt.subplots(figsize=(9, 5.5))
    for size, points in sorted(threaded.items()):
        points.sort()
        axis.plot(
            [point[0] for point in points],
            [point[1] for point in points],
            marker="o",
            linewidth=2,
            label=f"N={size}",
        )
    axis.set(
        title="Threaded scaling relative to the naive baseline",
        xlabel="Thread count",
        ylabel="Speedup (x)",
    )
    axis.grid(alpha=0.25)
    axis.legend()
    figure.tight_layout()
    figure.savefig(destination, dpi=180)
    plt.close(figure)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="benchmark CSV file")
    parser.add_argument("output_dir", type=Path, help="chart output directory")
    arguments = parser.parse_args()

    rows = read_results(arguments.csv)
    arguments.output_dir.mkdir(parents=True, exist_ok=True)
    plot_metric(
        rows,
        "median_ms",
        "Median time (ms)",
        "Matrix multiplication latency",
        arguments.output_dir / "latency.png",
    )
    plot_metric(
        rows,
        "gflops",
        "GFLOP/s",
        "Matrix multiplication throughput",
        arguments.output_dir / "throughput.png",
    )
    plot_thread_scaling(rows, arguments.output_dir / "thread-scaling.png")
    print(f"Charts written to {arguments.output_dir}")


if __name__ == "__main__":
    main()

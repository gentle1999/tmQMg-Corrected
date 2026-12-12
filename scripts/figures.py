"""Draw status counts, upstream checks and example pairs for a dataset root."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from dataset import ROOT
from examples import LABELS, draw_examples, read_issues

INK = "#17374A"
MUTED = "#4b6373"
ACCENT = "#08786e"


def draw_input_overview(manifest, figures):
    total = manifest["inputs"]
    groups = (
        ("Direct assignment", manifest["targets"] - manifest["inferred"], ACCENT),
        ("Inferred assignment", manifest["inferred"], "#456C9B"),
        ("Excluded", sum(manifest["exclusions"].values()), "#ad532e"),
    )
    if sum(count for _, count, _ in groups) != total:
        raise ValueError("Status counts do not partition the inputs")

    fig = plt.figure(figsize=(11.8, 2.6), facecolor="white")
    fig.text(0.035, 0.82, "Input collection", size=17, weight="bold", color=INK)
    fig.text(0.965, 0.82, f"{total:,} complexes", size=13, color=MUTED, ha="right")
    ax = fig.add_axes((0.035, 0.58, 0.93, 0.105))
    ax.set(xlim=(0, max(total, 1)), ylim=(-0.5, 0.5))
    ax.set_axis_off()
    offset = 0
    for i, (name, count, color) in enumerate(groups):
        ax.barh(0, count, height=1, left=offset, color=color)
        offset += count
        x = 0.035 + 0.325 * i
        fig.text(x, 0.37, name, size=13, weight="bold", color=color)
        fig.text(x, 0.12, f"{count:,}", size=24, weight="bold", color=INK)
        if total:
            fig.text(x + 0.145, 0.13, f"{count / total:.2%}", size=13, color=MUTED)
    fig.savefig(figures / "input-overview.png", dpi=180)
    plt.close(fig)


def draw_issue_distribution(issues, coverage, figures):
    hits = {k: sum(k in labels for labels in issues.values()) for k in LABELS}
    keys = sorted((k for k in hits if hits[k]), key=lambda k: -hits[k])
    fig, ax = plt.subplots(figsize=(11.8, 2.0 + 0.53 * len(keys)), facecolor="white")
    height = fig.get_figheight()
    fig.subplots_adjust(
        left=0.405, right=0.90, top=1 - 1.05 / height, bottom=0.42 / height
    )
    fig.text(
        0.035,
        1 - 0.38 / height,
        "Upstream annotation checks",
        size=17,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.035,
        1 - 0.72 / height,
        f"{len(issues):,} flagged among {coverage['pairs']:,} comparable pairs "
        f"({coverage['retained']:,} retained complexes). Categories can overlap.",
        size=11.5,
        color=MUTED,
    )
    if keys:
        counts = [hits[key] for key in keys]
        bars = ax.barh(range(len(keys)), counts, height=0.52, color=ACCENT)
        ax.set_yticks(range(len(keys)), [LABELS[key] for key in keys], fontsize=11)
        ax.invert_yaxis()
        ax.set_xlim(left=0)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
        ax.xaxis.set_major_formatter("{x:,.0f}")
        ax.bar_label(bars, labels=[f"{n:,}" for n in counts], padding=6, fontsize=11)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#dee5e6", linewidth=0.7)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=INK)
        ax.tick_params(axis="y", pad=12)
    else:
        ax.set_axis_off()
        fig.text(0.035, 0.25, "No differences flagged.", size=14, color=ACCENT)
    fig.savefig(figures / "upstream-issue-distribution.png", dpi=180)
    plt.close(fig)
    print("Flagged IDs", len(issues), hits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    root = parser.parse_args().root
    manifest = json.loads((root / "manifest.json").read_bytes())
    figures = root / "evidence/figures"
    figures.mkdir(exist_ok=True, parents=True)
    issues = read_issues(root)
    with (root / "evidence/tables/upstream-coverage.csv").open() as stream:
        coverage = {r["metric"]: int(r["count"]) for r in csv.DictReader(stream)}
    if (
        coverage["retained"] != manifest["targets"]
        or not coverage["pairs"] >= coverage["flagged"] == len(issues)
        or coverage["pairs"] + coverage["missing"] + coverage["unreadable"]
        != manifest["targets"]
    ):
        raise ValueError("Inconsistent upstream comparison counts")
    draw_examples(root, manifest, issues)
    draw_input_overview(manifest, figures)
    draw_issue_distribution(issues, coverage, figures)


if __name__ == "__main__":
    main()

"""Run with uv run python scripts/report_ranks.py results/ridge-omics --limits 5 10 20."""

import argparse
from pathlib import Path

import pandas as pd

from src.rank_reports import (
    LIMITS,
    SOURCES,
    frequency_report,
    gene_report,
    threshold_report,
    top_k_curves,
)


def plot_curves(curves, path):
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    fig = Figure(figsize=(10, 4.5), layout="constrained")
    axes = fig.subplots(1, 2, sharey=True)
    for ax, by in zip(axes, ("patient", "gene"), strict=True):
        subset = curves[curves.by == by]
        for source, color in zip(SOURCES, ("#00796b", "#64748b", "#bb5500"), strict=True):
            line = subset[subset.scores == source]
            ax.step(line.k, line.recovery, where="post", label=source.title(), color=color)
        ax.set(title=f"Equal weight per {by}", xlabel="Candidate list size (k)", ylim=(0, 1))
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("Causal gene recovered in top k")
    axes[1].legend(frameon=False)
    fig.suptitle("All-CV ranking across the full cohort")
    fig.savefig(path, dpi=160)


def plot_gene_shares(genes, path):
    """Include both the largest patient groups and the largest hit contributors."""
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    model = genes[genes.scores == "model"].set_index("gene")
    selected = model.nlargest(5, "patients").index.union(model.nlargest(5, "top15_hits").index)
    data = model.loc[selected].sort_values(["top15_hits", "patients"])
    fig = Figure(figsize=(9, 1.8 + 0.65 * len(data)), layout="constrained")
    ax = fig.subplots()
    for offset, col, color, label in [
        (0.18, "patient_share", "#64748b", "Share of patients"),
        (-0.18, "top15_hit_share", "#00796b", "Share of Top-15 hits"),
    ]:
        if data[col].isna().all():
            continue
        bars = ax.barh(
            [i + offset for i in range(len(data))], data[col], height=0.32, color=color, label=label
        )
        ax.bar_label(bars, labels=[f"{v:.1%}" for v in data[col]], padding=4)
    ax.set_yticks(range(len(data)), data.index)
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.margins(x=0.18)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.10), ncols=2, frameon=False)
    fig.suptitle(
        f"All-CV model results  |  {model.patients.sum():,} patients, "
        f"{model.top15_hits.sum():,} Top-15 hits"
    )
    ax.set_title("Five largest patient groups and five largest hit contributors", fontsize=10)
    fig.savefig(path, dpi=160)


def plot_thresholds(report, path):
    from matplotlib.figure import Figure
    from matplotlib.ticker import PercentFormatter

    model = report[report.scores == "model"]
    by_patient = model[model.by == "patient"].reset_index(drop=True)
    by_gene = model[model.by == "gene"].reset_index(drop=True)
    labels = [
        "Full cohort"
        if row.scale == "full"
        else f"{row.scale.title()}  ×{row.multiplier:g}    ≤ {row.max_patients_per_gene}"
        for row in by_patient.itertuples()
    ]
    fig = Figure(figsize=(10, 5), layout="constrained")
    left, right = fig.subplots(1, 2, sharey=True)
    y = by_patient.index
    left.barh(y, by_patient.patient_fraction, color="#a6b8c8", height=0.55)
    left.set_yticks(y, labels)
    left.invert_yaxis()
    left.set(title="Patients retained", xlim=(0, 1.03))
    right.scatter(by_patient.top15, y, label="Patient", color="#00796b", s=45)
    right.scatter(by_gene.top15, y, label="Gene", color="#ad4e00", marker="x", s=48)
    right.set(title="Model Top-15 recovery", xlim=(0, None))
    right.legend(
        title="Equal weight per",
        loc="upper center",
        bbox_to_anchor=(0.5, -0.10),
        ncols=2,
        frameon=False,
    )
    for ax in (left, right):
        ax.xaxis.set_major_formatter(PercentFormatter(1))
        ax.set_axisbelow(True)
        ax.grid(axis="x", alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("All-CV sensitivity to gene frequency filters")
    left.set_xlabel("Rule uses Q3 + multiplier × IQR on counts or log counts", fontsize=9)
    fig.savefig(path, dpi=160)


def main():
    parser = argparse.ArgumentParser(description="Analyze pooled all-CV ranks without retraining.")
    parser.add_argument("run", type=Path, help="Results directory containing per_patient.csv")
    parser.add_argument(
        "--limits",
        nargs="+",
        type=int,
        default=LIMITS,
        help="Inclusive maximum patients per causal gene (default 5 10 20 50 100)",
    )
    args = parser.parse_args()
    patients = pd.read_csv(
        args.run / "per_patient.csv", index_col="patient_id", keep_default_na=False
    )
    if not patients.index.is_unique or patients.gene.eq("").any():
        parser.error("Expected one row per patient with a causal gene")
    ranks = patients[list(SOURCES)].apply(pd.to_numeric)
    if not (ranks.ge(1) & ranks.lt(float("inf"))).all().all():
        parser.error("Expected finite ranks of at least one")
    patients[list(SOURCES)] = ranks
    report = frequency_report(patients, args.limits)
    report.to_csv(args.run / "frequency.csv", index=False)
    sensitivity = threshold_report(patients)
    sensitivity.to_csv(args.run / "thresholds.csv", index=False)
    plot_thresholds(sensitivity, args.run / "thresholds.png")
    genes = gene_report(patients)
    genes.to_csv(args.run / "per_gene.csv", index=False)
    plot_gene_shares(genes, args.run / "gene_shares.png")
    curves = top_k_curves(patients)
    curves.to_csv(args.run / "top_k.csv", index=False)
    plot_curves(curves, args.run / "top_k.png")
    print(report.query("scores == 'model' and by == 'patient'").to_string(index=False))


if __name__ == "__main__":
    main()

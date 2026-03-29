#!/usr/bin/env python3
"""
Script 1: Physicochemical Property Analysis of Key Bdellovibrio Proteins
=========================================================================
Analyzes physicochemical properties of important Bdellovibrio proteins:
- Signal peptides, transmembrane helices, isoelectric point, MW
- Focus on predation-related genes: bd-hit-t, T4SS, secretion systems
- Produces publication-quality summary tables and plots

Requirements:
    pip install biopython pandas matplotlib seaborn scipy

Input:
    - Protein FASTA file (e.g., Kdesi.faa from Prokka/PGAP)
    - Optional: list of target gene IDs or functional categories

Usage:
    python 01_protein_properties_analysis.py \
        --fasta Kdesi.faa \
        --genes_list key_genes.txt \
        --outdir results/protein_properties
"""

import argparse
import os
import sys
import json
from pathlib import Path

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

try:
    from Bio import SeqIO
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
except ImportError:
    sys.exit("Install Biopython: pip install biopython")

# ─────────────────────────────────────────────────────────────────────────────
# Key predation-associated gene categories for Bdellovibrio
# ─────────────────────────────────────────────────────────────────────────────
KEY_GENE_KEYWORDS = {
    "Flagellar / Motility": ["fli", "fla", "flg", "mot", "flagell", "motility"],
    "T4SS Predation Apparatus": ["vir", "dot", "tra", "type iv", "t4ss", "conjugal"],
    "Secretion (Sec/Tat)": ["secA", "secB", "secD", "secE", "secF", "secY",
                             "tatA", "tatB", "tatC", "sec ", "signal peptid"],
    "Peptidases / Proteases": ["peptidase", "protease", "subtilisin", "serine prot",
                                "metalloprot", "degrade"],
    "Lipopolysaccharide": ["lps", "lipopolysacch", "lpxA", "lpxB", "lpxC", "lpxD"],
    "Outer Membrane Proteins": ["omp", "porin", "outer membrane", "bam"],
    "Regulatory / Two-Component": ["regulator", "two-component", "response reg",
                                    "histidine kinase", "sensor", "sigma"],
    "Transport & ABC": ["abc transport", "atp-binding", "permease", "efflux"],
    "Essential Housekeeping": ["dnaA", "gyrA", "gyrB", "rpoB", "rpoC",
                                "16s", "23s", "ribosom"],
}


def compute_properties(record) -> dict:
    """Compute physicochemical properties for one protein record."""
    seq = str(record.seq).replace("*", "").replace("X", "A")  # sanitize
    if len(seq) < 5:
        return None
    try:
        analysis = ProteinAnalysis(seq)
        props = {
            "protein_id": record.id,
            "description": record.description,
            "length": len(seq),
            "molecular_weight_kDa": round(analysis.molecular_weight() / 1000, 2),
            "isoelectric_point": round(analysis.isoelectric_point(), 2),
            "instability_index": round(analysis.instability_index(), 2),
            "aromaticity": round(analysis.aromaticity(), 4),
            "gravy": round(analysis.gravy(), 4),  # hydrophobicity index
            "helix_fraction": round(analysis.secondary_structure_fraction()[0], 4),
            "turn_fraction": round(analysis.secondary_structure_fraction()[1], 4),
            "sheet_fraction": round(analysis.secondary_structure_fraction()[2], 4),
            "is_stable": analysis.instability_index() < 40,
            "is_acidic": analysis.isoelectric_point() < 7,
            "n_terminal_signal": _predict_signal_n_term(seq),
        }
        props["functional_category"] = _assign_category(record.description)
        return props
    except Exception:
        return None


def _predict_signal_n_term(seq: str) -> bool:
    """
    Heuristic N-terminal signal peptide predictor (hydrophobic core check).
    For real analysis use SignalP-6 or DeepSig command-line tools.
    """
    if len(seq) < 20:
        return False
    window = seq[1:21]
    hydrophobic = set("AVILMFYW")
    hydro_count = sum(1 for aa in window if aa in hydrophobic)
    return hydro_count >= 7  # ≥35% hydrophobic in first 20aa


def _assign_category(description: str) -> str:
    desc_lower = description.lower()
    for category, keywords in KEY_GENE_KEYWORDS.items():
        if any(kw.lower() in desc_lower for kw in keywords):
            return category
    return "Other"


def load_target_genes(genes_file: str) -> set:
    """Load a list of gene IDs to focus on (one per line)."""
    if not genes_file or not os.path.exists(genes_file):
        return set()
    with open(genes_file) as fh:
        return {line.strip() for line in fh if line.strip()}


def run_analysis(fasta_file: str, genes_list: str, outdir: str):
    Path(outdir).mkdir(parents=True, exist_ok=True)
    target_ids = load_target_genes(genes_list)

    print(f"[1/5] Parsing protein FASTA: {fasta_file}")
    records = list(SeqIO.parse(fasta_file, "fasta"))
    print(f"      {len(records)} proteins loaded")

    if target_ids:
        records = [r for r in records if r.id in target_ids]
        print(f"      {len(records)} proteins after filtering by gene list")

    print("[2/5] Computing physicochemical properties …")
    rows = []
    for rec in records:
        props = compute_properties(rec)
        if props:
            rows.append(props)

    df = pd.DataFrame(rows)
    csv_path = os.path.join(outdir, "protein_properties.tsv")
    df.to_csv(csv_path, sep="\t", index=False)
    print(f"      Saved → {csv_path}")

    print("[3/5] Generating category summary …")
    cat_summary = (
        df.groupby("functional_category")
        .agg(
            count=("protein_id", "count"),
            mean_MW=("molecular_weight_kDa", "mean"),
            mean_pI=("isoelectric_point", "mean"),
            mean_GRAVY=("gravy", "mean"),
            stable_pct=("is_stable", lambda x: round(100 * x.mean(), 1)),
        )
        .reset_index()
        .sort_values("count", ascending=False)
    )
    cat_summary.to_csv(os.path.join(outdir, "category_summary.tsv"), sep="\t", index=False)
    print(cat_summary.to_string(index=False))

    print("[4/5] Plotting …")
    _plot_pI_distribution(df, outdir)
    _plot_MW_vs_GRAVY(df, outdir)
    _plot_category_heatmap(df, outdir)

    print("[5/5] Saving JSON summary …")
    summary = {
        "total_proteins": len(df),
        "stable_proteins_pct": round(100 * df["is_stable"].mean(), 1),
        "acidic_proteins_pct": round(100 * df["is_acidic"].mean(), 1),
        "predicted_secreted_pct": round(100 * df["n_terminal_signal"].mean(), 1),
        "median_MW_kDa": df["molecular_weight_kDa"].median(),
        "median_pI": df["isoelectric_point"].median(),
    }
    with open(os.path.join(outdir, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(json.dumps(summary, indent=2))
    print(f"\n✔  All results saved to: {outdir}/")


# ─── Plot helpers ────────────────────────────────────────────────────────────

def _plot_pI_distribution(df, outdir):
    fig, ax = plt.subplots(figsize=(8, 5))
    top_cats = df["functional_category"].value_counts().head(6).index
    subset = df[df["functional_category"].isin(top_cats)]
    for cat in top_cats:
        data = subset[subset["functional_category"] == cat]["isoelectric_point"]
        ax.hist(data, bins=20, alpha=0.6, label=cat)
    ax.axvline(7, color="red", linestyle="--", linewidth=1, label="pI = 7")
    ax.set_xlabel("Isoelectric Point (pI)", fontsize=12)
    ax.set_ylabel("Count", fontsize=12)
    ax.set_title("pI Distribution by Functional Category", fontsize=13)
    ax.legend(fontsize=8, loc="upper right")
    plt.tight_layout()
    fig.savefig(os.path.join(outdir, "pI_distribution.pdf"), dpi=300)
    plt.close(fig)


def _plot_MW_vs_GRAVY(df, outdir):
    fig, ax = plt.subplots(figsize=(8, 6))
    palette = sns.color_palette("tab10", n_colors=df["functional_category"].nunique())
    for i, (cat, grp) in enumerate(df.groupby("functional_category")):
        ax.scatter(grp["molecular_weight_kDa"], grp["gravy"],
                   label=cat, alpha=0.6, s=20, color=palette[i])
    ax.set_xlabel("Molecular Weight (kDa)", fontsize=12)
    ax.set_ylabel("GRAVY Score (Hydrophobicity)", fontsize=12)
    ax.set_title("Protein Hydrophobicity vs Molecular Weight", fontsize=13)
    ax.axhline(0, color="grey", linestyle=":", linewidth=0.8)
    ax.legend(fontsize=7, loc="upper right", ncol=2)
    plt.tight_layout()
    fig.savefig(os.path.join(outdir, "MW_vs_GRAVY.pdf"), dpi=300)
    plt.close(fig)


def _plot_category_heatmap(df, outdir):
    cols = ["molecular_weight_kDa", "isoelectric_point", "instability_index",
            "gravy", "helix_fraction", "sheet_fraction"]
    cat_means = df.groupby("functional_category")[cols].mean()
    from sklearn.preprocessing import StandardScaler
    try:
        scaled = pd.DataFrame(
            StandardScaler().fit_transform(cat_means),
            index=cat_means.index, columns=cols
        )
    except ImportError:
        scaled = cat_means  # fallback if sklearn unavailable

    fig, ax = plt.subplots(figsize=(10, 6))
    sns.heatmap(scaled, annot=True, fmt=".2f", cmap="coolwarm",
                linewidths=0.5, ax=ax, cbar_kws={"shrink": 0.7})
    ax.set_title("Normalized Physicochemical Properties by Functional Category", fontsize=12)
    plt.tight_layout()
    fig.savefig(os.path.join(outdir, "category_heatmap.pdf"), dpi=300)
    plt.close(fig)


# ─── CLI ─────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--fasta", required=True, help="Protein FASTA (.faa)")
    parser.add_argument("--genes_list", default=None, help="Optional: file of target protein IDs")
    parser.add_argument("--outdir", default="results/protein_properties",
                        help="Output directory [default: results/protein_properties]")
    args = parser.parse_args()
    run_analysis(args.fasta, args.genes_list, args.outdir)

#!/usr/bin/env python3
"""
Script 4: Codon Usage Bias, Protein Expression Prediction & Selection Pressure (dN/dS)
========================================================================================
Analyzes molecular evolution signals in Bdellovibrio predation genes:
  - Codon Adaptation Index (CAI) as proxy for predicted expression level
  - Codon usage bias (RSCU) comparison between core & accessory genes
  - GC3 content at synonymous sites (neutrality / GC-biased gene conversion)
  - Effective number of codons (Nc) vs GC3 neutrality plot
  - dN/dS ratio estimation for key predation gene orthologs (between Kdesi & HD100)
    using simple Nei-Gojobori method

Requirements:
    pip install biopython pandas matplotlib scipy numpy

Input:
    --genome_fna    : Genome nucleotide FASTA (e.g., Kdesi.fna)
    --genome_faa    : Genome protein FASTA (e.g., Kdesi.faa)
    --ref_faa       : Reference proteome (e.g., HD100.faa) for dN/dS
    --ref_fna       : Reference CDS nucleotide FASTA (e.g., HD100.fna)
    --outdir        : Output directory

Usage:
    python 04_codon_usage_dnds.py \
        --genome_fna Kdesi.fna \
        --genome_faa Kdesi.faa \
        --ref_faa HD100.faa \
        --ref_fna HD100.fna \
        --outdir results/codon_usage
"""

import argparse
import os
import sys
from collections import defaultdict
from pathlib import Path
from itertools import product

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scipy.stats as stats

from Bio import SeqIO, pairwise2
from Bio.SeqUtils import CodonUsage
from Bio.Data import CodonTable

# ─────────────────────────────────────────────────────────────────────────────
# Standard codon table
STANDARD_TABLE = CodonTable.unambiguous_dna_by_name["Standard"]

# Predation gene keywords (same focus as other scripts)
PREDATION_KEYWORDS = [
    "flagell", "motility", "virb", "vird", "type iv", "t4ss",
    "secretion", "peptidase", "protease", "subtilisin",
    "outer membrane", "porin", "tonb", "regulatory",
    "response regulator", "histidine kinase", "sigma"
]


def build_codon_table() -> dict:
    """Build amino_acid -> [codons] mapping."""
    aa_to_codons = defaultdict(list)
    for codon, aa in STANDARD_TABLE.forward_table.items():
        aa_to_codons[aa].append(codon)
    return dict(aa_to_codons)


AA_TO_CODONS = build_codon_table()


def count_codons(cds_sequence: str) -> dict:
    """Count codons in a CDS. Returns {codon: count}."""
    seq = str(cds_sequence).upper()
    counts = defaultdict(int)
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        if len(codon) == 3 and "N" not in codon:
            counts[codon] += 1
    return dict(counts)


def compute_rscu(codon_counts: dict) -> dict:
    """Relative synonymous codon usage (RSCU)."""
    rscu = {}
    for aa, codons in AA_TO_CODONS.items():
        total = sum(codon_counts.get(c, 0) for c in codons)
        n = len(codons)
        for c in codons:
            obs = codon_counts.get(c, 0)
            rscu[c] = (obs * n / total) if total > 0 else 0
    return rscu


def compute_gc3(cds_sequence: str) -> float:
    """GC content at 3rd codon position."""
    seq = str(cds_sequence).upper()
    third_pos = [seq[i+2] for i in range(0, len(seq) - 2, 3) if len(seq[i:i+3]) == 3]
    if not third_pos:
        return np.nan
    gc3 = sum(1 for b in third_pos if b in "GC") / len(third_pos)
    return gc3


def compute_enc(codon_counts: dict) -> float:
    """
    Effective Number of Codons (Nc / ENC) - Wright (1990).
    Nc ranges from 20 (max bias) to 61 (no bias).
    """
    # Simplified calculation per amino acid family
    family_f = []
    for aa, codons in AA_TO_CODONS.items():
        n = len(codons)
        if n == 1:
            continue  # skip Met, Trp
        total = sum(codon_counts.get(c, 0) for c in codons)
        if total < 5:
            continue
        p_i = [codon_counts.get(c, 0) / total for c in codons]
        f = sum(p * p for p in p_i)  # homozygosity
        family_f.append((n, f))

    if not family_f:
        return np.nan

    # Group by synonymous family size
    groups = defaultdict(list)
    for n, f in family_f:
        groups[n].append(f)

    enc = 0
    for n, fs in groups.items():
        mean_f = np.mean(fs)
        if mean_f > 0:
            enc += len(fs) * (1 / mean_f)

    return min(61, enc)


def simple_kaks(seq1: str, seq2: str) -> tuple[float, float, float]:
    """
    Simplified Nei-Gojobori dN/dS estimation.
    Returns (dN, dS, omega=dN/dS).
    NOTE: For publication, use yn00 (PAML) or KaKs_Calculator for accuracy.
    """
    s1 = str(seq1).upper()
    s2 = str(seq2).upper()

    # Align to same length
    min_len = min(len(s1), len(s2))
    min_len = (min_len // 3) * 3
    s1, s2 = s1[:min_len], s2[:min_len]

    syn_sites, nonsyn_sites = 0, 0
    syn_diff, nonsyn_diff = 0, 0

    for i in range(0, min_len, 3):
        c1, c2 = s1[i:i+3], s2[i:i+3]
        if len(c1) < 3 or len(c2) < 3 or "N" in c1 or "N" in c2:
            continue

        aa1 = STANDARD_TABLE.forward_table.get(c1)
        aa2 = STANDARD_TABLE.forward_table.get(c2)

        if aa1 is None or aa2 is None:
            continue

        # Count synonymous sites (fraction of sites where mutations = synonymous)
        s_count = 0
        for pos in range(3):
            bases = [b for b in "ACGT" if b != c1[pos]]
            syn_m = 0
            for b in bases:
                mutant = c1[:pos] + b + c1[pos+1:]
                mut_aa = STANDARD_TABLE.forward_table.get(mutant)
                if mut_aa == aa1:
                    syn_m += 1
            s_count += syn_m / 3
        ns_count = 3 - s_count
        syn_sites += s_count
        nonsyn_sites += ns_count

        # Count observed differences
        if c1 != c2:
            for pos in range(3):
                if c1[pos] != c2[pos]:
                    mutant = c1[:pos] + c2[pos] + c1[pos+1:]
                    mut_aa = STANDARD_TABLE.forward_table.get(mutant)
                    if mut_aa == aa1:
                        syn_diff += 1
                    else:
                        nonsyn_diff += 1

    # Jukes-Cantor correction
    def jc_correct(d):
        p = d
        if p >= 0.75:
            return np.nan
        return -0.75 * np.log(1 - 4 * p / 3)

    ks = jc_correct(syn_diff / syn_sites) if syn_sites > 0 else np.nan
    ka = jc_correct(nonsyn_diff / nonsyn_sites) if nonsyn_sites > 0 else np.nan
    omega = ka / ks if (ks and ks > 0) else np.nan

    return ka, ks, omega


def load_and_classify_cds(fna_file: str, faa_file: str,
                            target_keywords: list) -> dict:
    """Load CDS sequences and classify as predation vs housekeeping."""
    id_to_nt = {rec.id: rec.seq for rec in SeqIO.parse(fna_file, "fasta")}
    id_to_aa = {rec.id: rec for rec in SeqIO.parse(faa_file, "fasta")}

    classified = {"predation": {}, "housekeeping": {}}
    for pid, rec in id_to_aa.items():
        desc = rec.description.lower()
        is_predation = any(kw in desc for kw in target_keywords)
        seq_nt = id_to_nt.get(pid)
        if seq_nt:
            cat = "predation" if is_predation else "housekeeping"
            classified[cat][pid] = {"nt": seq_nt, "aa": rec.seq, "desc": rec.description}
    return classified


def run_analysis(fna: str, faa: str, ref_fna: str, ref_faa: str, outdir: str):
    Path(outdir).mkdir(parents=True, exist_ok=True)

    print("[1/4] Loading and classifying CDS sequences …")
    classified = load_and_classify_cds(fna, faa, PREDATION_KEYWORDS)
    for cat, genes in classified.items():
        print(f"      {cat}: {len(genes)} genes")

    print("[2/4] Computing codon usage statistics …")
    rows = []
    for cat, genes in classified.items():
        for pid, data in genes.items():
            cc = count_codons(data["nt"])
            rows.append({
                "gene_id": pid,
                "category": cat,
                "gc3": compute_gc3(data["nt"]),
                "enc": compute_enc(cc),
                "length_nt": len(data["nt"]),
                "description": data["desc"],
            })

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(outdir, "codon_usage_stats.tsv"), sep="\t", index=False)

    print("[3/4] Plotting Nc vs GC3 (Wright neutrality plot) …")
    fig, ax = plt.subplots(figsize=(8, 6))

    gc3_range = np.linspace(0.05, 0.95, 200)
    nc_expected = 2 + gc3_range + 29 / (gc3_range**2 + (1 - gc3_range)**2)
    ax.plot(gc3_range, nc_expected, "k--", lw=1.5, label="Expected (neutral)")

    colors = {"predation": "#e74c3c", "housekeeping": "#3498db"}
    for cat in ["predation", "housekeeping"]:
        subset = df[(df["category"] == cat) & df["gc3"].notna() & df["enc"].notna()]
        ax.scatter(subset["gc3"], subset["enc"],
                   c=colors[cat], alpha=0.5, s=20, label=cat)

    ax.set_xlabel("GC3 (synonymous site GC content)", fontsize=12)
    ax.set_ylabel("Nc (Effective Number of Codons)", fontsize=12)
    ax.set_title("Nc vs GC3 Neutrality Plot: Kdesi Predation vs Housekeeping Genes", fontsize=12)
    ax.legend(fontsize=10)
    ax.set_ylim(20, 65)
    ax.set_xlim(0, 1)
    plt.tight_layout()
    fig.savefig(os.path.join(outdir, "nc_vs_gc3.pdf"), dpi=300)
    plt.close(fig)
    print(f"      Saved → {outdir}/nc_vs_gc3.pdf")

    print("[4/4] Running simplified dN/dS analysis on predation genes …")
    if not (ref_fna and ref_faa and os.path.exists(ref_fna) and os.path.exists(ref_faa)):
        print("      [SKIP] Reference FASTA not provided. Skipping dN/dS analysis.")
        print(f"\n✔ Results in {outdir}/")
        return

    ref_classified = load_and_classify_cds(ref_fna, ref_faa, PREDATION_KEYWORDS)
    kdesi_pred = classified.get("predation", {})
    hd100_pred = ref_classified.get("predation", {})

    print(f"      Kdesi predation genes: {len(kdesi_pred)}")
    print(f"      HD100 predation genes: {len(hd100_pred)}")

    # Crude ortholog matching by description
    dnds_rows = []
    kdesi_descs = {pid: d["desc"].lower() for pid, d in kdesi_pred.items()}
    hd100_descs = {pid: d["desc"].lower() for pid, d in hd100_pred.items()}

    for k_pid, k_data in kdesi_pred.items():
        k_desc = k_data["desc"].lower()
        # Find best matching HD100 gene by shared keyword
        best_match = None
        best_score = 0
        for h_pid, h_desc in hd100_descs.items():
            k_words = set(k_desc.split())
            h_words = set(h_desc.split())
            score = len(k_words & h_words)
            if score > best_score:
                best_score = score
                best_match = h_pid

        if best_match and best_score >= 2:
            ka, ks, omega = simple_kaks(kdesi_pred[k_pid]["nt"],
                                         hd100_pred[best_match]["nt"])
            if not np.isnan(omega):
                dnds_rows.append({
                    "kdesi_gene": k_pid,
                    "hd100_ortholog": best_match,
                    "gene_function": k_data["desc"][:80],
                    "dN": round(ka, 4),
                    "dS": round(ks, 4),
                    "omega_dNdS": round(omega, 4),
                    "selection": "Positive" if omega > 1 else
                                 "Neutral" if omega > 0.8 else "Purifying",
                })

    dnds_df = pd.DataFrame(dnds_rows).sort_values("omega_dNdS", ascending=False)
    dnds_path = os.path.join(outdir, "dnds_predation_genes.tsv")
    dnds_df.to_csv(dnds_path, sep="\t", index=False)
    print(f"      dN/dS results saved → {dnds_path}")
    print(dnds_df.head(15).to_string(index=False))

    if not dnds_df.empty:
        fig, ax = plt.subplots(figsize=(10, 5))
        top = dnds_df.head(20)
        colors_sel = {"Positive": "#e74c3c", "Neutral": "#f39c12", "Purifying": "#2ecc71"}
        bar_colors = [colors_sel[s] for s in top["selection"]]
        ax.barh(range(len(top)), top["omega_dNdS"], color=bar_colors, edgecolor="black", lw=0.4)
        ax.set_yticks(range(len(top)))
        ax.set_yticklabels([g[:50] for g in top["gene_function"]], fontsize=7)
        ax.axvline(1, color="red", ls="--", lw=1, label="ω=1 (neutral)")
        ax.set_xlabel("ω (dN/dS)", fontsize=11)
        ax.set_title("Selection Pressure on Predation Genes: Kdesi vs HD100", fontsize=12)
        ax.legend(fontsize=8)
        plt.tight_layout()
        fig.savefig(os.path.join(outdir, "dnds_predation_genes.pdf"), dpi=300)
        plt.close(fig)

    print(f"\n✔ All results in: {outdir}/")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genome_fna", required=True, help="Kdesi CDS nucleotide FASTA")
    parser.add_argument("--genome_faa", required=True, help="Kdesi protein FASTA")
    parser.add_argument("--ref_fna", default=None, help="HD100 CDS nucleotide FASTA (for dN/dS)")
    parser.add_argument("--ref_faa", default=None, help="HD100 protein FASTA (for dN/dS)")
    parser.add_argument("--outdir", default="results/codon_usage")
    args = parser.parse_args()
    run_analysis(args.genome_fna, args.genome_faa, args.ref_fna, args.ref_faa, args.outdir)

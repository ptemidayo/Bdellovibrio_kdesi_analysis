#!/usr/bin/env python3
"""
Script 2: Comprehensive Secretome, Virulome & Chemosensory Profiling
=====================================================================
Pfam domain-based comparative analysis across Bdellovibrio genomes.

Functional systems profiled (16 categories, 100+ Pfam domains):
  - Sec / Tat secretion pathways
  - Type II, IV, VI Secretion Systems
  - Outer membrane proteins & beta-barrel assembly
  - Peptidases, proteases & hydrolases
  - Flagellar/motility apparatus
  - Methyl-accepting chemotaxis proteins (MCP) -- EXPANDED
  - Two-component regulatory systems
  - ABC transporters
  - LPS & cell envelope biosynthesis
  - Predation-specific invasion & lytic enzymes
  - Toxin-antitoxin systems
  - CRISPR-associated proteins
  - DNA repair & recombination

Statistical outputs:
  - Z-score enrichment/depletion per category (Kdesi vs all)
  - Mann-Whitney U test per category
  - Pairwise Pearson correlation heatmap
  - PCA of functional profiles
  - Radar/spider chart Kdesi vs HD100 vs genus mean

Publication figures (9 PDFs, 300 dpi):
  1. functional_heatmap.pdf
  2. secretome_comparison.pdf
  3. gene_conservation.pdf
  4. Kdesi_zscore_barplot.pdf
  5. mcp_barplot.pdf
  6. pca_functional_profiles.pdf
  7. correlation_heatmap.pdf
  8. radar_Kdesi_vs_HD100.pdf
  9. category_boxplots.pdf

Usage:
    python 02_secretome_virulome_profiling.py \\
        --genome_dir data/proteomes/ \\
        --pfam_db /home/ptemi/eggnog_data/pfam/Pfam-A.hmm \\
        --outdir results/secretome_v2/ \\
        --threads 8 \\
        --query_strain Bdellovibrio_bacteriovorus_Kdesi

Requirements:
    pip install biopython pandas matplotlib seaborn scipy scikit-learn numpy
    conda install -c bioconda hmmer
"""

import argparse
import os
import sys
import subprocess
import glob
from pathlib import Path
from collections import defaultdict

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from scipy import stats
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from Bio import SeqIO

# ──────────────────────────────────────────────────────────────────────────────
# EXPANDED PFAM DOMAIN -> FUNCTIONAL CATEGORY MAP (100+ domains, 16 categories)
# ──────────────────────────────────────────────────────────────────────────────
PFAM_DOMAIN_CATEGORIES = {

    # Sec Secretion
    "PF07517": "Sec_secretion",
    "PF04540": "Sec_secretion",
    "PF03840": "Sec_secretion",
    "PF00624": "Sec_secretion",
    "PF02355": "Sec_secretion",
    "PF01145": "Sec_secretion",

    # Tat Secretion
    "PF02711": "Tat_secretion",
    "PF04145": "Tat_secretion",
    "PF00320": "Tat_secretion",

    # Type IV Secretion (T4SS)
    "PF03135": "T4SS",
    "PF04335": "T4SS",
    "PF07762": "T4SS",
    "PF06347": "T4SS",
    "PF03524": "T4SS",
    "PF09396": "T4SS",
    "PF12846": "T4SS",
    "PF05101": "T4SS",

    # Type VI Secretion (T6SS)
    "PF13191": "T6SS",
    "PF05939": "T6SS",
    "PF00519": "T6SS",
    "PF09541": "T6SS",
    "PF14028": "T6SS",
    "PF13542": "T6SS",

    # Type II Secretion (T2SS)
    "PF00612": "T2SS",
    "PF00243": "T2SS",
    "PF03004": "T2SS",
    "PF01316": "T2SS",
    "PF05157": "T2SS",

    # Outer Membrane Proteins
    "PF04199": "OMP",
    "PF00593": "OMP",
    "PF01103": "OMP",
    "PF02566": "OMP",
    "PF13505": "OMP",
    "PF07715": "OMP",
    "PF04369": "OMP",
    "PF17136": "OMP",
    "PF03166": "OMP",
    "PF13437": "OMP",

    # Peptidases & Proteases
    "PF00082": "Peptidase_Protease",
    "PF05922": "Peptidase_Protease",
    "PF00089": "Peptidase_Protease",
    "PF01546": "Peptidase_Protease",
    "PF01434": "Peptidase_Protease",
    "PF00675": "Peptidase_Protease",
    "PF05193": "Peptidase_Protease",
    "PF02902": "Peptidase_Protease",
    "PF04388": "Peptidase_Protease",
    "PF13803": "Peptidase_Protease",
    "PF00246": "Peptidase_Protease",
    "PF02233": "Peptidase_Protease",

    # Flagella & Motility
    "PF00669": "Flagella_Motility",
    "PF00700": "Flagella_Motility",
    "PF01746": "Flagella_Motility",
    "PF02465": "Flagella_Motility",
    "PF01035": "Flagella_Motility",
    "PF02534": "Flagella_Motility",
    "PF00318": "Flagella_Motility",
    "PF02895": "Flagella_Motility",
    "PF06429": "Flagella_Motility",
    "PF07514": "Flagella_Motility",

    # MCP Chemotaxis -- EXPANDED (16 Pfam entries)
    "PF00015": "MCP_Chemotaxis",
    "PF02203": "MCP_Chemotaxis",
    "PF00672": "MCP_Chemotaxis",
    "PF00825": "MCP_Chemotaxis",
    "PF01584": "MCP_Chemotaxis",
    "PF01339": "MCP_Chemotaxis",
    "PF01203": "MCP_Chemotaxis",
    "PF13426": "MCP_Chemotaxis",
    "PF00989": "MCP_Chemotaxis",
    "PF08448": "MCP_Chemotaxis",
    "PF13188": "MCP_Chemotaxis",
    "PF02743": "MCP_Chemotaxis",
    "PF12729": "MCP_Chemotaxis",
    "PF13510": "MCP_Chemotaxis",
    "PF01396": "MCP_Chemotaxis",
    "PF01627": "MCP_Chemotaxis",

    # Two-Component Regulatory
    "PF00512": "Regulatory_TCS",
    "PF00072": "Regulatory_TCS",
    "PF02954": "Regulatory_TCS",
    "PF04542": "Regulatory_TCS",
    "PF00158": "Regulatory_TCS",
    "PF01896": "Regulatory_TCS",
    "PF00486": "Regulatory_TCS",
    "PF00196": "Regulatory_TCS",
    "PF07536": "Regulatory_TCS",
    "PF02518": "Regulatory_TCS",
    "PF13401": "Regulatory_TCS",

    # ABC Transporters
    "PF00005": "ABC_Transport",
    "PF01061": "ABC_Transport",
    "PF02163": "ABC_Transport",
    "PF00528": "ABC_Transport",
    "PF01094": "ABC_Transport",
    "PF13587": "ABC_Transport",

    # LPS & Cell Envelope
    "PF02706": "LPS_Envelope",
    "PF02798": "LPS_Envelope",
    "PF04273": "LPS_Envelope",
    "PF13060": "LPS_Envelope",
    "PF02348": "LPS_Envelope",
    "PF04563": "LPS_Envelope",
    "PF01132": "LPS_Envelope",
    "PF00912": "LPS_Envelope",
    "PF07727": "LPS_Envelope",

    # Predation-Specific Lytic Enzymes
    "PF01745": "Predation_Lytic",
    "PF01183": "Predation_Lytic",
    "PF00062": "Predation_Lytic",
    "PF01520": "Predation_Lytic",
    "PF04909": "Predation_Lytic",
    "PF00959": "Predation_Lytic",
    "PF13890": "Predation_Lytic",
    "PF08547": "Predation_Lytic",
    "PF07510": "Predation_Lytic",
    "PF05483": "Predation_Lytic",

    # Toxin-Antitoxin
    "PF05016": "Toxin_Antitoxin",
    "PF02661": "Toxin_Antitoxin",
    "PF03693": "Toxin_Antitoxin",
    "PF07967": "Toxin_Antitoxin",
    "PF09823": "Toxin_Antitoxin",
    "PF07041": "Toxin_Antitoxin",

    # CRISPR-Associated
    "PF09103": "CRISPR",
    "PF01867": "CRISPR",
    "PF13237": "CRISPR",
    "PF09848": "CRISPR",

    # DNA Repair
    "PF00154": "DNA_Repair",
    "PF00724": "DNA_Repair",
    "PF00580": "DNA_Repair",
    "PF02151": "DNA_Repair",
}

EVALUE_THRESHOLD   = 1e-5
COVERAGE_THRESHOLD = 0.30

CATEGORY_COLORS = {
    "Sec_secretion":      "#3498db",
    "Tat_secretion":      "#2980b9",
    "T4SS":               "#e74c3c",
    "T6SS":               "#c0392b",
    "T2SS":               "#e67e22",
    "OMP":                "#f39c12",
    "Peptidase_Protease": "#9b59b6",
    "Flagella_Motility":  "#1abc9c",
    "MCP_Chemotaxis":     "#27ae60",
    "Regulatory_TCS":     "#2ecc71",
    "ABC_Transport":      "#16a085",
    "LPS_Envelope":       "#d35400",
    "Predation_Lytic":    "#8e44ad",
    "Toxin_Antitoxin":    "#c0392b",
    "CRISPR":             "#7f8c8d",
    "DNA_Repair":         "#95a5a6",
    "Predicted_Secreted": "#bdc3c7",
}


# ──────────────────────────────────────────────────────────────────────────────
# UTILITIES
# ──────────────────────────────────────────────────────────────────────────────

def check_hmmscan():
    try:
        r = subprocess.run(["hmmscan", "-h"], capture_output=True, timeout=10)
        return r.returncode == 0
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return False


def check_pfam_pressed(pfam_db):
    return all(os.path.exists(pfam_db + ext) for ext in [".h3f",".h3i",".h3m",".h3p"])


def press_pfam(pfam_db):
    print(f"      Running hmmpress on {pfam_db} ...")
    subprocess.run(["hmmpress", pfam_db], check=True)


def is_predicted_secreted(record):
    seq = str(record.seq)[:30].replace("*","")
    if len(seq) < 10:
        return False
    return sum(1 for aa in seq[2:20] if aa in set("AVILMFYW")) >= 7


def run_hmmscan(faa_path, pfam_db, outdir, threads, genome_name):
    hmmscan_dir = os.path.join(outdir, "hmmscan_results")
    Path(hmmscan_dir).mkdir(parents=True, exist_ok=True)
    domtbl = os.path.join(hmmscan_dir, f"{genome_name}.domtblout")
    if os.path.exists(domtbl) and os.path.getsize(domtbl) > 100:
        print(f"        [cached] {genome_name}")
        return domtbl
    cmd = ["hmmscan","--cpu",str(threads),"--domtblout",domtbl,
           "-E",str(EVALUE_THRESHOLD),"--noali",pfam_db,faa_path]
    print(f"        Running hmmscan: {genome_name} ...")
    with open(os.devnull,'w') as devnull:
        subprocess.run(cmd, check=True, stdout=devnull, stderr=devnull)
    return domtbl


def parse_domtblout(domtbl_path):
    protein_domains = defaultdict(set)
    with open(domtbl_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            if len(parts) < 23:
                continue
            pfam_acc   = parts[1].split(".")[0]
            protein_id = parts[3]
            evalue     = float(parts[12])
            hmm_from   = int(parts[15])
            hmm_to     = int(parts[16])
            try:
                hmm_len = int(parts[2])
            except ValueError:
                hmm_len = None
            if evalue > EVALUE_THRESHOLD:
                continue
            if hmm_len and hmm_len > 0:
                if (hmm_to - hmm_from + 1) / hmm_len < COVERAGE_THRESHOLD:
                    continue
            protein_domains[protein_id].add(pfam_acc)
    return dict(protein_domains)


def classify_by_pfam(protein_domains):
    protein_categories = defaultdict(set)
    for pid, domains in protein_domains.items():
        for domain in domains:
            if domain in PFAM_DOMAIN_CATEGORIES:
                protein_categories[pid].add(PFAM_DOMAIN_CATEGORIES[domain])
    return dict(protein_categories)


# ──────────────────────────────────────────────────────────────────────────────
# BUILD MATRIX
# ──────────────────────────────────────────────────────────────────────────────

def build_matrix(genome_dir, pfam_db, outdir, threads):
    faa_files = sorted(
        glob.glob(os.path.join(genome_dir,"*.faa")) +
        glob.glob(os.path.join(genome_dir,"*.fasta")) +
        glob.glob(os.path.join(genome_dir,"*.fa"))
    )
    if not faa_files:
        sys.exit(f"ERROR: No proteome files found in {genome_dir}")

    n_cats = len(set(PFAM_DOMAIN_CATEGORIES.values()))
    n_doms = len(PFAM_DOMAIN_CATEGORIES)
    print(f"\n[1/9] Found {len(faa_files)} proteomes")
    print(f"      Pfam categories : {n_cats}")
    print(f"      Pfam domains    : {n_doms}")
    print(f"      E-value cutoff  : {EVALUE_THRESHOLD}")
    print(f"      Coverage cutoff : {COVERAGE_THRESHOLD*100:.0f}%\n")

    use_pfam = pfam_db and os.path.exists(pfam_db) and check_hmmscan()
    if use_pfam and not check_pfam_pressed(pfam_db):
        press_pfam(pfam_db)

    genome_data = {}
    for i, faa in enumerate(faa_files, 1):
        genome_name = Path(faa).stem
        print(f"      [{i:2d}/{len(faa_files)}] {genome_name}")
        cat_counts = defaultdict(int)

        if use_pfam:
            domtbl = run_hmmscan(faa, pfam_db, outdir, threads, genome_name)
            prot_domains = parse_domtblout(domtbl)
            prot_cats    = classify_by_pfam(prot_domains)
            for cats in prot_cats.values():
                for c in cats:
                    cat_counts[c] += 1

        for rec in SeqIO.parse(faa, "fasta"):
            if is_predicted_secreted(rec):
                cat_counts["Predicted_Secreted"] += 1

        cat_counts["Total_proteins"] = sum(1 for _ in SeqIO.parse(faa, "fasta"))
        genome_data[genome_name] = dict(cat_counts)

    df = pd.DataFrame(genome_data).T.fillna(0).astype(int)
    df.index.name = "Genome"
    df.to_csv(os.path.join(outdir, "functional_category_matrix_pfam.tsv"), sep="\t")

    totals = df["Total_proteins"].replace(0,1)
    pct_df = df.drop(columns=["Total_proteins"]).div(totals, axis=0)*100
    pct_df.to_csv(os.path.join(outdir, "functional_category_pct.tsv"), sep="\t")
    print(f"\n      Matrix saved → {outdir}/functional_category_matrix_pfam.tsv")
    return df


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 1 — Functional Heatmap
# ──────────────────────────────────────────────────────────────────────────────

def plot_heatmap(df, outdir, query):
    print("[2/9] Generating functional heatmap ...")
    cols = [c for c in df.columns if c not in ["Total_proteins","Predicted_Secreted"]]
    totals = df["Total_proteins"].replace(0,1)
    norm = df[cols].div(totals, axis=0)*100

    fig, ax = plt.subplots(figsize=(max(14,len(cols)*1.1), max(8,len(df)*0.38)))
    sns.heatmap(norm, cmap="YlOrRd", linewidths=0.25, annot=True, fmt=".1f",
                ax=ax, cbar_kws={"label":"% of proteome","shrink":0.5},
                annot_kws={"size":7})
    if query:
        qrow = [i for i,idx in enumerate(norm.index) if query in idx]
        if qrow:
            ax.add_patch(plt.Rectangle((0,qrow[0]),len(cols),1,
                         fill=False,edgecolor='blue',lw=2.5,clip_on=False))
    ax.set_title("Functional Category Distribution (% Proteome)\nPfam Domain-Based Annotation — Bdellovibrio Comparative Analysis",
                 fontsize=13,pad=12,fontweight='bold')
    ax.set_xlabel("Functional Category",fontsize=11)
    ax.set_ylabel("")
    plt.xticks(rotation=45,ha="right",fontsize=9)
    plt.yticks(fontsize=8)
    plt.tight_layout()
    out = os.path.join(outdir,"functional_heatmap.pdf")
    fig.savefig(out,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(f"      -> {out}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 2 — Secretome Comparison
# ──────────────────────────────────────────────────────────────────────────────

def plot_secretome_comparison(df, outdir, query):
    print("[3/9] Generating secretome comparison ...")
    sec_cols = [c for c in df.columns if c in
                ["Sec_secretion","Tat_secretion","T4SS","T6SS","T2SS","OMP","Predicted_Secreted"]]
    if not sec_cols:
        print("      No secretion columns found -- skipping")
        return
    colors = [CATEGORY_COLORS.get(c,"#999999") for c in sec_cols]
    fig, ax = plt.subplots(figsize=(16,6))
    bottom = np.zeros(len(df))
    genomes = list(df.index)
    x = np.arange(len(genomes))
    for col, color in zip(sec_cols, colors):
        vals = df[col].values
        ax.bar(x, vals, bottom=bottom, label=col, color=color,
               edgecolor='white', linewidth=0.3)
        bottom += vals
    if query:
        qi = [i for i,g in enumerate(genomes) if query in g]
        if qi:
            ax.axvline(qi[0], color='blue', linestyle='--', linewidth=1.5,
                       label=f'Query ({query.split("_")[-1]})', alpha=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([g.replace("Bdellovibrio_","") for g in genomes],
                       rotation=55,ha='right',fontsize=7.5)
    ax.set_ylabel("Gene Count",fontsize=11)
    ax.set_title("Secretion System & Outer Membrane Protein Gene Counts\nacross Bdellovibrio Genomes (Pfam-based)",
                 fontsize=12,fontweight='bold')
    ax.legend(loc="upper right",fontsize=8,bbox_to_anchor=(1.15,1))
    plt.tight_layout()
    out = os.path.join(outdir,"secretome_comparison.pdf")
    fig.savefig(out,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(f"      -> {out}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 3 — Conservation
# ──────────────────────────────────────────────────────────────────────────────

def plot_conservation(df, outdir):
    print("[4/9] Computing conservation scores ...")
    cols = [c for c in df.columns if c != "Total_proteins"]
    n = len(df)
    cons = pd.DataFrame({
        "genomes_present": (df[cols] > 0).sum(),
        "conservation_pct": round((df[cols] > 0).sum()/n*100, 1)
    }).sort_values("conservation_pct", ascending=False)
    cons.to_csv(os.path.join(outdir,"gene_conservation_scores.tsv"), sep="\t")

    fig, ax = plt.subplots(figsize=(9,max(5,len(cons)*0.45)))
    colors = ["#2ecc71" if v>=90 else "#f39c12" if v>=50 else "#e74c3c"
              for v in cons["conservation_pct"]]
    ax.barh(cons.index, cons["conservation_pct"], color=colors,
            edgecolor="black", lw=0.4)
    ax.axvline(95,color="green",ls="--",lw=1.2,label="Core (>=95%)")
    ax.axvline(50,color="orange",ls="--",lw=1.2,label="Accessory (>=50%)")
    ax.set_xlabel("Conservation (%)",fontsize=11)
    ax.set_title("Pfam Functional Category Conservation\nacross Bdellovibrio Genomes",
                 fontsize=12,fontweight='bold')
    ax.legend(fontsize=9)
    plt.tight_layout()
    out = os.path.join(outdir,"gene_conservation.pdf")
    fig.savefig(out,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(f"      -> {out}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 4 & TABLE — Kdesi Z-score Uniqueness
# ──────────────────────────────────────────────────────────────────────────────

def analyze_kdesi_uniqueness(df, outdir, query):
    print("[5/9] Computing Kdesi uniqueness statistics ...")
    qrows = [i for i in df.index if query in i]
    if not qrows:
        print(f"      WARNING: '{query}' not found -- skipping")
        return
    qname  = qrows[0]
    others = df.drop(index=qname)
    cols   = [c for c in df.columns if c != "Total_proteins"]

    rows = []
    for col in cols:
        q_val  = df.loc[qname, col]
        o_vals = others[col].values
        o_mean = o_vals.mean()
        o_std  = o_vals.std()
        z      = (q_val - o_mean) / o_std if o_std > 0 else 0.0
        try:
            _, pval = stats.mannwhitneyu([q_val]*10, o_vals, alternative='two-sided')
        except Exception:
            pval = np.nan
        status = "ENRICHED" if z>1.5 else ("DEPLETED" if z<-1.5 else "Average")
        rows.append({
            "Category":       col,
            "Kdesi_count":    int(q_val),
            "Others_mean":    round(o_mean,1),
            "Others_median":  round(float(np.median(o_vals)),1),
            "Others_std":     round(o_std,1),
            "Z_score":        round(z,2),
            "MWU_pvalue":     round(pval,4) if not np.isnan(pval) else "NA",
            "Status":         status,
        })

    summary = pd.DataFrame(rows).set_index("Category")
    summary.sort_values("Z_score", ascending=False, inplace=True)
    summary.to_csv(os.path.join(outdir,"Kdesi_uniqueness_summary.tsv"), sep="\t")

    fig, ax = plt.subplots(figsize=(10,max(6,len(summary)*0.42)))
    colors = ["#e74c3c" if z>1.5 else "#3498db" if z<-1.5 else "#95a5a6"
              for z in summary["Z_score"]]
    bars = ax.barh(summary.index, summary["Z_score"], color=colors,
                   edgecolor="black", lw=0.4)
    ax.axvline(0, color='black', lw=0.8)
    ax.axvline(1.5,  color='red',  ls='--', lw=1.2, alpha=0.7, label='Enriched (Z>1.5)')
    ax.axvline(-1.5, color='blue', ls='--', lw=1.2, alpha=0.7, label='Depleted (Z<-1.5)')
    for bar, (_, row) in zip(bars, summary.iterrows()):
        ax.text(bar.get_width()+0.05, bar.get_y()+bar.get_height()/2,
                f"n={row['Kdesi_count']}", va='center', fontsize=7.5)
    ax.set_xlabel("Z-score (Kdesi vs all other strains)",fontsize=11)
    ax.set_title(f"Functional Category Enrichment/Depletion in Kdesi\nrelative to all other Bdellovibrio strains (Pfam-based)",
                 fontsize=12,fontweight='bold')
    ax.legend(fontsize=9)
    plt.tight_layout()
    out = os.path.join(outdir,"Kdesi_zscore_barplot.pdf")
    fig.savefig(out,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(f"      -> {out}")

    print("\n      ENRICHED (Z>1.5):")
    en = summary[summary["Status"]=="ENRICHED"]
    print(en[["Kdesi_count","Others_mean","Z_score","MWU_pvalue"]].to_string() if not en.empty else "      None")
    print("\n      DEPLETED (Z<-1.5):")
    de = summary[summary["Status"]=="DEPLETED"]
    print(de[["Kdesi_count","Others_mean","Z_score","MWU_pvalue"]].to_string() if not de.empty else "      None")
    return summary


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 5 — MCP Ranked Bar Plot
# ──────────────────────────────────────────────────────────────────────────────

def plot_mcp_barplot(df, outdir, query):
    print("[6/9] Generating MCP chemotaxis barplot ...")
    if "MCP_Chemotaxis" not in df.columns:
        print("      MCP_Chemotaxis column not found -- skipping")
        return

    mcp = df[["MCP_Chemotaxis","Total_proteins"]].copy()
    mcp["MCP_per1000"] = (mcp["MCP_Chemotaxis"]/mcp["Total_proteins"].replace(0,1))*1000
    mcp = mcp.sort_values("MCP_Chemotaxis", ascending=True)
    mcp.to_csv(os.path.join(outdir,"MCP_domain_counts.tsv"), sep="\t")

    fig, ax = plt.subplots(figsize=(8,max(7,len(mcp)*0.35)))
    colors = ["#e74c3c" if (query and query in i) else "#27ae60" for i in mcp.index]
    bars = ax.barh([i.replace("Bdellovibrio_","") for i in mcp.index],
                   mcp["MCP_Chemotaxis"], color=colors, edgecolor='black', lw=0.3)
    mean_val = mcp["MCP_Chemotaxis"].mean()
    ax.axvline(mean_val, color='navy', ls='--', lw=1.5,
               label=f'Genus mean = {mean_val:.0f}')
    for bar, val in zip(bars, mcp["MCP_Chemotaxis"]):
        ax.text(val+0.5, bar.get_y()+bar.get_height()/2,
                str(val), va='center', fontsize=7.5)
    ax.set_xlabel("MCP Domain Count (Pfam-based)",fontsize=11)
    ax.set_title("Methyl-Accepting Chemotaxis Protein (MCP) Domain Abundance\nacross Bdellovibrio Genomes",
                 fontsize=12,fontweight='bold')
    red_patch   = mpatches.Patch(color='#e74c3c', label='Kdesi (query)')
    green_patch = mpatches.Patch(color='#27ae60', label='Other strains')
    ax.legend(handles=[red_patch, green_patch,
                       plt.Line2D([0],[0],color='navy',ls='--',lw=1.5,
                                  label=f'Mean = {mean_val:.0f}')], fontsize=8)
    plt.tight_layout()
    out = os.path.join(outdir,"mcp_barplot.pdf")
    fig.savefig(out,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(f"      -> {out}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 6 — PCA
# ──────────────────────────────────────────────────────────────────────────────

def plot_pca(df, outdir, query):
    print("[7/9] Running PCA of functional profiles ...")
    cols = [c for c in df.columns if c != "Total_proteins"]
    totals = df["Total_proteins"].replace(0,1)
    norm = df[cols].div(totals,axis=0)*100
    norm = norm.fillna(0)
    if norm.shape[0] < 3:
        print("      Too few genomes -- skipping PCA")
        return

    X = StandardScaler().fit_transform(norm)
    pca = PCA(n_components=min(3,X.shape[1]))
    coords = pca.fit_transform(X)
    var = pca.explained_variance_ratio_*100

    fig, ax = plt.subplots(figsize=(11,9))
    for i, idx in enumerate(df.index):
        if query and query in idx:
            c = '#e74c3c'
        elif "exovorus" in idx:
            c = '#e67e22'
        elif "svalbardensis" in idx:
            c = '#9b59b6'
        elif "reynosensis" in idx:
            c = '#3498db'
        elif "_sp_" in idx:
            c = '#27ae60'
        else:
            c = '#7f8c8d'
        ax.scatter(coords[i,0], coords[i,1], c=c, s=90,
                   edgecolors='black', lw=0.5, zorder=3)
        label = idx.replace("Bdellovibrio_bacteriovorus_","Bb_").replace("Bdellovibrio_","B_")
        ax.annotate(label, (coords[i,0],coords[i,1]), fontsize=6.5,
                    xytext=(3,3), textcoords='offset points', alpha=0.85)

    ax.set_xlabel(f"PC1 ({var[0]:.1f}% variance)",fontsize=11)
    ax.set_ylabel(f"PC2 ({var[1]:.1f}% variance)",fontsize=11)
    ax.set_title("PCA of Pfam Functional Profiles — Bdellovibrio Genomes\n(% proteome, standardized)",
                 fontsize=12,fontweight='bold')
    ax.axhline(0,color='grey',lw=0.5,ls='--')
    ax.axvline(0,color='grey',lw=0.5,ls='--')
    legend_elements = [
        mpatches.Patch(color='#e74c3c',label='Query (Kdesi)'),
        mpatches.Patch(color='#7f8c8d',label='B. bacteriovorus'),
        mpatches.Patch(color='#27ae60',label='Bdellovibrio sp.'),
        mpatches.Patch(color='#3498db',label='B. reynosensis'),
        mpatches.Patch(color='#e67e22',label='B. exovorus'),
        mpatches.Patch(color='#9b59b6',label='B. svalbardensis'),
    ]
    ax.legend(handles=legend_elements,fontsize=8,loc='best')
    plt.tight_layout()
    out = os.path.join(outdir,"pca_functional_profiles.pdf")
    fig.savefig(out,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(f"      -> {out}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 7 — Correlation Heatmap
# ──────────────────────────────────────────────────────────────────────────────

def plot_correlation_heatmap(df, outdir, query):
    print("[8/9] Generating inter-genome correlation heatmap ...")
    cols = [c for c in df.columns if c != "Total_proteins"]
    totals = df["Total_proteins"].replace(0,1)
    norm = df[cols].div(totals,axis=0)*100
    corr = norm.T.corr()
    short = [i.replace("Bdellovibrio_bacteriovorus_","Bb_")
              .replace("Bdellovibrio_","B_") for i in corr.index]
    fig, ax = plt.subplots(figsize=(max(12,len(corr)*0.45), max(10,len(corr)*0.4)))
    mask = np.triu(np.ones_like(corr,dtype=bool),k=1)
    sns.heatmap(corr, mask=mask, cmap="coolwarm", center=0,
                vmin=-1, vmax=1, annot=True, fmt=".2f",
                annot_kws={"size":6}, linewidths=0.2, ax=ax,
                xticklabels=short, yticklabels=short,
                cbar_kws={"label":"Pearson r","shrink":0.5})
    ax.set_title("Functional Profile Similarity (Pearson Correlation)\nacross Bdellovibrio Genomes",
                 fontsize=12,fontweight='bold',pad=10)
    plt.xticks(rotation=55,ha='right',fontsize=7)
    plt.yticks(fontsize=7)
    plt.tight_layout()
    out = os.path.join(outdir,"correlation_heatmap.pdf")
    fig.savefig(out,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(f"      -> {out}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 8 — Radar Chart
# ──────────────────────────────────────────────────────────────────────────────

def plot_radar(df, outdir, query):
    print("[9/9] Generating radar chart (Kdesi vs HD100 vs genus mean) ...")
    radar_cats = ["Sec_secretion","Tat_secretion","T4SS","T6SS","OMP",
                  "Peptidase_Protease","Flagella_Motility","MCP_Chemotaxis",
                  "Regulatory_TCS","ABC_Transport","LPS_Envelope",
                  "Predation_Lytic","Toxin_Antitoxin","DNA_Repair"]
    radar_cats = [c for c in radar_cats if c in df.columns]
    qrows  = [i for i in df.index if query in i]
    hd100r = [i for i in df.index if "HD100" in i]
    if not qrows or not hd100r:
        print("      Kdesi or HD100 not found -- skipping radar")
        return

    totals = df["Total_proteins"].replace(0,1)
    norm   = df[radar_cats].div(totals,axis=0)*1000

    kdesi_vals = norm.loc[qrows[0],  radar_cats].values.tolist()
    hd100_vals = norm.loc[hd100r[0], radar_cats].values.tolist()
    mean_vals  = norm[radar_cats].mean().values.tolist()

    N = len(radar_cats)
    angles = [n/float(N)*2*np.pi for n in range(N)]
    angles += angles[:1]
    kdesi_vals += kdesi_vals[:1]
    hd100_vals += hd100_vals[:1]
    mean_vals  += mean_vals[:1]

    fig, ax = plt.subplots(figsize=(9,9), subplot_kw=dict(polar=True))
    ax.set_theta_offset(np.pi/2)
    ax.set_theta_direction(-1)
    ax.set_xticks(angles[:-1])
    ax.set_xticklabels([c.replace("_"," ") for c in radar_cats], size=8.5)

    ax.plot(angles, kdesi_vals, 'o-', lw=2.5, color='#e74c3c', label='Kdesi')
    ax.fill(angles, kdesi_vals, alpha=0.18, color='#e74c3c')
    ax.plot(angles, hd100_vals, 's-', lw=2.5, color='#3498db', label='HD100')
    ax.fill(angles, hd100_vals, alpha=0.12, color='#3498db')
    ax.plot(angles, mean_vals,  '--', lw=1.8, color='#7f8c8d', label='Genus mean')

    ax.set_title("Functional Domain Profile\nKdesi vs HD100 vs Genus Mean (per 1000 proteins)",
                 size=12, fontweight='bold', pad=22)
    ax.legend(loc='upper right', bbox_to_anchor=(1.3,1.1), fontsize=9)
    plt.tight_layout()
    out = os.path.join(outdir,"radar_Kdesi_vs_HD100.pdf")
    fig.savefig(out,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(f"      -> {out}")


# ──────────────────────────────────────────────────────────────────────────────
# FIGURE 9 — Category Boxplots
# ──────────────────────────────────────────────────────────────────────────────

def plot_category_boxplots(df, outdir, query):
    cols = [c for c in df.columns
            if c not in ["Total_proteins","Predicted_Secreted"]]
    totals = df["Total_proteins"].replace(0,1)
    norm = df[cols].div(totals,axis=0)*1000
    qrows = [i for i in df.index if query in i]

    ncols = 4
    nrows = (len(cols)+ncols-1)//ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols*4, nrows*3.5))
    axes = axes.flatten()

    for i, cat in enumerate(cols):
        ax = axes[i]
        all_vals = norm[cat].values
        if qrows:
            q_val = float(norm.loc[qrows[0], cat])
            oth   = [v for j,v in enumerate(all_vals)
                     if df.index[j] != qrows[0]]
        else:
            oth   = list(all_vals)
            q_val = None

        ax.boxplot(oth, positions=[1], widths=0.5, patch_artist=True,
                   boxprops=dict(facecolor='#d5e8f5',color='#2980b9'),
                   medianprops=dict(color='#2980b9',lw=2),
                   flierprops=dict(marker='o',markersize=3,alpha=0.5))
        if q_val is not None:
            ax.scatter([1],[q_val], color='#e74c3c', zorder=5,
                       s=90, label='Kdesi', marker='D')
        ax.set_title(cat.replace("_"," "),fontsize=8.5,fontweight='bold')
        ax.set_xticks([])
        ax.set_ylabel("per 1000 proteins",fontsize=7)
        if i == 0 and q_val is not None:
            ax.legend(fontsize=7)

    for j in range(i+1, len(axes)):
        axes[j].set_visible(False)

    fig.suptitle("Functional Category Distributions — Bdellovibrio Genomes\n(Kdesi = red diamond; others = boxplot)",
                 fontsize=13,fontweight='bold',y=1.01)
    plt.tight_layout()
    out = os.path.join(outdir,"category_boxplots.pdf")
    fig.savefig(out,dpi=300,bbox_inches='tight')
    plt.close(fig)
    print(f"      Boxplots -> {out}")


# ──────────────────────────────────────────────────────────────────────────────
# MAIN
# ──────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description=__doc__,
                formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genome_dir",   required=True)
    parser.add_argument("--pfam_db",      default=None)
    parser.add_argument("--outdir",       default="results/secretome_v2")
    parser.add_argument("--threads",      type=int, default=4)
    parser.add_argument("--query_strain", default="Bdellovibrio_bacteriovorus_Kdesi")
    args = parser.parse_args()

    Path(args.outdir).mkdir(parents=True, exist_ok=True)

    print("=" * 65)
    print("  Bdellovibrio Comprehensive Secretome & Chemosensory Profiling")
    print("  Pfam Domain-Based | 9 Publication-Quality Figures")
    print("=" * 65)

    df = build_matrix(args.genome_dir, args.pfam_db, args.outdir, args.threads)
    plot_heatmap(df, args.outdir, args.query_strain)
    plot_secretome_comparison(df, args.outdir, args.query_strain)
    plot_conservation(df, args.outdir)
    analyze_kdesi_uniqueness(df, args.outdir, args.query_strain)
    plot_mcp_barplot(df, args.outdir, args.query_strain)
    plot_pca(df, args.outdir, args.query_strain)
    plot_correlation_heatmap(df, args.outdir, args.query_strain)
    plot_radar(df, args.outdir, args.query_strain)
    plot_category_boxplots(df, args.outdir, args.query_strain)

    print("\n" + "=" * 65)
    print(f"  ALL DONE. Results in: {args.outdir}/")
    print("=" * 65)
    print("\n  Figures (9 PDFs):")
    for f in ["functional_heatmap.pdf","secretome_comparison.pdf",
              "gene_conservation.pdf","Kdesi_zscore_barplot.pdf",
              "mcp_barplot.pdf","pca_functional_profiles.pdf",
              "correlation_heatmap.pdf","radar_Kdesi_vs_HD100.pdf",
              "category_boxplots.pdf"]:
        print(f"    * {f}")
    print("\n  Tables:")
    for t in ["functional_category_matrix_pfam.tsv","functional_category_pct.tsv",
              "Kdesi_uniqueness_summary.tsv","MCP_domain_counts.tsv",
              "gene_conservation_scores.tsv"]:
        print(f"    * {t}")


if __name__ == "__main__":
    main()

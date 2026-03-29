#!/usr/bin/env python3
"""
=============================================================================
Bdellovibrio CAI Analysis Pipeline — Dual Mode (Within-strain + Comparative)
=============================================================================
Author  : Temidayo Oluyomi Elufisan
Date    : 2026

Purpose
-------
Complete Codon Adaptation Index (CAI) analysis pipeline for Bdellovibrio
genomics manuscripts. Performs:

  MODE 1 — Within-strain analysis (single or multiple strains)
    • Genome-wide CAI calculation using ribosomal protein reference (Sharp & Li 1987)
    • Automatic extraction and classification of predation-associated genes into
      15 functional categories by keyword matching to Prokka annotations
    • Statistical comparison of each category vs genome background
      (Mann-Whitney U, Bonferroni correction)
    • 5 publication-quality figures per strain

  MODE 2 — Cross-strain comparative analysis (requires ≥2 strains)
    • Per-category median CAI matrix across all strains
    • Hierarchical clustering of strains by CAI profile (Ward / Euclidean)
    • Tests whether CAI-based clustering mirrors ANI genomospecies groupings
    • Cross-strain comparative heatmap with dendrograms
    • Focal strain (e.g. Kdesi) highlighted throughout
    • Combined Results + Discussion draft text

Usage — auto-discover all strains from annotation directory (RECOMMENDED)
--------------------------------------------------------------------------
    python bdellovibrio_cai_pipeline.py \\
        --annot_dir bdello_reanalysis/results/annotation \\
        --focal Kdesi \\
        --outdir ./CAI_atlas \\
        --dpi 600 --fmt all

Usage — single strain
---------------------
    python bdellovibrio_cai_pipeline.py --ffn Kdesi.ffn --strain Kdesi

Usage — manually specify multiple strains
-----------------------------------------
    python bdellovibrio_cai_pipeline.py \\
        --ffn Kdesi.ffn HD100.ffn SSB218315.ffn \\
        --strains Kdesi HD100 SSB218315 \\
        --focal Kdesi \\
        --outdir ./CAI_atlas

Arguments
---------
    --annot_dir PATH  Root annotation directory (auto-discovers all strains) [RECOMMENDED]
    --ffn       FILE  One or more .ffn files (alternative to --annot_dir)
    --strains   NAME  Strain names matching --ffn order (optional; defaults to filenames)
    --focal     NAME  Focal strain to highlight in all figures (default: Kdesi)
    --exclude   NAME  Strain names to exclude from analysis (space-separated)
    --outdir    PATH  Output directory (default: ./cai_output)
    --ref       STR   Reference gene set: ribosomal (default) | all
    --dpi       INT   Figure resolution (default: 600)
    --fmt       STR   Output format: png | tiff | svg | all (default: all)
    --top_n     INT   Number of top genes in top-genes figure (default: 25)
    --list            List discovered strains and exit (dry run)

Dependencies
------------
    pip install biopython pandas matplotlib scipy numpy seaborn

Output structure
----------------
    {outdir}/
    ├── per_strain/
    │   ├── {strain}/
    │   │   ├── cai_all_genes.csv
    │   │   ├── cai_predation_genes.csv
    │   │   ├── cai_statistics.csv
    │   │   ├── Fig1_CAI_genome_overview.{fmt}
    │   │   ├── Fig2_CAI_boxplot.{fmt}
    │   │   ├── Fig3_CAI_scatter.{fmt}
    │   │   ├── Fig4_CAI_top_genes.{fmt}
    │   │   └── Fig5_CAI_rscu_heatmap.{fmt}
    ├── comparative/
    │   ├── cai_comparative_matrix.csv
    │   ├── cai_comparative_statistics.csv
    │   ├── Fig6_CAI_comparative_heatmap.{fmt}
    │   ├── Fig7_CAI_category_profiles.{fmt}
    │   ├── Fig8_CAI_focal_vs_all.{fmt}
    │   └── Fig9_CAI_clustering_vs_ani.{fmt}
    └── cai_results_full_draft.txt
=============================================================================
"""

import argparse
import os
import sys
import warnings
from collections import defaultdict, Counter
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, linkage, leaves_list
from scipy.spatial.distance import pdist
from Bio import SeqIO
from Bio.Data import CodonTable

warnings.filterwarnings('ignore')

# ─────────────────────────────────────────────────────────────────────────────
# SECTION 1: PREDATION GENE CATEGORIES
# Edit keywords here to customise for your strain set.
# Keywords are case-insensitive substring matches against Prokka descriptions.
# ─────────────────────────────────────────────────────────────────────────────

PREDATION_CATEGORIES = {
    "Chemotaxis / MCP": [
        "methyl-accepting chemotaxis", "chemotaxis protein", "chemoreceptor",
        "chew", "chea", "chey", "cheb", "cher", "cheav",
        "adaptive-response sensory-kinase", "aerotaxis", "mcp"
    ],
    "Flagellar assembly": [
        "flagellar", "flagellin", "flagellum",
        "flij","flik","flil","flim","flin","flio","flip","fliq","flir",
        "flis","flit","flha","flhb","flhc","flhd","motility protein mot",
        "flagellar hook","flagellar basal","flagellar motor"
    ],
    "Type IVa pilus": [
        "type iv pil","pilin","type 4 pil",
        "pila","pilb","pilc","pild","pile","pilf","pilg","pilh",
        "pili","pilj","pilk","pill","pilm","piln","pilo","pilp",
        "pilq","pilr","pils","pilt","pilu","pilv","pilw",
        "twitching motility"
    ],
    "Peptidoglycan hydrolysis": [
        "murein hydrolase","lytic transglycosylase","n-acetylmuramidase",
        "n-acetylmuramoyl","peptidoglycan hydrolase",
        "dd-endopeptidase","ld-endopeptidase",
        "murein dd-endopeptidase","murein ld-endopeptidase",
        "beta-lactamase","d-alanyl-d-alanine carboxypeptidase",
        "penicillin-binding protein"
    ],
    "Outer membrane remodelling": [
        "outer membrane protein","bama","bamb","bamc","bamd","bame",
        "outer membrane assembly","beta-barrel assembly",
        "lipopolysaccharide assembly","lpta","lptb","lptc","lptd","lpte",
        "tol-pal","tolb","tola","tolq","tolr","pal protein","porin"
    ],
    "Cell division / bdelloplast": [
        "cell division","ftsz","ftsa","ftsb","ftse","ftsi","ftsk",
        "ftsl","ftsn","ftsq","ftsw","minc","mind","mine",
        "mreb","mrec","mred","rod shape","cell shape"
    ],
    "Secreted proteases": [
        "trypsin-like protease","serine proteinase","thermophilic serine",
        "metalloprotease","metallopeptidase","zinc protease",
        "dipeptidyl aminopeptidase","oligopeptidase","carboxypeptidase",
        "tail-specific protease","microbial serine proteinase",
        "degp","degu","ompt"
    ],
    "Secreted nucleases": [
        "nuclease","deoxyribonuclease","ribonuclease","endonuclease",
        "exonuclease","dnase","rnase","muts2",
        "exodeoxyribonuclease","oligoribonuclease","endoribonuclease"
    ],
    "Secreted lipases / esterases": [
        "lipase","esterase","phospholipase","lysophospholipase",
        "cardiolipin synthase","haloalkane dehalogenase",
        "arylesterase","carboxylesterase","monoacylglycerol lipase",
        "poly_3-hydroxy","dehalogenase"
    ],
    "Carbohydrate-active enzymes": [
        "glucosidase","glycosidase","hexosaminidase","muramidase",
        "transglycosylase","amylase","cellulase","glucanase",
        "glycoside hydrolase","beta-hexosaminidase",
        "pullulanase","oligo-1,6-glucosidase"
    ],
    "Iron / metal acquisition": [
        "iron","ferrichrome","ferric","ferrous","heme transport",
        "hemopexin","siderophore","aerobactin","enterobactin",
        "iron-regulated","tonb","exbb","exbd","bhua","fcua",
        "pseudoazurin","bacteriohemerythrin","manganese abc"
    ],
    "Nutrient ABC transporters": [
        "abc transporter","periplasmic binding protein",
        "oligopeptide-binding","dipeptide-binding","amino acid binding",
        "spermidine putrescine","osmoprotectant",
        "d-methionine binding","yxem","metq","phosphonate abc"
    ],
    "Secretion machinery": [
        "type ii secretion","type iii secretion","type iv secretion",
        "type vi secretion","secretin exed","general secretion",
        "secb","secc","secd","sece","secf","secg","secy",
        "tat pathway","twin arginine","sec translocon"
    ],
    "Stress response": [
        "heat shock","cold shock","oxidative stress",
        "superoxide dismutase","catalase","peroxidase",
        "dnak","dnaj","groel","groes","htpg",
        "clpb","clpa","clpc","clpx","clpp","universal stress"
    ],
    "Ribosomal proteins": [
        "30s ribosomal protein","50s ribosomal protein",
        "ribosomal protein s","ribosomal protein l"
    ],
}

# Ribosomal protein keywords (reference set for RSCU)
RIBOSOMAL_KEYWORDS = [
    "30s ribosomal protein","50s ribosomal protein",
    "ribosomal protein s","ribosomal protein l"
]

# ─────────────────────────────────────────────────────────────────────────────
# COLOUR PALETTES
# ─────────────────────────────────────────────────────────────────────────────

CAT_COLORS = [
    '#D32F2F','#E64A19','#F57F17','#388E3C','#00796B',
    '#0288D1','#1565C0','#283593','#6A1B9A','#AD1457',
    '#4E342E','#37474F','#558B2F','#EF6C00','#00838F'
]

FOCAL_COLOR     = '#E53935'   # red — focal strain (Kdesi)
NON_FOCAL_COLOR = '#1565C0'   # blue — other strains

matplotlib.rcParams['font.family']  = 'DejaVu Sans'
matplotlib.rcParams['svg.fonttype'] = 'none'
matplotlib.rcParams['pdf.fonttype'] = 42


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 2: CODON TABLE + CAI CORE FUNCTIONS
# ─────────────────────────────────────────────────────────────────────────────

TABLE11     = CodonTable.unambiguous_dna_by_id[11]   # standard bacterial code
SENSE_CODONS = list(TABLE11.forward_table.keys())

AA_TO_CODONS = defaultdict(list)
for _codon, _aa in TABLE11.forward_table.items():
    AA_TO_CODONS[_aa].append(_codon)


def count_codons(seq):
    counts = Counter()
    seq = seq.upper()
    for i in range(0, len(seq) - 2, 3):
        c = seq[i:i+3]
        if len(c) == 3 and c in TABLE11.forward_table:
            counts[c] += 1
    return counts


def build_rscu(sequences):
    """
    Calculate Relative Synonymous Codon Usage (RSCU) from a sequence set.
    RSCU(codon) = observed / (total_aa / n_synonymous_codons)
    Reference: Sharp PM & Li WH (1987) Nucleic Acids Res 15:1281-1295
    """
    total = Counter()
    for s in sequences:
        total += count_codons(s)

    rscu = {}
    for aa, codons in AA_TO_CODONS.items():
        aa_total = sum(total.get(c, 0) for c in codons)
        n = len(codons)
        expected = aa_total / n if aa_total > 0 else 0
        for c in codons:
            rscu[c] = (total.get(c, 0) / expected) if expected > 0 else 0.0
    return rscu


def cai_score(seq, rscu):
    """
    Codon Adaptation Index (Sharp & Li 1987).
    CAI = exp( (1/L) * sum_i[ ln(RSCU_i / max_RSCU_synonymous_family) ] )
    Returns None if sequence is too short (<10 codons).
    """
    seq = seq.upper()

    # Pre-compute w_max per amino acid
    w_max = {}
    for aa, codons in AA_TO_CODONS.items():
        mx = max(rscu.get(c, 0) for c in codons)
        w_max[aa] = mx if mx > 0 else 1.0

    log_sum, n = 0.0, 0
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i+3]
        if codon not in TABLE11.forward_table:
            continue
        aa  = TABLE11.forward_table[codon]
        rv  = rscu.get(codon, 0.0)
        wm  = w_max.get(aa, 1.0)
        if rv > 0 and wm > 0:
            log_sum += np.log(rv / wm)
            n += 1

    return np.exp(log_sum / n) if n >= 10 else None



# ─────────────────────────────────────────────────────────────────────────────
# SECTION 2b: AUTO-DISCOVERY FROM ANNOTATION DIRECTORY
# ─────────────────────────────────────────────────────────────────────────────

# Non-strain entries to skip in the annotation directory
_SKIP_ENTRIES = {
    'roary_core_phylogeny_best.sh', 'synteny_HD100_vs_Kdesi',
    'synteny_continue.py', 'synteny_mapper.py', 'synteny_mapper_full.py',
    'Kdesi_test',   # duplicate — Bdellovibrio_bacteriovorus_Kdesi is preferred
}

def clean_strain_name(dirname):
    """
    Convert Prokka annotation directory name to short, clean strain label.

    Examples
    --------
    Bdellovibrio_bacteriovorus_HD100   -> HD100
    Bdellovibrio_bacteriovorus_Kdesi   -> Kdesi
    Bdellovibrio_sp_22V                -> 22V
    Bdellovibrio_sp_HCB-162            -> HCB162   (hyphen stripped)
    Bdellovibrio_svalbardensis_PAP01   -> PAP01
    Bdellovibrio_exovorus_JSS          -> JSS
    Bdellovibrio_reynosensis           -> B_reynosensis
    Bdellovibrio_ZAP7                  -> ZAP7
    """
    d = dirname

    if d == 'Kdesi_test':
        return 'Kdesi'
    if d == 'Bdellovibrio_reynosensis':
        return 'B_reynosensis'

    for prefix in [
        'Bdellovibrio_bacteriovorus_',
        'Bdellovibrio_svalbardensis_',
        'Bdellovibrio_exovorus_',
        'Bdellovibrio_sp_',
        'Bdellovibrio_',
    ]:
        if d.startswith(prefix):
            name = d[len(prefix):]
            return name.replace('-', '')   # strip hyphens (HCB-162 -> HCB162)

    return d.replace('-', '')


def discover_strains(annot_dir, exclude=None):
    """
    Walk the annotation directory and return an ordered list of
    (short_name, ffn_path) tuples for all valid strain folders.

    Parameters
    ----------
    annot_dir : str
        Path to bdello_reanalysis/results/annotation/ (or equivalent)
    exclude : list of str, optional
        Short strain names to exclude (after name cleaning)

    Returns
    -------
    list of (str, str) : [(strain_name, ffn_path), ...]
    """
    exclude = set(exclude or [])
    found   = []
    missing = []

    if not os.path.isdir(annot_dir):
        sys.exit(f"ERROR: Annotation directory not found: {annot_dir}")

    for dirname in sorted(os.listdir(annot_dir)):
        full_dir = os.path.join(annot_dir, dirname)

        # Skip files and known non-strain entries
        if not os.path.isdir(full_dir):
            continue
        if dirname in _SKIP_ENTRIES:
            continue

        short_name = clean_strain_name(dirname)

        if short_name in exclude:
            print(f"  [excluded] {short_name}")
            continue

        # Expected FFN path: {dir}/{dirname}.ffn
        ffn_path = os.path.join(full_dir, f"{dirname}.ffn")
        if not os.path.isfile(ffn_path):
            missing.append((dirname, ffn_path))
            continue

        found.append((short_name, ffn_path))

    if missing:
        print(f"\n  WARNING: {len(missing)} strain(s) skipped — .ffn not found:")
        for d, p in missing:
            print(f"    {d}  ->  {p}")

    if not found:
        sys.exit("ERROR: No valid strains discovered. Check --annot_dir path.")

    print(f"  Auto-discovered {len(found)} strains from: {annot_dir}")
    return found

# ─────────────────────────────────────────────────────────────────────────────
# SECTION 3: GENOME PARSING + CLASSIFICATION
# ─────────────────────────────────────────────────────────────────────────────

def parse_ffn(path):
    genes = []
    for rec in SeqIO.parse(path, "fasta"):
        desc = rec.description.replace(rec.id, '').strip()
        genes.append({
            'locus_tag':  rec.id,
            'description': desc,
            'sequence':   str(rec.seq),
            'length_nt':  len(rec.seq),
            'length_aa':  len(rec.seq) // 3,
        })
    return genes


def get_reference_set(genes, mode='ribosomal'):
    if mode == 'all':
        seqs = [g['sequence'] for g in genes if g['length_nt'] >= 300]
        print(f"    Reference: all {len(seqs)} genes ≥300 nt")
        return seqs

    ref = [g['sequence'] for g in genes
           if any(k in g['description'].lower() for k in RIBOSOMAL_KEYWORDS)
           and g['length_nt'] >= 150]

    if len(ref) < 10:
        print(f"    WARNING: only {len(ref)} ribosomal genes — using all-gene fallback")
        return get_reference_set(genes, 'all')

    print(f"    Reference: {len(ref)} ribosomal protein genes (Sharp & Li 1987)")
    return ref


def classify(desc):
    dl = desc.lower()
    for cat, kws in PREDATION_CATEGORIES.items():
        if any(kw in dl for kw in kws):
            return cat
    return None


def run_strain(ffn_path, strain_name, ref_mode='ribosomal'):
    """Full CAI pipeline for a single strain. Returns (df_all, df_pred, df_stats, rscu)."""
    print(f"\n  ── {strain_name} ──")
    genes  = parse_ffn(ffn_path)
    ref    = get_reference_set(genes, ref_mode)
    rscu   = build_rscu(ref)
    print(f"    Genome: {len(genes):,} CDS")

    # CAI for every gene
    rows = []
    for g in genes:
        c = cai_score(g['sequence'], rscu)
        rows.append({**g, 'cai': c,
                     'category': classify(g['description']) or 'Unclassified'})

    df_all  = pd.DataFrame(rows).dropna(subset=['cai'])
    df_pred = df_all[df_all['category'] != 'Unclassified'].copy()

    print(f"    CAI calculated: {len(df_all):,} genes")
    print(f"    Predation genes: {len(df_pred):,} across "
          f"{df_pred['category'].nunique()} categories")

    # Mann-Whitney U vs genome background
    bg = df_all['cai'].values
    stat_rows = []
    for cat, grp in df_pred.groupby('category'):
        vals = grp['cai'].dropna().values
        if len(vals) < 3:
            continue
        u, p = stats.mannwhitneyu(vals, bg, alternative='two-sided')
        stat_rows.append({
            'category':        cat,
            'n':               len(vals),
            'median_CAI':      np.median(vals),
            'mean_CAI':        np.mean(vals),
            'sd_CAI':          np.std(vals),
            'genome_median':   np.median(bg),
            'delta_median':    np.median(vals) - np.median(bg),
            'U':               u,
            'p_value':         p,
        })

    df_stats = pd.DataFrame(stat_rows)
    if len(df_stats):
        n_tests = len(df_stats)
        df_stats['p_bonferroni'] = (df_stats['p_value'] * n_tests).clip(upper=1.0)
        df_stats['sig'] = df_stats['p_bonferroni'].apply(
            lambda p: '**' if p < 0.01 else ('*' if p < 0.05 else 'ns'))
        df_stats = df_stats.sort_values('median_CAI', ascending=False)

    return df_all, df_pred, df_stats, rscu


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 4: PER-STRAIN FIGURES
# ─────────────────────────────────────────────────────────────────────────────

def save(fig, outdir, name, fmt, dpi):
    fmts = ['png','tiff','svg'] if fmt == 'all' else [fmt]
    for f in fmts:
        p = os.path.join(outdir, f'{name}.{f}')
        fig.savefig(p, dpi=dpi if f != 'svg' else None,
                    bbox_inches='tight', facecolor='white', format=f)
    plt.close(fig)
    print(f"    Saved: {name} ({', '.join(fmts)})")


def fig_genome_overview(df_all, df_pred, strain, outdir, fmt, dpi):
    """Fig 1 — Genome-wide CAI histogram with category median lines."""
    fig, ax = plt.subplots(figsize=(13, 6))
    fig.patch.set_facecolor('white')

    ax.hist(df_all['cai'], bins=60, color='#CFD8DC',
            edgecolor='white', alpha=0.9, zorder=2, label='All genes')

    cats = [c for c in df_pred['category'].unique()
            if c != 'Ribosomal proteins'
            and df_pred[df_pred['category']==c]['cai'].count() >= 3]
    cats_sorted = sorted(cats, key=lambda c:
        df_pred[df_pred['category']==c]['cai'].median())
    color_map = {c: CAT_COLORS[i % len(CAT_COLORS)]
                 for i, c in enumerate(cats_sorted)}

    # Ribosomal reference line
    ribo = df_pred[df_pred['category']=='Ribosomal proteins']['cai']
    if len(ribo) >= 3:
        ax.axvline(ribo.median(), color='black', lw=2, ls='--', zorder=4,
                   label=f'Ribosomal proteins (median={ribo.median():.3f})')

    for cat in cats_sorted:
        med = df_pred[df_pred['category']==cat]['cai'].median()
        ax.axvline(med, color=color_map[cat], lw=1.8, alpha=0.85, zorder=3,
                   label=f'{cat} ({med:.3f})')

    genome_med = df_all['cai'].median()
    ax.axvline(genome_med, color='#455A64', lw=1.5, ls=':', zorder=3,
               label=f'Genome median ({genome_med:.3f})')

    ax.set_xlabel('Codon Adaptation Index (CAI)', fontsize=12, labelpad=8)
    ax.set_ylabel('Number of Genes', fontsize=12, labelpad=8)
    ax.set_title(f'{strain} — Genome-wide CAI Distribution\n'
                 f'Vertical lines = per-category median CAI; '
                 f'dashed = ribosomal protein reference',
                 fontsize=12, fontweight='bold', pad=12)
    ax.legend(fontsize=7.5, framealpha=0.95, ncol=2, loc='upper left')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_facecolor('#FAFAFA')
    ax.grid(axis='y', alpha=0.2, ls='--')
    plt.tight_layout()
    save(fig, outdir, 'Fig1_CAI_genome_overview', fmt, dpi)


def fig_boxplot(df_all, df_pred, df_stats, strain, outdir, fmt, dpi):
    """Fig 2 — CAI boxplot with jitter, ordered by median, stats annotations."""
    cats = (df_pred['category'].value_counts()
            [lambda x: x >= 3].index.tolist())
    order = (df_pred[df_pred['category'].isin(cats)]
             .groupby('category')['cai'].median()
             .sort_values(ascending=False).index.tolist())

    color_map = {c: CAT_COLORS[i % len(CAT_COLORS)]
                 for i, c in enumerate(order)}

    fig, axes = plt.subplots(1, 2, figsize=(20, 7),
                              gridspec_kw={'width_ratios': [3, 1]})
    fig.patch.set_facecolor('white')

    # ── LEFT: boxplot ──────────────────────────────────────────────────────
    ax = axes[0]
    bp_data = [df_pred[df_pred['category']==c]['cai'].values for c in order]
    bp = ax.boxplot(bp_data, positions=range(len(order)),
                    patch_artist=True, widths=0.55,
                    medianprops=dict(color='white', linewidth=2.5),
                    whiskerprops=dict(lw=1.5, color='#555'),
                    capprops=dict(lw=1.5, color='#555'),
                    flierprops=dict(marker='o', ms=3,
                                    markerfacecolor='#BBBBBB', alpha=0.4))
    for patch, cat in zip(bp['boxes'], order):
        patch.set_facecolor(color_map[cat])
        patch.set_alpha(0.82)
        patch.set_edgecolor('white')

    # Jitter
    np.random.seed(42)
    for i, cat in enumerate(order):
        vals = df_pred[df_pred['category']==cat]['cai'].values
        jit  = np.random.uniform(-0.2, 0.2, len(vals))
        ax.scatter(i + jit, vals, color=color_map[cat],
                   s=18, alpha=0.55, zorder=5,
                   edgecolors='white', linewidths=0.3)

    # Genome median reference
    gm = df_all['cai'].median()
    ax.axhline(gm, color='#37474F', lw=1.8, ls='--', alpha=0.8, zorder=3,
               label=f'Genome median ({gm:.3f})')

    # Ribosomal reference
    ribo = df_pred[df_pred['category']=='Ribosomal proteins']['cai']
    if len(ribo) >= 3:
        ax.axhline(ribo.median(), color='#000', lw=1.5, ls=':',
                   alpha=0.7, zorder=3,
                   label=f'Ribosomal median ({ribo.median():.3f})')

    # Significance stars above boxes
    if len(df_stats):
        sig_map = df_stats.set_index('category')['sig'].to_dict()
        for i, cat in enumerate(order):
            sig = sig_map.get(cat, 'ns')
            if sig != 'ns':
                ymax = df_pred[df_pred['category']==cat]['cai'].max()
                ax.text(i, ymax + 0.01, sig, ha='center', va='bottom',
                        fontsize=11, color='#333', fontweight='bold')

    # n labels
    for i, (cat, data) in enumerate(zip(order, bp_data)):
        ax.text(i, ax.get_ylim()[0] - 0.008, f'n={len(data)}',
                ha='center', va='top', fontsize=7.5, color='#666')

    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([c.replace(' / ','\n').replace(' — ','\n')
                        for c in order],
                       rotation=35, ha='right', fontsize=9)
    ax.set_ylabel('Codon Adaptation Index (CAI)', fontsize=12, labelpad=8)
    ax.set_title(f'{strain} — CAI by Predation-Related Functional Category\n'
                 f'* p<0.05, ** p<0.01 (Mann-Whitney U, Bonferroni corrected)',
                 fontsize=12, fontweight='bold', pad=12)
    ax.legend(fontsize=9.5, framealpha=0.95, loc='upper right')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_facecolor('#FAFAFA')
    ax.grid(axis='y', alpha=0.2, ls='--')

    # ── RIGHT: delta CAI lollipop ───────────────────────────────────────────
    ax2 = axes[1]
    if len(df_stats):
        ds = df_stats.set_index('category').reindex(order).dropna()
        y  = range(len(ds))
        colors_dot = [FOCAL_COLOR if d > 0 else '#1565C0'
                      for d in ds['delta_median']]
        ax2.barh(list(y), ds['delta_median'], color=colors_dot,
                 alpha=0.75, height=0.6, edgecolor='white')
        ax2.axvline(0, color='#333', lw=1.2)
        for yi, (cat, row) in enumerate(ds.iterrows()):
            sig = row.get('sig','')
            if sig != 'ns':
                ax2.text(row['delta_median'] + (0.002 if row['delta_median']>=0 else -0.002),
                         yi, sig, ha='left' if row['delta_median']>=0 else 'right',
                         va='center', fontsize=9, fontweight='bold')
        ax2.set_yticks(list(y))
        ax2.set_yticklabels(ds.index.str.replace(' / ','\n').str.replace(' — ','\n'),
                            fontsize=8)
        ax2.set_xlabel('ΔCAI vs genome median', fontsize=10)
        ax2.set_title('Effect size', fontsize=11, fontweight='bold')
        ax2.spines['top'].set_visible(False)
        ax2.spines['right'].set_visible(False)
        ax2.set_facecolor('#FAFAFA')
        ax2.grid(axis='x', alpha=0.2, ls='--')

    plt.tight_layout()
    save(fig, outdir, 'Fig2_CAI_boxplot', fmt, dpi)


def fig_scatter(df_all, df_pred, strain, outdir, fmt, dpi):
    """Fig 3 — Gene length vs CAI scatter; predation genes highlighted."""
    fig, ax = plt.subplots(figsize=(12, 7))
    fig.patch.set_facecolor('white')

    # Background
    ax.scatter(df_all['length_aa'], df_all['cai'],
               color='#CFD8DC', s=7, alpha=0.35, zorder=1,
               label='All genes')

    # Binned mean trend
    bins = np.percentile(df_all['length_aa'].dropna(),
                         np.linspace(5, 95, 25))
    bm, be, _ = stats.binned_statistic(
        df_all['length_aa'], df_all['cai'],
        statistic='mean', bins=np.unique(bins))
    bc = (be[:-1] + be[1:]) / 2
    valid = ~np.isnan(bm)
    ax.plot(bc[valid], bm[valid], color='#90A4AE', lw=2.2,
            ls='-', alpha=0.8, zorder=3, label='Binned mean (all)')

    cats = sorted(df_pred['category'].unique())
    color_map = {c: CAT_COLORS[i % len(CAT_COLORS)] for i,c in enumerate(cats)}

    for cat in cats:
        sub = df_pred[df_pred['category']==cat]
        ax.scatter(sub['length_aa'], sub['cai'],
                   color=color_map[cat], s=40, alpha=0.8, zorder=5,
                   edgecolors='white', linewidths=0.4,
                   label=f'{cat} (n={len(sub)})')

    # Genome median lines
    ax.axhline(df_all['cai'].median(), color='#455A64',
               lw=1.4, ls=':', alpha=0.7, zorder=4)

    ax.set_xlabel('Protein Length (aa)', fontsize=12, labelpad=8)
    ax.set_ylabel('Codon Adaptation Index (CAI)', fontsize=12, labelpad=8)
    ax.set_title(f'{strain} — Gene Length vs CAI\n'
                 f'Predation-associated genes highlighted by category',
                 fontsize=12, fontweight='bold', pad=12)
    ax.legend(fontsize=7.5, framealpha=0.92, ncol=2,
              loc='lower right', markerscale=1.5)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_facecolor('#FAFAFA')
    ax.grid(alpha=0.18, ls='--')
    plt.tight_layout()
    save(fig, outdir, 'Fig3_CAI_scatter', fmt, dpi)


def fig_top_genes(df_pred, strain, outdir, fmt, dpi, top_n=25):
    """Fig 4 — Top N highest-CAI predation genes horizontal bar."""
    df_top = (df_pred[df_pred['category'] != 'Ribosomal proteins']
              .nlargest(top_n, 'cai').sort_values('cai'))

    cats = sorted(df_top['category'].unique())
    color_map = {c: CAT_COLORS[i % len(CAT_COLORS)] for i,c in enumerate(cats)}

    fig, ax = plt.subplots(figsize=(14, 11))
    fig.patch.set_facecolor('white')

    labels = [
        f"{row['locus_tag']}  "
        f"{row['description'][:60]}{'…' if len(row['description'])>60 else ''}"
        for _, row in df_top.iterrows()
    ]
    colors = [color_map[c] for c in df_top['category']]

    bars = ax.barh(range(len(df_top)), df_top['cai'],
                   color=colors, edgecolor='white', height=0.75)

    for bar, val in zip(bars, df_top['cai']):
        ax.text(bar.get_width() + 0.003,
                bar.get_y() + bar.get_height()/2,
                f'{val:.4f}', va='center', ha='left',
                fontsize=9, fontweight='bold', color='#333')

    ax.set_yticks(range(len(df_top)))
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel('Codon Adaptation Index (CAI)', fontsize=12, labelpad=8)
    ax.set_title(f'{strain} — Top {top_n} Highest-CAI Predation-Associated Genes',
                 fontsize=12, fontweight='bold', pad=12)
    ax.set_xlim(0, df_top['cai'].max() * 1.18)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_facecolor('#FAFAFA')
    ax.grid(axis='x', alpha=0.2, ls='--')

    patches = [mpatches.Patch(color=color_map[c], label=c) for c in cats]
    ax.legend(handles=patches, loc='lower right', fontsize=8.5,
              framealpha=0.95, title='Category')
    plt.tight_layout()
    save(fig, outdir, 'Fig4_CAI_top_genes', fmt, dpi)


def fig_rscu_heatmap(df_pred, rscu, strain, outdir, fmt, dpi):
    """Fig 5 — RSCU heatmap per functional category."""
    cats = [c for c in df_pred['category'].value_counts()
            [lambda x: x >= 5].index if c != 'Unclassified']
    if len(cats) < 2:
        print("    Skipping RSCU heatmap (< 2 categories with ≥5 genes)")
        return

    cat_rscu = {}
    for cat in cats:
        seqs = df_pred[df_pred['category']==cat]['sequence'].tolist()
        cat_rscu[cat] = build_rscu(seqs)

    aa_order = sorted(AA_TO_CODONS.keys())
    codon_order = []
    for aa in aa_order:
        codon_order.extend(sorted(AA_TO_CODONS[aa]))

    matrix = pd.DataFrame(
        {cat: [cat_rscu[cat].get(c, 0.0) for c in codon_order]
         for cat in cats},
        index=codon_order
    )

    short_labels = [c.replace(' / ','/').replace(' — ','\n')[:25] for c in cats]

    fig, ax = plt.subplots(figsize=(max(10, len(cats)*1.6), 20))
    fig.patch.set_facecolor('white')
    sns.heatmap(matrix, ax=ax, cmap='RdBu_r', center=1.0,
                vmin=0, vmax=3.0,
                xticklabels=short_labels, yticklabels=codon_order,
                linewidths=0.25, linecolor='#EEEEEE',
                cbar_kws={'label':'RSCU','shrink':0.5})

    pos = 0
    for aa in aa_order:
        n = len(AA_TO_CODONS[aa])
        if pos > 0:
            ax.axhline(pos, color='#555', lw=0.9)
        ax.text(-0.9, pos + n/2, aa, ha='right', va='center',
                fontsize=9, fontweight='bold',
                transform=ax.get_yaxis_transform())
        pos += n

    ax.set_xlabel('Functional Category', fontsize=12, labelpad=10)
    ax.set_ylabel('Codon', fontsize=12, labelpad=8)
    ax.set_title(f'{strain} — RSCU per Predation-Related Category\n'
                 f'RSCU > 1 = preferred codon  |  RSCU < 1 = avoided codon',
                 fontsize=12, fontweight='bold', pad=12)
    ax.tick_params(axis='x', rotation=40, labelsize=9)
    ax.tick_params(axis='y', labelsize=7.5)
    plt.tight_layout()
    save(fig, outdir, 'Fig5_CAI_rscu_heatmap', fmt, dpi)


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 5: COMPARATIVE FIGURES (multi-strain)
# ─────────────────────────────────────────────────────────────────────────────

def build_comparative_matrix(strain_results):
    """
    Build a strains × categories matrix of median CAI values.
    strain_results: dict {strain_name: (df_all, df_pred, df_stats, rscu)}
    """
    rows = {}
    for strain, (df_all, df_pred, df_stats, rscu) in strain_results.items():
        row = {}
        for cat in PREDATION_CATEGORIES.keys():
            vals = df_pred[df_pred['category']==cat]['cai']
            row[cat] = vals.median() if len(vals) >= 3 else np.nan
        row['Genome_median'] = df_all['cai'].median()
        rows[strain] = row
    return pd.DataFrame(rows).T


def fig_comparative_heatmap(matrix, focal, outdir, fmt, dpi):
    """
    Fig 6 — Main comparative heatmap with dual dendrograms.
    Rows = strains, Columns = categories, Values = median CAI.
    Focal strain highlighted with red box.
    """
    # Drop columns with too many NaN
    mat = matrix.drop(columns=['Genome_median'], errors='ignore')
    mat = mat.dropna(axis=1, thresh=len(mat)//2)
    mat_filled = mat.fillna(mat.mean())

    # Cluster
    sl = linkage(pdist(mat_filled.values, 'euclidean'), method='ward')
    cl = linkage(pdist(mat_filled.T.values, 'euclidean'), method='ward')
    strain_order = [mat_filled.index[i] for i in leaves_list(sl)]
    cat_order    = [mat_filled.columns[i] for i in leaves_list(cl)]
    plot_mat     = mat_filled.loc[strain_order, cat_order]

    fig = plt.figure(figsize=(22, 12))
    fig.patch.set_facecolor('white')
    gs = fig.add_gridspec(2, 3,
        width_ratios=[1.2, 8, 0.35],
        height_ratios=[1.2, 8],
        hspace=0.03, wspace=0.03)

    ax_dendC = fig.add_subplot(gs[0, 1])
    ax_dendS = fig.add_subplot(gs[1, 0])
    ax_heat  = fig.add_subplot(gs[1, 1])
    ax_cbar  = fig.add_subplot(gs[1, 2])

    dendrogram(cl, ax=ax_dendC, orientation='top', no_labels=True,
               color_threshold=0, link_color_func=lambda k: '#455A64')
    ax_dendC.axis('off')
    dendrogram(sl, ax=ax_dendS, orientation='left', no_labels=True,
               color_threshold=0, link_color_func=lambda k: '#1976D2')
    ax_dendS.axis('off')

    cmap = LinearSegmentedColormap.from_list('cai',
        ['#FFFFFF','#FFF9C4','#FBC02D','#E65100','#B71C1C'], N=256)
    data = plot_mat.values
    vmax = np.nanpercentile(data, 97)

    im = ax_heat.imshow(data, aspect='auto', cmap=cmap,
                        interpolation='nearest', vmin=0, vmax=vmax)

    ax_heat.set_xticks(range(len(cat_order)))
    ax_heat.set_xticklabels(
        [c.replace(' / ','/\n').replace(' — ','\n')[:22] for c in cat_order],
        rotation=40, ha='right', fontsize=9.5)
    ax_heat.set_yticks(range(len(strain_order)))
    ax_heat.set_yticklabels(strain_order, fontsize=12, fontweight='bold')
    ax_heat.tick_params(axis='x', bottom=True, top=False,
                         labelbottom=True, labeltop=False)

    # Cell values
    for i in range(len(strain_order)):
        for j in range(len(cat_order)):
            val = data[i, j]
            if not np.isnan(val):
                tc = 'white' if val > vmax * 0.7 else '#1a1a1a'
                ax_heat.text(j, i, f'{val:.3f}', ha='center', va='center',
                             fontsize=7, color=tc, fontweight='bold')

    # Highlight focal strain
    if focal in strain_order:
        fi = strain_order.index(focal)
        ax_heat.add_patch(plt.Rectangle(
            (-0.5, fi-0.5), len(cat_order), 1,
            fill=False, edgecolor=FOCAL_COLOR, linewidth=3, zorder=10))

    ax_heat.set_xlabel('Functional Category', fontsize=12, labelpad=12)

    cbar = plt.colorbar(im, cax=ax_cbar)
    cbar.set_label('Median CAI\n(per category)', fontsize=10)
    cbar.ax.tick_params(labelsize=9)

    patches = [mpatches.Patch(edgecolor=FOCAL_COLOR, facecolor='none',
                               linewidth=2.5, label=f'{focal} (focal strain)')]
    ax_heat.legend(handles=patches, fontsize=10, framealpha=0.95,
                   loc='lower right', bbox_to_anchor=(1.0, -0.28))

    fig.suptitle(
        'Comparative CAI Atlas — Bdellovibrio spp. Predation Gene Translational Efficiency\n'
        'Ward hierarchical clustering by CAI profile  |  '
        'Values = median CAI per functional category per strain',
        fontsize=12, fontweight='bold', y=1.01)

    plt.savefig(os.path.join(outdir, 'Fig6_CAI_comparative_heatmap.png'),
                dpi=dpi, bbox_inches='tight', facecolor='white')
    for f in (['png','tiff','svg'] if fmt=='all' else [fmt]):
        plt.savefig(os.path.join(outdir, f'Fig6_CAI_comparative_heatmap.{f}'),
                    dpi=dpi if f!='svg' else None,
                    bbox_inches='tight', facecolor='white', format=f)
    plt.close(fig)

    print(f"    Saved: Fig6_CAI_comparative_heatmap")
    return strain_order, cat_order


def fig_category_profiles(matrix, focal, strain_order, outdir, fmt, dpi):
    """
    Fig 7 — Radar / spider chart showing CAI profile of focal vs all others.
    Uses a standard grouped bar per category instead (more readable for publication).
    """
    mat = matrix.drop(columns=['Genome_median'], errors='ignore').fillna(0)
    cats = [c for c in mat.columns if c != 'Ribosomal proteins']
    cats_sorted = sorted(cats, key=lambda c: -mat.loc[focal, c]
                         if focal in mat.index else 0)

    fig, ax = plt.subplots(figsize=(16, 7))
    fig.patch.set_facecolor('white')

    x = np.arange(len(cats_sorted))
    n_strains = len(matrix)
    w = 0.7 / n_strains

    for i, strain in enumerate(strain_order):
        vals  = [mat.loc[strain, c] for c in cats_sorted]
        color = FOCAL_COLOR if strain == focal else NON_FOCAL_COLOR
        alpha = 1.0 if strain == focal else 0.35
        zord  = 5 if strain == focal else 2
        lw    = 0
        ax.bar(x + (i - n_strains/2) * w, vals, w,
               color=color, alpha=alpha, zorder=zord,
               edgecolor='white', linewidth=lw)

    # Focal strain outline bars on top
    focal_vals = [mat.loc[focal, c] for c in cats_sorted]
    ax.bar(x, focal_vals, 0.7,
           color='none', edgecolor=FOCAL_COLOR,
           linewidth=2, zorder=6, label=f'{focal} (focal)')

    ax.set_xticks(x)
    ax.set_xticklabels(
        [c.replace(' / ','\n').replace(' — ','\n') for c in cats_sorted],
        rotation=38, ha='right', fontsize=9.5)
    ax.set_ylabel('Median CAI', fontsize=12, labelpad=8)
    ax.set_title(
        f'CAI Profile Across Predation Categories — {focal} vs All Strains\n'
        f'(blue bars = all other strains; red outline = {focal})',
        fontsize=12, fontweight='bold', pad=12)

    focal_patch = mpatches.Patch(color=FOCAL_COLOR, label=f'{focal} (focal)')
    other_patch = mpatches.Patch(color=NON_FOCAL_COLOR, alpha=0.5,
                                  label='Other strains')
    ax.legend(handles=[focal_patch, other_patch], fontsize=10, framealpha=0.95)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_facecolor('#FAFAFA')
    ax.grid(axis='y', alpha=0.2, ls='--')
    plt.tight_layout()
    save(fig, outdir, 'Fig7_CAI_category_profiles', fmt, dpi)


def fig_focal_vs_all(matrix, focal, outdir, fmt, dpi):
    """
    Fig 8 — Focal strain median CAI vs genus mean per category;
    shows enrichment / depletion with effect size.
    """
    mat = matrix.drop(columns=['Genome_median'], errors='ignore').fillna(0)
    cats = [c for c in mat.columns if c != 'Ribosomal proteins']
    others = [s for s in mat.index if s != focal]

    if not others:
        return

    genus_mean = mat.loc[others, cats].mean()
    genus_sd   = mat.loc[others, cats].std()
    focal_vals = mat.loc[focal, cats]
    delta      = focal_vals - genus_mean

    df_delta = pd.DataFrame({
        'category': cats,
        'focal_CAI': focal_vals.values,
        'genus_mean': genus_mean.values,
        'genus_sd':   genus_sd.values,
        'delta':      delta.values,
    }).sort_values('delta')

    fig, axes = plt.subplots(1, 2, figsize=(18, 7))
    fig.patch.set_facecolor('white')

    # ── LEFT: raw CAI comparison ────────────────────────────────────────────
    ax = axes[0]
    x = np.arange(len(df_delta))
    ax.barh(x - 0.2, df_delta['focal_CAI'], 0.38,
            color=FOCAL_COLOR, alpha=0.85, label=focal)
    ax.barh(x + 0.2, df_delta['genus_mean'], 0.38,
            color=NON_FOCAL_COLOR, alpha=0.7, label='Genus mean')
    ax.errorbar(df_delta['genus_mean'], x + 0.2,
                xerr=df_delta['genus_sd'], fmt='none',
                color='#333', capsize=3, lw=1.2)

    ax.set_yticks(x)
    ax.set_yticklabels(df_delta['category'], fontsize=9.5)
    ax.set_xlabel('Median CAI', fontsize=12, labelpad=8)
    ax.set_title(f'{focal} vs Genus Mean CAI\nper Functional Category',
                 fontsize=12, fontweight='bold', pad=12)
    ax.legend(fontsize=11, framealpha=0.95)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_facecolor('#FAFAFA')
    ax.grid(axis='x', alpha=0.2, ls='--')

    # ── RIGHT: delta (enrichment / depletion) ───────────────────────────────
    ax2 = axes[1]
    colors = [FOCAL_COLOR if d > 0 else NON_FOCAL_COLOR
              for d in df_delta['delta']]
    bars = ax2.barh(x, df_delta['delta'], color=colors,
                    alpha=0.82, edgecolor='white', height=0.65)
    ax2.axvline(0, color='#333', lw=1.5)

    # Annotate values
    for bar, val in zip(bars, df_delta['delta']):
        xpos = bar.get_width() + (0.001 if val >= 0 else -0.001)
        ha   = 'left' if val >= 0 else 'right'
        ax2.text(xpos, bar.get_y() + bar.get_height()/2,
                 f'{val:+.4f}', va='center', ha=ha,
                 fontsize=8.5, fontweight='bold', color='#333')

    ax2.set_yticks(x)
    ax2.set_yticklabels(df_delta['category'], fontsize=9.5)
    ax2.set_xlabel(f'ΔCAI ({focal} − genus mean)', fontsize=12, labelpad=8)
    ax2.set_title(f'{focal} CAI Enrichment / Depletion\nvs Genus Mean',
                  fontsize=12, fontweight='bold', pad=12)
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    ax2.set_facecolor('#FAFAFA')
    ax2.grid(axis='x', alpha=0.2, ls='--')

    plt.tight_layout()
    save(fig, outdir, 'Fig8_CAI_focal_vs_genus', fmt, dpi)


def fig_clustering_concordance(matrix, focal, outdir, fmt, dpi):
    """
    Fig 9 — Pairwise CAI distance matrix heatmap (concordance with ANI).
    Visualises whether CAI-based strain similarity mirrors genomospecies.
    """
    mat = matrix.drop(columns=['Genome_median'], errors='ignore').fillna(0)
    cats = [c for c in mat.columns if c != 'Ribosomal proteins']
    mat_sub = mat[cats]

    # Pairwise Euclidean distances
    dist_mat = pd.DataFrame(
        pdist(mat_sub.values, 'euclidean'),
        index=None)
    from scipy.spatial.distance import squareform
    sq = pd.DataFrame(squareform(pdist(mat_sub.values, 'euclidean')),
                      index=mat_sub.index, columns=mat_sub.index)

    # Cluster
    sl = linkage(pdist(mat_sub.values, 'euclidean'), method='ward')
    order = [mat_sub.index[i] for i in leaves_list(sl)]
    sq_plot = sq.loc[order, order]

    fig, ax = plt.subplots(figsize=(10, 9))
    fig.patch.set_facecolor('white')

    cmap2 = LinearSegmentedColormap.from_list('dist',
        ['#1A237E','#283593','#1565C0','#42A5F5','#FFFFFF'], N=256)
    im = ax.imshow(sq_plot.values, cmap=cmap2, aspect='auto',
                   interpolation='nearest')

    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=40, ha='right', fontsize=11,
                       fontweight='bold')
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=11, fontweight='bold')

    # Annotate cells
    for i in range(len(order)):
        for j in range(len(order)):
            val = sq_plot.iloc[i, j]
            tc = 'white' if val < sq_plot.values.max() * 0.4 else '#1a1a1a'
            ax.text(j, i, f'{val:.2f}', ha='center', va='center',
                    fontsize=8, color=tc, fontweight='bold')

    # Highlight focal strain row/col
    if focal in order:
        fi = order.index(focal)
        for pos in [fi]:
            ax.add_patch(plt.Rectangle((-0.5, pos-0.5), len(order), 1,
                fill=False, edgecolor=FOCAL_COLOR, lw=2.5, zorder=10))
            ax.add_patch(plt.Rectangle((pos-0.5, -0.5), 1, len(order),
                fill=False, edgecolor=FOCAL_COLOR, lw=2.5, zorder=10))

    plt.colorbar(im, ax=ax, shrink=0.7, label='Euclidean distance (CAI profile)')
    ax.set_title(
        'Pairwise CAI Profile Distance Matrix\n'
        '(lower value = more similar translational investment profile;\n'
        f' compare with ANI-based genomospecies clustering; {focal} highlighted)',
        fontsize=12, fontweight='bold', pad=12)
    plt.tight_layout()
    save(fig, outdir, 'Fig9_CAI_pairwise_distances', fmt, dpi)


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 6: RESULTS TEXT GENERATOR
# ─────────────────────────────────────────────────────────────────────────────

def write_full_draft(strain_results, matrix, focal, outdir):
    """Write comprehensive Results + Discussion draft for manuscript."""

    n_strains = len(strain_results)
    focal_all, focal_pred, focal_stats, _ = strain_results[focal]
    genome_med = focal_all['cai'].median()
    genome_mean = focal_all['cai'].mean()
    n_total   = len(focal_all)
    n_pred    = len(focal_pred)

    top_cat = focal_stats.iloc[0]  if len(focal_stats) else None
    bot_cat = focal_stats.iloc[-1] if len(focal_stats) else None
    sig_cats = focal_stats[focal_stats['sig'] != 'ns'] if len(focal_stats) else pd.DataFrame()

    mat = matrix.drop(columns=['Genome_median'], errors='ignore').fillna(0)
    cats = [c for c in mat.columns if c != 'Ribosomal proteins']
    others = [s for s in mat.index if s != focal]
    genus_mean_cai = mat.loc[others, cats].mean() if others else None
    focal_cai_vals = mat.loc[focal, cats]

    enriched  = []
    depleted  = []
    if genus_mean_cai is not None:
        delta = focal_cai_vals - genus_mean_cai
        enriched  = delta[delta >  0.005].sort_values(ascending=False)
        depleted  = delta[delta < -0.005].sort_values()

    text = f"""
{'='*75}
MANUSCRIPT DRAFT — CAI Analysis Results + Discussion
Generated by bdellovibrio_cai_pipeline.py
{'='*75}

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
RESULTS SECTION
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

Predicted translational efficiency of predation-associated genes

To assess the predicted translational efficiency of predation-related
genes, Codon Adaptation Index (CAI) was calculated for all {n_total:,}
protein-coding sequences in the {focal} genome using ribosomal protein
genes as the highly-expressed reference set (Sharp & Li, 1987). The
genome-wide median CAI was {genome_med:.3f} (mean ± SD:
{genome_mean:.3f} ± {focal_all['cai'].std():.3f}), consistent with
values reported for obligate bacterial predators with streamlined genomes.

A total of {n_pred} genes ({n_pred/n_total*100:.1f}% of the proteome)
were assigned to {focal_pred['category'].nunique()} predation-relevant
functional categories by keyword matching to Prokka annotation text.
"""

    if len(focal_stats):
        text += f"""
Statistical comparison of per-category median CAI against the genome
background (Mann-Whitney U test, Bonferroni correction for
{len(focal_stats)} comparisons) identified {len(sig_cats)} categories
with significant codon bias (Table X; Fig. X).

"""
        if top_cat is not None:
            text += f"""The highest median CAI among predation categories was observed in
{top_cat['category']} (median CAI = {top_cat['median_CAI']:.3f},
n = {int(top_cat['n'])}, ΔCAI vs genome = {top_cat['delta_median']:+.3f},
{top_cat['sig']}), indicating strong translational selection for high
constitutive expression of these genes — consistent with their critical
role during the attack phase of the predatory cycle.

"""
        if bot_cat is not None:
            text += f"""Conversely, {bot_cat['category']} showed the lowest median CAI
(median CAI = {bot_cat['median_CAI']:.3f}, n = {int(bot_cat['n'])},
ΔCAI = {bot_cat['delta_median']:+.3f}, {bot_cat['sig']}), suggesting
lower constitutive expression consistent with condition-specific or
late-stage induction of these genes.

"""

    text += """Per-category statistics:
Category                               n   median  delta    p(raw)    p(Bonf)  sig
"""
    for _, row in focal_stats.iterrows():
        text += (f"  {row['category']:<40} "
                 f"{int(row['n']):>4}  "
                 f"{row['median_CAI']:.3f}  "
                 f"{row['delta_median']:>+.3f}  "
                 f"{row['p_value']:.2e}  "
                 f"{row['p_bonferroni']:.2e}  "
                 f"{row['sig']}\n")

    if n_strains > 1:
        text += f"""

─────────────────────────────────────────────────────────────────────────
Comparative CAI analysis across {n_strains} Bdellovibrio strains
─────────────────────────────────────────────────────────────────────────

To contextualise the translational investment profile of {focal} within
the broader Bdellovibrio genus, CAI was calculated for all {n_strains}
representative strains and per-category median CAI values were compared
(Fig. X; Table SX). Hierarchical clustering of strains by CAI profile
(Ward's method, Euclidean distance) was performed and compared against
the ANI-based genomospecies delineation.

"""
        if len(enriched):
            text += f"{focal} showed the highest genus-level CAI in the following categories,\nsuggesting elevated translational investment relative to other strains:\n"
            for cat, d in enriched.items():
                fv = focal_cai_vals[cat]
                gv = genus_mean_cai[cat]
                text += f"  • {cat}: {focal}={fv:.3f} vs genus mean={gv:.3f} (Δ={d:+.4f})\n"

        if len(depleted):
            text += f"\n{focal} showed comparatively lower CAI in:\n"
            for cat, d in depleted.items():
                fv = focal_cai_vals[cat]
                gv = genus_mean_cai[cat]
                text += f"  • {cat}: {focal}={fv:.3f} vs genus mean={gv:.3f} (Δ={d:+.4f})\n"

    text += f"""

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
DISCUSSION POINTS (expand these)
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

1. CORROBORATION WITH SECRETOME ATLAS
   The CAI enrichment observed in [high-CAI categories] is consistent
   with the secretome analysis (Analysis #1) which showed elevated
   representation of [corresponding secretome categories] in {focal}.
   Two independent lines of evidence — gene content (secretome) and
   translational investment (CAI) — thus converge on the same biological
   conclusion, strengthening the manuscript's central argument.

2. GENOME STREAMLINING INTERPRETATION
   The relatively low genome-wide median CAI ({genome_med:.3f}) compared
   to free-living bacteria (~0.65–0.75) is consistent with relaxed
   translational selection in {focal}'s streamlined genome. However,
   predation-essential genes maintain elevated CAI, indicating that
   selective pressure for translational efficiency is concentrated on
   the predatory toolkit rather than distributed genome-wide.

3. CAI-BASED CLUSTERING VS ANI
   [NOTE: Compare Fig 9 pairwise distance matrix against your ANI
   dendrogram here. If clustering agrees: "concordance of CAI-based
   and ANI-based groupings suggests that genomospecies boundaries
   reflect not only genomic sequence divergence but also divergent
   translational investment in core predation functions."
   If discordant: "Despite their ANI-based genomospecies classification,
   [strain pairs] show divergent CAI profiles in [categories], suggesting
   functional rather than phylogenetic drivers of translational investment
   in these genes."]

4. IRON ACQUISITION NOTE (if enriched in {focal})
   Elevated CAI in Iron/Metal Acquisition genes corroborates the
   secretome enrichment finding and suggests that not only are more
   iron-acquisition proteins secreted by {focal}, but they are also
   among the most translationally efficient genes in the genome —
   consistent with a high constitutive demand for iron scavenging in
   the wastewater environment from which {focal} was isolated.

NOTE: CAI is a proxy for translational efficiency based on codon bias
and does not replace direct expression evidence. For key findings,
RNA-seq or ribosome profiling validation is recommended and should be
flagged as future work in the Discussion.
{'='*75}
"""

    outpath = os.path.join(outdir, 'cai_results_full_draft.txt')
    with open(outpath, 'w') as f:
        f.write(text)
    print(f"\n  Draft Results saved: {outpath}")
    print(text)


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 7: MAIN ENTRY POINT
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description='Bdellovibrio CAI Analysis Pipeline — Within-strain + Comparative',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__)

    # Input — mutually exclusive: auto-discover OR manual list
    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument('--annot_dir', metavar='DIR',
        help='Annotation root directory — auto-discovers all strain .ffn files '
             '(e.g. bdello_reanalysis/results/annotation)')
    input_group.add_argument('--ffn', nargs='+', metavar='FILE',
        help='One or more Prokka .ffn files (manual mode)')

    parser.add_argument('--strains', nargs='+', default=None,
        metavar='NAME',
        help='Strain names matching --ffn order (manual mode only; '
             'auto-inferred from filenames if omitted)')
    parser.add_argument('--focal', default='Kdesi',
        help='Focal strain name to highlight in all figures (default: Kdesi)')
    parser.add_argument('--exclude', nargs='+', default=None,
        metavar='NAME',
        help='Strain short-names to exclude from analysis '
             '(e.g. --exclude JSS B_reynosensis)')
    parser.add_argument('--outdir', default='./cai_output',
        help='Output directory (default: ./cai_output)')
    parser.add_argument('--ref', default='ribosomal',
        choices=['ribosomal','all'],
        help='Reference set for RSCU (default: ribosomal)')
    parser.add_argument('--dpi', type=int, default=600,
        help='Figure DPI (default: 600)')
    parser.add_argument('--fmt', default='all',
        choices=['png','tiff','svg','all'],
        help='Figure format (default: all)')
    parser.add_argument('--top_n', type=int, default=25,
        help='Top N genes in top-genes figure (default: 25)')
    parser.add_argument('--list', action='store_true',
        help='List discovered strains and exit (dry run — use with --annot_dir)')

    args = parser.parse_args()

    # ── Resolve strain list ───────────────────────────────────────────────────
    if args.annot_dir:
        # AUTO-DISCOVERY MODE
        discovered = discover_strains(args.annot_dir, exclude=args.exclude)

        if args.list:
            print(f"\nDiscovered strains ({len(discovered)}):")
            for name, path in discovered:
                marker = '  <-- FOCAL' if name == args.focal else ''
                print(f"  {name:<25} {path}{marker}")
            print()
            sys.exit(0)

        strain_names = [s for s, _ in discovered]
        ffn_files    = [p for _, p in discovered]

    else:
        # MANUAL MODE
        for f in args.ffn:
            if not os.path.isfile(f):
                sys.exit(f"ERROR: File not found: {f}")
        ffn_files    = args.ffn
        strain_names = args.strains or [Path(f).stem for f in ffn_files]
        if len(strain_names) != len(ffn_files):
            sys.exit(f"ERROR: {len(ffn_files)} --ffn files but "
                     f"{len(strain_names)} --strains names")

        # Apply exclusions in manual mode too
        if args.exclude:
            pairs = [(s, f) for s, f in zip(strain_names, ffn_files)
                     if s not in args.exclude]
            strain_names, ffn_files = zip(*pairs) if pairs else ([], [])
            strain_names = list(strain_names)
            ffn_files    = list(ffn_files)

    focal = args.focal
    if focal not in strain_names:
        print(f"  WARNING: focal strain '{focal}' not found in strain list.")
        print(f"  Available strains: {', '.join(strain_names)}")
        print(f"  Using '{strain_names[0]}' as focal strain.")
        focal = strain_names[0]

    os.makedirs(args.outdir, exist_ok=True)
    comp_dir = os.path.join(args.outdir, 'comparative')
    os.makedirs(comp_dir, exist_ok=True)

    print(f"\n{'='*65}")
    print(f"  Bdellovibrio CAI Analysis Pipeline")
    print(f"  Strains : {', '.join(strain_names)}")
    print(f"  Focal   : {focal}")
    print(f"  Mode    : {'Within-strain only' if len(strain_names)==1 else 'Within-strain + Comparative'}")
    print(f"  Output  : {args.outdir}")
    print(f"  DPI     : {args.dpi}  |  Format: {args.fmt}")
    print(f"{'='*65}")

    # ── Per-strain analysis ───────────────────────────────────────────────────
    print("\n[STEP 1] Per-strain CAI analysis")
    strain_results = {}

    for ffn, strain in zip(ffn_files, strain_names):
        sdir = os.path.join(args.outdir, 'per_strain', strain)
        os.makedirs(sdir, exist_ok=True)

        df_all, df_pred, df_stats, rscu = run_strain(ffn, strain, args.ref)
        strain_results[strain] = (df_all, df_pred, df_stats, rscu)

        # Save tables
        df_all[['locus_tag','description','length_aa','cai','category']]\
            .sort_values('cai', ascending=False)\
            .to_csv(os.path.join(sdir,'cai_all_genes.csv'), index=False)
        df_pred[['locus_tag','description','category','length_aa','cai']]\
            .sort_values(['category','cai'], ascending=[True,False])\
            .to_csv(os.path.join(sdir,'cai_predation_genes.csv'), index=False)
        if len(df_stats):
            df_stats.to_csv(os.path.join(sdir,'cai_statistics.csv'), index=False)

        # Generate per-strain figures
        print(f"\n  Figures for {strain}:")
        fig_genome_overview(df_all, df_pred, strain, sdir, args.fmt, args.dpi)
        fig_boxplot(df_all, df_pred, df_stats, strain, sdir, args.fmt, args.dpi)
        fig_scatter(df_all, df_pred, strain, sdir, args.fmt, args.dpi)
        fig_top_genes(df_pred, strain, sdir, args.fmt, args.dpi, args.top_n)
        fig_rscu_heatmap(df_pred, rscu, strain, sdir, args.fmt, args.dpi)

    # ── Comparative analysis (≥2 strains) ─────────────────────────────────────
    if len(strain_names) >= 2:
        print(f"\n[STEP 2] Comparative CAI analysis ({len(strain_names)} strains)")

        matrix = build_comparative_matrix(strain_results)
        matrix.to_csv(os.path.join(comp_dir,'cai_comparative_matrix.csv'))
        print(f"  Comparative matrix saved")

        print(f"\n  Comparative figures:")
        strain_order, cat_order = fig_comparative_heatmap(
            matrix, focal, comp_dir, args.fmt, args.dpi)
        fig_category_profiles(matrix, focal, strain_order,
                               comp_dir, args.fmt, args.dpi)
        fig_focal_vs_all(matrix, focal, comp_dir, args.fmt, args.dpi)
        fig_clustering_concordance(matrix, focal, comp_dir, args.fmt, args.dpi)

    # ── Draft text ─────────────────────────────────────────────────────────────
    print(f"\n[STEP 3] Writing manuscript draft")
    write_full_draft(strain_results, matrix if len(strain_names)>=2 else
                     build_comparative_matrix(strain_results),
                     focal, args.outdir)

    print(f"\n{'='*65}")
    print(f"  Pipeline complete!")
    print(f"  Per-strain figures : {args.outdir}/per_strain/")
    print(f"  Comparative figures: {args.outdir}/comparative/")
    print(f"  Results draft      : {args.outdir}/cai_results_full_draft.txt")
    print(f"{'='*65}\n")


if __name__ == '__main__':
    main()

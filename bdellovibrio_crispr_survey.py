#!/usr/bin/env python3
"""
=============================================================================
Bdellovibrio CRISPR-Cas Comparative Survey Pipeline
=============================================================================
Author  : Temidayo Oluyomi Elufisan
Date    : 2026

Purpose
-------
Systematic CRISPR-Cas survey across all Bdellovibrio strains in the
annotation directory. Performs:

  1. GFF-based Cas gene detection (keyword matching against Prokka products)
  2. CRISPR repeat array detection using direct repeat k-mer scanning
  3. CRISPR type classification from Cas gene complement
  4. Comparative presence/absence matrix across all strains
  5. Mapping of CRISPR status onto ANI genomospecies groupings
  6. 5 publication-quality figures (PNG + TIFF + SVG at 600 DPI)
  7. Full draft Results + Discussion text

Usage
-----
    python bdellovibrio_crispr_survey.py \\
        --annot_dir bdello_reanalysis/results/annotation \\
        --focal Kdesi \\
        --outdir ./CRISPR_atlas \\
        --dpi 600 --fmt all

Arguments
---------
    --annot_dir   Annotation root directory (auto-discovers strains)
    --focal       Focal strain name (default: Kdesi)
    --outdir      Output directory (default: ./crispr_output)
    --dpi         Figure DPI (default: 600)
    --fmt         png | tiff | svg | all (default: all)
    --list        List discovered strains and exit

Dependencies
------------
    pip install biopython pandas matplotlib scipy numpy seaborn
=============================================================================
"""

import argparse
import os
import sys
import re
import json
import warnings
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns
from scipy.cluster.hierarchy import dendrogram, linkage, leaves_list
from scipy.spatial.distance import pdist

warnings.filterwarnings('ignore')

matplotlib.rcParams.update({
    'font.family':        'DejaVu Sans',
    'font.size':          11,
    'axes.labelsize':     12,
    'axes.titlesize':     13,
    'axes.linewidth':     1.2,
    'xtick.labelsize':    10,
    'ytick.labelsize':    10,
    'xtick.major.width':  1.2,
    'ytick.major.width':  1.2,
    'xtick.major.size':   4,
    'ytick.major.size':   4,
    'legend.fontsize':    10,
    'legend.framealpha':  0.95,
    'legend.edgecolor':   '#CCCCCC',
    'svg.fonttype':       'none',
    'pdf.fonttype':       42,
})

# ─────────────────────────────────────────────────────────────────────────────
# SECTION 1: CAS GENE KEYWORD LIBRARY
# Based on Makarova et al. (2020) Nature Reviews Microbiology
# ─────────────────────────────────────────────────────────────────────────────

# ── Strict regex-based Cas gene patterns ──────────────────────────────────
# Compiled against the product= field ONLY.
# Word-boundary anchors prevent matching "translocase", "helicase", etc.
# Based on Makarova et al. (2020) Nature Reviews Microbiology.

CAS_PATTERNS = {
    'Cas1':  [r'\bcas1\b', r'\bcrispr.associated\s+(endonuclease|protein)\s+cas1\b'],
    'Cas2':  [r'\bcas2\b', r'\bcrispr.associated\s+(protein|endonuclease)\s+cas2\b'],
    'Cas4':  [r'\bcas4\b', r'\bcrispr.associated\s+(exo)?nuclease\s+cas4\b'],
    'Cas3':  [r'\bcas3\b', r'\bcrispr.associated\s+(protein|helicase)\s+cas3\b'],
    'Cas5':  [r'\bcas5\b', r'\bramp\s+protein\s+cas5\b'],
    'Cas6':  [r'\bcas6\b', r'\bpre-crrna\s+processing\s+ribonuclease\b',
              r'\bcrispr.associated\s+rna\s+endonuclease\s+cas6\b'],
    'Cas7':  [r'\bcas7\b', r'\bramp\s+protein\s+cas7\b'],
    'Cas8':  [r'\bcas8\b', r'\bcrispr.associated\s+protein\s+cas8\b'],
    'Cse1':  [r'\bcse1\b', r'\bcas8[ae]\b'],
    'Cse2':  [r'\bcse2\b', r'\bcas11\b'],
    'Cas9':  [r'\bcas9\b', r'\bcsn1\b',
              r'\bcrispr.associated\s+endonuclease\s+cas9\b',
              r'\bcrispr\s+rna.guided\s+endonuclease\s+cas9\b'],
    'Csn2':  [r'\bcsn2\b'],
    'Cas10': [r'\bcas10\b', r'\bpolymerase.cyclase\s+cas10\b'],
    'Csm2':  [r'\bcsm2\b'], 'Csm3': [r'\bcsm3\b'], 'Csm4': [r'\bcsm4\b'],
    'Csm5':  [r'\bcsm5\b'], 'Csm6': [r'\bcsm6\b'],
    'Cmr1':  [r'\bcmr1\b'], 'Cmr2': [r'\bcmr2\b'], 'Cmr3': [r'\bcmr3\b'],
    'Cmr4':  [r'\bcmr4\b'], 'Cmr5': [r'\bcmr5\b'], 'Cmr6': [r'\bcmr6\b'],
    'Csf1':  [r'\bcsf1\b'],
    'Cas12': [r'\bcas12\b', r'\bcpf1\b'],
    'Cas13': [r'\bcas13\b', r'\bc2c2\b'],
    'CasX':  [r'\bcrispr.associated\s+protein\b'],
}
_COMPILED = {g: [re.compile(p, re.IGNORECASE) for p in pats]
             for g, pats in CAS_PATTERNS.items()}

_EXCLUSIONS = [
    'translocase','helicase','transferase','kinase','synthetase','synthase',
    'ligase','dehydrogenase','reductase','oxidase','isomerase','lyase',
    'hydratase','phosphatase','peptidase','protease','permease','channel',
    'porin','secretion','ribosom','rna polymerase','dna polymerase',
    'gyrase','enolase','recombinase',
]

def _match_cas(product):
    """Return (gene_class, product) if genuine Cas gene, else None."""
    prod_lower = product.lower()
    for excl in _EXCLUSIONS:
        if excl in prod_lower:
            if 'crispr-associated' not in prod_lower:
                return None
    for gene, pats in _COMPILED.items():
        for pat in pats:
            if pat.search(product):
                if gene == 'CasX' and 'crispr' not in prod_lower:
                    continue
                return gene
    return None

# Keep ALL_CAS_TERMS as empty (not used with new engine)
ALL_CAS_TERMS = []

# CRISPR type classification from Cas gene signature
def classify_crispr_type(cas_gene_set):
    """Classify CRISPR type from detected Cas gene names."""
    genes = set(g.lower() for g in cas_gene_set)
    if 'cas9' in genes or 'csn2' in genes:
        return 'Type II'
    if 'cas12' in genes or 'cpf1' in genes:
        return 'Type V'
    if 'cas13' in genes:
        return 'Type VI'
    if any(g in genes for g in ['cas10','csm2','csm3','csm4','csm5','csm6',
                                  'cmr1','cmr2','cmr3','cmr4','cmr5','cmr6']):
        return 'Type III'
    if 'cas3' in genes:
        return 'Type I'
    if any(g in genes for g in ['cas1','cas2','cas4','cas5','cas6','cas7','cas8']):
        return 'Type I (partial)'
    return 'Unknown / partial'


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 2: AUTO-DISCOVERY (same logic as CAI pipeline)
# ─────────────────────────────────────────────────────────────────────────────

_SKIP_ENTRIES = {
    'roary_core_phylogeny_best.sh', 'synteny_HD100_vs_Kdesi',
    'synteny_continue.py', 'synteny_mapper.py', 'synteny_mapper_full.py',
    'Kdesi_test',
}

def clean_strain_name(dirname):
    d = dirname
    if d == 'Kdesi_test':
        return 'Kdesi'
    if d == 'Bdellovibrio_reynosensis':
        return 'B_reynosensis'
    for prefix in ['Bdellovibrio_bacteriovorus_', 'Bdellovibrio_svalbardensis_',
                   'Bdellovibrio_exovorus_', 'Bdellovibrio_sp_', 'Bdellovibrio_']:
        if d.startswith(prefix):
            return d[len(prefix):].replace('-', '')
    return d.replace('-', '')

def discover_strains(annot_dir, exclude=None):
    exclude = set(exclude or [])
    found, missing = [], []
    if not os.path.isdir(annot_dir):
        sys.exit(f"ERROR: Annotation directory not found: {annot_dir}")
    for dirname in sorted(os.listdir(annot_dir)):
        full_dir = os.path.join(annot_dir, dirname)
        if not os.path.isdir(full_dir) or dirname in _SKIP_ENTRIES:
            continue
        short = clean_strain_name(dirname)
        if short in exclude:
            continue
        gff = os.path.join(full_dir, f"{dirname}.gff")
        fna = os.path.join(full_dir, f"{dirname}.fna")
        if not os.path.isfile(gff):
            missing.append((dirname, gff))
            continue
        found.append((short, gff, fna if os.path.isfile(fna) else None))
    if missing:
        print(f"  WARNING: {len(missing)} strain(s) skipped — .gff not found")
    print(f"  Discovered {len(found)} strains from {annot_dir}")
    return found


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 3: GFF-BASED CAS GENE SCANNER
# ─────────────────────────────────────────────────────────────────────────────

def scan_gff_for_crispr(gff_path, strain_name):
    """
    Scan a Prokka GFF for Cas gene annotations.
    Returns a detailed dict of all CRISPR-related findings.
    """
    cas_hits = []
    n_cds = 0

    with open(gff_path) as f:
        for line in f:
            if line.startswith('#') or '\tCDS\t' not in line:
                continue
            n_cds += 1
            m_prod = re.search(r'product=([^;]+)', line)
            if not m_prod:
                continue
            product   = m_prod.group(1)
            gene_name = _match_cas(product)
            if gene_name:
                m_locus = re.search(r'locus_tag=([^;]+)', line)
                m_gene  = re.search(r'gene=([^;]+)', line)
                parts   = line.split('\t')
                strand  = parts[6] if len(parts) > 6 else '?'
                cas_hits.append({
                    'strain':     strain_name,
                    'cas_class':  gene_name,
                    'product':    product,
                    'locus_tag':  m_locus.group(1) if m_locus else 'unknown',
                    'gene':       m_gene.group(1)  if m_gene  else '',
                    'start':      int(parts[3])    if len(parts) > 3 else 0,
                    'end':        int(parts[4])    if len(parts) > 4 else 0,
                    'strand':     strand,
                })

    # De-duplicate (same locus may match multiple terms)
    seen = set()
    dedup = []
    for h in cas_hits:
        key = h['locus_tag']
        if key not in seen:
            seen.add(key)
            dedup.append(h)
    cas_hits = dedup

    has_crispr = len(cas_hits) > 0
    cas_gene_names = [h['cas_class'] for h in cas_hits]
    crispr_type    = classify_crispr_type(cas_gene_names) if has_crispr else 'None'

    has_adaptation = any(c in cas_gene_names for c in ['Cas1','Cas2','Cas4'])
    has_effector   = any(c in cas_gene_names for c in ['Cas3','Cas9','Cas10',
                                                         'Cas12','Cas13'])
    has_processing = any(c in cas_gene_names for c in ['Cas6','Cas5','Cas7',
                                                         'Cas8','CasA','CasB'])

    return {
        'strain':             strain_name,
        'has_crispr':         has_crispr,
        'n_cas_genes':        len(cas_hits),
        'crispr_type':        crispr_type,
        'has_adaptation':     has_adaptation,
        'has_effector':       has_effector,
        'has_processing':     has_processing,
        'cas_gene_names':     list(set(cas_gene_names)),
        'cas_genes':          cas_hits,
        'total_cds':          n_cds,
    }


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 4: CRISPR ARRAY DETECTOR (direct repeat k-mer scan)
# ─────────────────────────────────────────────────────────────────────────────

def extract_fasta_from_gff(gff_path):
    """Extract embedded FASTA sequence from Prokka GFF file."""
    seqs = {}
    in_fasta = False
    current_id = None
    current_seq = []
    with open(gff_path) as f:
        for line in f:
            if line.startswith('##FASTA'):
                in_fasta = True
                continue
            if in_fasta:
                line = line.strip()
                if line.startswith('>'):
                    if current_id:
                        seqs[current_id] = ''.join(current_seq)
                    current_id  = line[1:].split()[0]
                    current_seq = []
                elif line:
                    current_seq.append(line.upper())
        if current_id and current_seq:
            seqs[current_id] = ''.join(current_seq)
    return seqs


def scan_for_crispr_arrays(seqs, min_repeat=23, max_repeat=55,
                            min_spacer=20, max_spacer=72, min_copies=3):
    """
    Detect CRISPR arrays by searching for regularly spaced direct repeats.
    Scans both strands.
    Uses a sliding window k-mer approach optimised for speed.
    """
    arrays = []
    rc_table = str.maketrans('ATCG', 'TAGC')

    for seq_id, seq in seqs.items():
        for strand, s in [('+', seq), ('-', seq.translate(rc_table)[::-1])]:
            seq_len = len(s)
            # Sample repeat candidates every 200 bp
            for rep_len in range(min_repeat, max_repeat+1, 2):
                for start in range(0, seq_len - rep_len * min_copies, 200):
                    window_end = min(start + 80000, seq_len)
                    window     = s[start:window_end]
                    repeat     = window[:rep_len]
                    if repeat.count('N') > rep_len * 0.1:
                        continue

                    # Find all exact occurrences
                    positions = []
                    p = 0
                    while True:
                        idx = window.find(repeat, p)
                        if idx == -1:
                            break
                        positions.append(idx + start)
                        p = idx + 1

                    if len(positions) < min_copies:
                        continue

                    spacings = [positions[i+1] - positions[i] - rep_len
                                for i in range(len(positions)-1)]
                    if not all(min_spacer <= sp <= max_spacer for sp in spacings):
                        continue
                    if np.std(spacings) > 12:
                        continue

                    arrays.append({
                        'seq_id':      seq_id,
                        'strand':      strand,
                        'array_start': positions[0],
                        'array_end':   positions[-1] + rep_len,
                        'n_repeats':   len(positions),
                        'repeat_len':  rep_len,
                        'repeat_seq':  repeat,
                        'mean_spacer': np.mean(spacings),
                    })

    # De-duplicate overlapping arrays
    if not arrays:
        return []
    arrays.sort(key=lambda x: (x['seq_id'], x['array_start']))
    dedup = [arrays[0]]
    for a in arrays[1:]:
        last = dedup[-1]
        if (a['seq_id'] == last['seq_id'] and
            a['array_start'] < last['array_end'] + 500 and
            a['n_repeats'] <= last['n_repeats']):
            continue
        dedup.append(a)
    return dedup


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 5: FIGURES
# ─────────────────────────────────────────────────────────────────────────────

C_POSITIVE   = '#C62828'
C_NEGATIVE   = '#CFD8DC'
C_PARTIAL    = '#F57C00'
C_FOCAL      = '#C62828'
C_OTHER      = '#1565C0'

TYPE_COLORS = {
    'Type I':          '#1565C0',
    'Type I (partial)':'#42A5F5',
    'Type II':         '#2E7D32',
    'Type III':        '#6A1B9A',
    'Type IV':         '#F57F17',
    'Type V':          '#00838F',
    'Type VI':         '#AD1457',
    'Unknown / partial':'#FF8F00',
    'None':            '#ECEFF1',
}

def save(fig, outdir, name, fmt, dpi):
    fmts = ['png','tiff','svg'] if fmt == 'all' else [fmt]
    for f in fmts:
        path = os.path.join(outdir, f'{name}.{f}')
        fig.savefig(path, dpi=dpi if f != 'svg' else None,
                    bbox_inches='tight', facecolor='white', format=f)
    plt.close(fig)
    print(f"  Saved: {name}")


def fig_presence_absence(results, focal, outdir, fmt, dpi):
    """
    Fig 1 — CRISPR presence/absence matrix across all strains.
    Rows = strains, columns = Cas gene classes.
    """
    df_list = []
    all_cas_classes = set()
    for r in results:
        for h in r['cas_genes']:
            all_cas_classes.add(h['cas_class'])
    all_cas_classes = sorted(all_cas_classes) or ['(none detected)']

    for r in results:
        strain_cas = {h['cas_class'] for h in r['cas_genes']}
        row = {'Strain': r['strain'],
               'CRISPR_status': 'Positive' if r['has_crispr'] else 'Negative',
               'Type': r['crispr_type']}
        for c in all_cas_classes:
            row[c] = 1 if c in strain_cas else 0
        df_list.append(row)

    df = pd.DataFrame(df_list).set_index('Strain')

    # Sort: positive strains first, then by CRISPR type
    df = df.sort_values(['CRISPR_status','Type'], ascending=[False, True])
    status_col   = df.pop('CRISPR_status')
    type_col     = df.pop('Type')
    matrix       = df[all_cas_classes] if all_cas_classes != ['(none detected)'] else df

    n_strains = len(df)
    n_cas     = len(all_cas_classes)
    fig_h     = max(7, n_strains * 0.35 + 2)
    fig_w     = max(10, n_cas * 0.8 + 4)

    fig, axes = plt.subplots(1, 3, figsize=(fig_w, fig_h),
                              gridspec_kw={'width_ratios': [0.4, n_cas, 0.6],
                                           'wspace': 0.05})
    fig.patch.set_facecolor('white')

    # ── Left: CRISPR type colour bar ────────────────────────────────────────
    ax_type = axes[0]
    for i, strain in enumerate(matrix.index):
        t = type_col[strain]
        ax_type.barh(i, 1, color=TYPE_COLORS.get(t, '#CFD8DC'),
                     edgecolor='white', linewidth=0.5, height=0.88)
    ax_type.set_xlim(0, 1)
    ax_type.set_ylim(-0.5, n_strains - 0.5)
    ax_type.set_yticks(range(n_strains))
    ax_type.set_yticklabels(
        [f'▶ {s}' if s == focal else s for s in matrix.index],
        fontsize=10,
        fontweight='bold' if True else 'normal')
    for i, strain in enumerate(matrix.index):
        if strain == focal:
            ax_type.get_yticklabels()[i].set_color(C_FOCAL)
            ax_type.get_yticklabels()[i].set_fontweight('bold')
    ax_type.set_xticks([])
    ax_type.set_title('Type', fontsize=10, fontweight='bold', pad=6)
    for sp in ['top','right','bottom','left']:
        ax_type.spines[sp].set_visible(False)

    # ── Centre: Cas gene presence/absence heatmap ────────────────────────────
    ax_heat = axes[1]
    data = matrix.values.astype(float)
    im = ax_heat.imshow(data, aspect='auto', cmap='RdBu_r',
                        vmin=0, vmax=1.2, interpolation='nearest')
    ax_heat.set_xticks(range(n_cas))
    ax_heat.set_xticklabels(all_cas_classes, rotation=50, ha='right',
                             fontsize=9.5, fontweight='bold')
    ax_heat.set_yticks([])
    ax_heat.set_title('Cas Gene Presence / Absence', fontsize=11,
                       fontweight='bold', pad=6)
    for sp in ['top','right','bottom','left']:
        ax_heat.spines[sp].set_linewidth(0.8)

    # Grid lines
    for x in np.arange(-0.5, n_cas, 1):
        ax_heat.axvline(x, color='white', lw=0.8)
    for y in np.arange(-0.5, n_strains, 1):
        ax_heat.axhline(y, color='white', lw=0.5)

    # ── Right: summary stats ─────────────────────────────────────────────────
    ax_stat = axes[2]
    n_cas_genes_list = [r['n_cas_genes'] for r in sorted(
        results, key=lambda x: (not x['has_crispr'], x['crispr_type']))]
    y_pos = range(len(n_cas_genes_list))
    colors_bar = [C_POSITIVE if r['has_crispr'] else C_NEGATIVE
                  for r in sorted(results,
                  key=lambda x: (not x['has_crispr'], x['crispr_type']))]
    ax_stat.barh(list(y_pos), n_cas_genes_list, color=colors_bar,
                 edgecolor='white', linewidth=0.5, height=0.75)
    ax_stat.set_yticks([])
    ax_stat.set_xlabel('No. Cas genes', fontsize=9.5)
    ax_stat.set_title('Cas gene\ncount', fontsize=10, fontweight='bold', pad=6)
    ax_stat.spines['top'].set_visible(False)
    ax_stat.spines['right'].set_visible(False)
    ax_stat.set_facecolor('#FAFAFA')
    ax_stat.grid(axis='x', alpha=0.3, ls='--', lw=0.8)

    # Type legend
    type_patches = [mpatches.Patch(color=c, label=t)
                    for t, c in TYPE_COLORS.items() if t != 'None']
    fig.legend(handles=type_patches, loc='lower center',
               bbox_to_anchor=(0.4, -0.04), ncol=4,
               fontsize=9, framealpha=0.97, fancybox=False,
               edgecolor='#CCCCCC', title='CRISPR-Cas Type',
               title_fontsize=10)

    n_pos = sum(1 for r in results if r['has_crispr'])
    n_neg = len(results) - n_pos
    fig.suptitle(
        f'CRISPR-Cas Gene Distribution Across {len(results)} Bdellovibrio Strains\n'
        f'{n_pos} CRISPR-positive ({n_pos/len(results)*100:.0f}%)  |  '
        f'{n_neg} CRISPR-negative ({n_neg/len(results)*100:.0f}%)',
        fontsize=13, fontweight='bold', y=1.01)
    save(fig, outdir, 'Fig1_CRISPR_presence_absence', fmt, dpi)


def fig_distribution_summary(results, focal, outdir, fmt, dpi):
    """
    Fig 2 — Summary overview: prevalence, type distribution, cas gene frequency.
    3-panel figure.
    """
    fig, axes = plt.subplots(1, 3, figsize=(18, 7))
    fig.patch.set_facecolor('white')

    n_pos = sum(1 for r in results if r['has_crispr'])
    n_neg = len(results) - n_pos

    # ── Panel A: pie/donut — positive vs negative ────────────────────────────
    ax = axes[0]
    sizes  = [n_pos, n_neg]
    colors = [C_POSITIVE, C_NEGATIVE]
    labels = [f'CRISPR-positive\n(n={n_pos})', f'CRISPR-negative\n(n={n_neg})']
    wedges, texts, autotexts = ax.pie(
        sizes, labels=labels, colors=colors, autopct='%1.0f%%',
        startangle=90, pctdistance=0.65,
        wedgeprops={'edgecolor':'white','linewidth':2.5},
        textprops={'fontsize':11,'fontweight':'bold'})
    for at in autotexts:
        at.set_fontsize(13)
        at.set_fontweight('bold')
        at.set_color('white')
    # Inner circle (donut)
    centre = plt.Circle((0,0), 0.42, fc='white')
    ax.add_patch(centre)
    ax.text(0, 0, f'{len(results)}\nstrains', ha='center', va='center',
            fontsize=12, fontweight='bold', color='#333')
    ax.set_title('A  CRISPR-Cas Prevalence', fontsize=12,
                  fontweight='bold', pad=14, loc='left')

    # ── Panel B: CRISPR type breakdown ──────────────────────────────────────
    ax2 = axes[1]
    type_counts = {}
    for r in results:
        if r['has_crispr']:
            t = r['crispr_type']
            type_counts[t] = type_counts.get(t, 0) + 1

    if type_counts:
        types  = sorted(type_counts.keys())
        counts = [type_counts[t] for t in types]
        colors_t = [TYPE_COLORS.get(t, '#CFD8DC') for t in types]
        bars = ax2.bar(range(len(types)), counts, color=colors_t,
                       edgecolor='white', linewidth=1.5, width=0.62)
        for bar, val in zip(bars, counts):
            ax2.text(bar.get_x()+bar.get_width()/2, bar.get_height()+0.05,
                     str(val), ha='center', va='bottom',
                     fontsize=12, fontweight='bold')
        ax2.set_xticks(range(len(types)))
        ax2.set_xticklabels(types, fontsize=10.5, rotation=30, ha='right')
        ax2.set_ylabel('Number of Strains', fontsize=11)
    else:
        ax2.text(0.5, 0.5, 'All strains CRISPR-negative',
                 ha='center', va='center', fontsize=12, transform=ax2.transAxes)
    ax2.set_title('B  CRISPR-Cas Type Distribution', fontsize=12,
                   fontweight='bold', pad=14, loc='left')
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)
    ax2.set_facecolor('#FAFAFA')
    ax2.grid(axis='y', alpha=0.3, ls='--', lw=0.8)

    # ── Panel C: per-strain Cas gene count horizontal bar ───────────────────
    ax3 = axes[2]
    sorted_results = sorted(results, key=lambda r: -r['n_cas_genes'])
    strains = [r['strain'] for r in sorted_results]
    counts_c= [r['n_cas_genes'] for r in sorted_results]
    colors_c= [C_FOCAL if r['strain']==focal else
               (C_POSITIVE if r['has_crispr'] else C_NEGATIVE)
               for r in sorted_results]
    ax3.barh(range(len(strains)), counts_c, color=colors_c,
             edgecolor='white', linewidth=0.8, height=0.75)
    ax3.set_yticks(range(len(strains)))
    ax3.set_yticklabels(
        [f'▶ {s}' if s==focal else s for s in strains],
        fontsize=9)
    for i, s in enumerate(strains):
        if s == focal:
            ax3.get_yticklabels()[i].set_color(C_FOCAL)
            ax3.get_yticklabels()[i].set_fontweight('bold')
    ax3.set_xlabel('Number of Cas Genes Detected', fontsize=11)
    ax3.set_title('C  Cas Gene Count per Strain', fontsize=12,
                   fontweight='bold', pad=14, loc='left')
    ax3.spines['top'].set_visible(False)
    ax3.spines['right'].set_visible(False)
    ax3.set_facecolor('#FAFAFA')
    ax3.grid(axis='x', alpha=0.3, ls='--', lw=0.8)
    ax3.axvline(0, color='#333', lw=1)

    plt.tight_layout(w_pad=3.5)
    save(fig, outdir, 'Fig2_CRISPR_distribution_summary', fmt, dpi)


def fig_crispr_on_ani_tree(results, focal, outdir, fmt, dpi):
    """
    Fig 3 — CRISPR status mapped onto ANI genomospecies groupings.
    Horizontal bar chart ordered by ANI genomospecies clade
    (approximated from strain clustering in CAI atlas; user can reorder).
    """
    # ANI-based strain order (from genomospecies dendrogram)
    ANI_ORDER = [
        'JSS', 'HCB337', 'W', 'Tiberius', '109J', 'HD100', 'Bd10',
        'SSB219315', 'Bd5', 'Kdesi', 'Bd16', 'PAP01', 'HCB117', 'BER2',
        'Bd4', '22V', 'HCB162', 'Bd3', '110', 'HCB288', 'HCB274', 'HCB290',
        'HCB209', 'SKB1291224', 'HCB185ZH', 'ZAP7', 'KM01', 'B_reynosensis',
        'NC01', 'EC13', 'RO1', 'YOA24', 'YOA38',
    ]

    res_dict = {r['strain']: r for r in results}
    plot_strains = [s for s in ANI_ORDER if s in res_dict]
    # Add any strains not in ANI_ORDER
    for r in results:
        if r['strain'] not in plot_strains:
            plot_strains.append(r['strain'])

    n = len(plot_strains)
    fig, ax = plt.subplots(figsize=(13, max(7, n * 0.32 + 2)))
    fig.patch.set_facecolor('white')

    y_pos  = range(n)
    colors = []
    widths = []
    for s in plot_strains:
        r = res_dict.get(s)
        if r is None:
            colors.append('#ECEFF1'); widths.append(0)
        elif r['has_crispr']:
            colors.append(TYPE_COLORS.get(r['crispr_type'], C_POSITIVE))
            widths.append(max(r['n_cas_genes'], 0.3))
        else:
            colors.append(C_NEGATIVE); widths.append(0.15)

    ax.barh(list(y_pos), widths, color=colors,
            edgecolor='white', linewidth=0.8, height=0.78)

    # Add cas gene count labels
    for i, (s, w) in enumerate(zip(plot_strains, widths)):
        r = res_dict.get(s)
        if r and r['has_crispr']:
            ax.text(w + 0.08, i, str(r['n_cas_genes']),
                    va='center', fontsize=9, fontweight='bold',
                    color=TYPE_COLORS.get(r['crispr_type'], C_POSITIVE))
        else:
            ax.text(0.3, i, 'NEGATIVE', va='center', fontsize=8.5,
                    color='#90A4AE', fontstyle='italic')

    ax.set_yticks(list(y_pos))
    ax.set_yticklabels(
        [f'▶ {s}' if s == focal else s for s in plot_strains],
        fontsize=10)
    for i, s in enumerate(plot_strains):
        if s == focal:
            ax.get_yticklabels()[i].set_color(C_FOCAL)
            ax.get_yticklabels()[i].set_fontweight('bold')

    ax.set_xlabel('Number of Cas Genes Detected', fontsize=12, labelpad=8)
    ax.set_title('CRISPR-Cas Status Across Bdellovibrio Strains\n'
                 '(ordered by ANI genomospecies topology; bar colour = CRISPR type)',
                 fontsize=12, fontweight='bold', pad=12)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_facecolor('#FAFAFA')
    ax.grid(axis='x', alpha=0.3, ls='--', lw=0.8)

    patches = [mpatches.Patch(color=c, label=t)
               for t, c in TYPE_COLORS.items() if t != 'None'] + \
              [mpatches.Patch(color=C_NEGATIVE, label='CRISPR-negative')]
    ax.legend(handles=patches, fontsize=9, framealpha=0.97,
              loc='lower right', fancybox=False, edgecolor='#CCCCCC',
              title='CRISPR type', title_fontsize=10)

    plt.tight_layout()
    save(fig, outdir, 'Fig3_CRISPR_on_ANI_topology', fmt, dpi)


def fig_cas_gene_heatmap(results, focal, outdir, fmt, dpi):
    """
    Fig 4 — Detailed Cas gene class heatmap for CRISPR-positive strains only.
    """
    pos_results = [r for r in results if r['has_crispr']]
    if not pos_results:
        print("  Skipping Fig4 — no CRISPR-positive strains")
        return

    all_cas = sorted({h['cas_class'] for r in pos_results
                      for h in r['cas_genes']})
    if not all_cas:
        return

    matrix = pd.DataFrame(
        {r['strain']: {h['cas_class']: 1 for h in r['cas_genes']}
         for r in pos_results},
        index=all_cas).fillna(0).T

    fig, ax = plt.subplots(figsize=(max(10, len(all_cas)*1.1 + 3),
                                    max(6, len(pos_results)*0.5 + 2)))
    fig.patch.set_facecolor('white')

    cmap = LinearSegmentedColormap.from_list('crispr', ['#ECEFF1', '#C62828'], N=2)
    sns.heatmap(matrix, ax=ax, cmap=cmap, vmin=0, vmax=1,
                linewidths=1.2, linecolor='white',
                cbar_kws={'label':'Gene Present','shrink':0.4,
                          'ticks':[0,1]},
                xticklabels=True, yticklabels=True)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right',
                       fontsize=10, fontweight='bold')
    ax.set_yticklabels(
        [f'▶ {t.get_text()}' if t.get_text() == focal else t.get_text()
         for t in ax.get_yticklabels()],
        fontsize=10.5)
    for yt in ax.get_yticklabels():
        if yt.get_text().startswith('▶'):
            yt.set_color(C_FOCAL)
            yt.set_fontweight('bold')

    ax.set_xlabel('Cas Gene Class', fontsize=12, labelpad=8)
    ax.set_ylabel('Strain', fontsize=12, labelpad=8)
    ax.set_title(f'Cas Gene Complement — CRISPR-positive Strains Only (n={len(pos_results)})\n'
                 'Dark red = gene present; light grey = absent',
                 fontsize=12, fontweight='bold', pad=12)
    plt.tight_layout()
    save(fig, outdir, 'Fig4_Cas_gene_heatmap', fmt, dpi)


def fig_module_completeness(results, focal, outdir, fmt, dpi):
    """
    Fig 5 — Stacked bar showing module completeness:
    Adaptation (Cas1/2/4) | Processing (Cas5/6/7/8) | Effector (Cas3/9/10/12/13)
    """
    fig, ax = plt.subplots(figsize=(16, 6.5))
    fig.patch.set_facecolor('white')

    sorted_r = sorted(results, key=lambda r: (
        -int(r['has_crispr']),
        -int(r['has_adaptation']),
        -int(r['has_effector'])))

    strains = [r['strain'] for r in sorted_r]
    n = len(strains)
    x = np.arange(n)
    w = 0.65

    adapt   = [1.0 if r['has_adaptation'] else (0.2 if r['has_crispr'] else 0) for r in sorted_r]
    process = [1.0 if r['has_processing'] else (0.2 if r['has_crispr'] else 0) for r in sorted_r]
    effect  = [1.0 if r['has_effector'] else (0.2 if r['has_crispr'] else 0) for r in sorted_r]

    ax.bar(x, adapt,   w, label='Adaptation (Cas1/2/4)',       color='#1565C0', alpha=0.85, edgecolor='white')
    ax.bar(x, process, w, label='Pre-crRNA Processing (Cas5-8)',color='#2E7D32', alpha=0.85,
           bottom=adapt, edgecolor='white')
    ax.bar(x, effect,  w, label='Effector / Interference',      color='#C62828', alpha=0.85,
           bottom=[a+p for a,p in zip(adapt,process)], edgecolor='white')

    # Highlight focal strain
    if focal in strains:
        fi = strains.index(focal)
        ax.axvline(fi, color=C_FOCAL, lw=2.5, alpha=0.5, zorder=1)

    ax.set_xticks(x)
    ax.set_xticklabels(
        [f'▶{s}' if s==focal else s for s in strains],
        rotation=50, ha='right', fontsize=9)
    for xt in ax.get_xticklabels():
        if xt.get_text().startswith('▶'):
            xt.set_color(C_FOCAL)
            xt.set_fontweight('bold')

    ax.set_ylabel('Module Completeness Score', fontsize=12, labelpad=8)
    ax.set_title('CRISPR-Cas Functional Module Completeness\n'
                 '(Solid = module present; faint = partial genes only)',
                 fontsize=12, fontweight='bold', pad=12)
    ax.set_ylim(0, 3.4)
    ax.set_yticks([0, 1, 2, 3])
    ax.set_yticklabels(['0','Adaptation','+ Processing','+ Effector'], fontsize=10)
    ax.legend(fontsize=10, framealpha=0.97, loc='upper right',
              fancybox=False, edgecolor='#CCCCCC')
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.set_facecolor('#FAFAFA')
    ax.grid(axis='y', alpha=0.3, ls='--', lw=0.8, zorder=0)

    plt.tight_layout()
    save(fig, outdir, 'Fig5_CRISPR_module_completeness', fmt, dpi)


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 6: RESULTS + DISCUSSION DRAFT WRITER
# ─────────────────────────────────────────────────────────────────────────────

def write_draft(results, focal, outdir):
    n_total   = len(results)
    n_pos     = sum(1 for r in results if r['has_crispr'])
    n_neg     = n_total - n_pos
    focal_res = next((r for r in results if r['strain'] == focal), None)

    type_counts = {}
    for r in results:
        if r['has_crispr']:
            t = r['crispr_type']
            type_counts[t] = type_counts.get(t, 0) + 1

    pos_strains = [r['strain'] for r in results if r['has_crispr']]
    neg_strains = [r['strain'] for r in results if not r['has_crispr']]
    max_cas = max((r['n_cas_genes'] for r in results), default=0)
    max_strain = next((r['strain'] for r in results
                       if r['n_cas_genes'] == max_cas), 'N/A')

    focal_status = "CRISPR-negative" if focal_res and not focal_res['has_crispr'] \
                   else f"CRISPR-positive ({focal_res['crispr_type']})" \
                   if focal_res else "not determined"

    type_summary = ', '.join(f'{v} × {k}' for k,v in sorted(type_counts.items()))
    if not type_summary:
        type_summary = 'None detected'

    draft = f"""
{'='*75}
MANUSCRIPT DRAFT — CRISPR-Cas Comparative Survey
Generated by bdellovibrio_crispr_survey.py
{'='*75}

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
RESULTS SECTION
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

CRISPR-Cas systems across {n_total} Bdellovibrio strains

To determine the prevalence and diversity of CRISPR-Cas adaptive
immunity systems across the genus Bdellovibrio, all {n_total} genomes
were systematically surveyed for Cas gene annotations using keyword
matching to Prokka annotation products covering all six major CRISPR-Cas
types (Makarova et al., 2020) plus CRISPR repeat arrays were
detected by direct repeat k-mer scanning (Table X; Fig. X).

Of the {n_total} strains analysed, {n_pos} ({n_pos/n_total*100:.0f}%) were
CRISPR-positive, encoding at least one confirmed Cas protein, while
{n_neg} ({n_neg/n_total*100:.0f}%) were completely CRISPR-negative, lacking
both Cas genes and detectable repeat arrays. CRISPR-positive strains
included: {', '.join(pos_strains) if pos_strains else 'none detected'}.

Among CRISPR-positive strains, the following types were identified:
{type_summary}.
The strain with the largest Cas gene complement was {max_strain}
({max_cas} Cas genes).

Bdellovibrio sp. Kdesi was {focal_status},
{'with no Cas genes detected across all ' + str(focal_res['total_cds'] if focal_res else 0) +
' annotated CDS and no CRISPR repeat arrays identified by direct repeat scanning. '
if focal_res and not focal_res['has_crispr'] else
f"encoding {focal_res['n_cas_genes'] if focal_res else 0} Cas proteins constituting " +
f"a {focal_res['crispr_type'] if focal_res else 'N/A'} system."}

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
DISCUSSION SECTION
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

The low prevalence of CRISPR-Cas systems in Bdellovibrio
({n_pos/n_total*100:.0f}%; {n_pos}/{n_total} strains) is consistent with
the documented tendency of obligate predatory and endosymbiotic bacteria
to undergo CRISPR loss during genome reduction (Makarova et al., 2020;
Koonin & Makarova, 2019). Bdellovibrio operates as an obligate
intraperiplasmic predator that spends the majority of its life cycle
inside the bdelloplast, potentially reducing direct exposure to
bacteriophage — the primary evolutionary pressure driving CRISPR
maintenance. Under this model, the selective cost of maintaining the
CRISPR adaptation and interference machinery (Cas1/2 integration,
repeat spacer acquisition, crRNA processing, and effector nuclease
activity) is not offset by sufficient fitness benefit in strains for
which phage predation pressure is relaxed by the intraperiplasmic
lifestyle.

The CRISPR-negative status of Kdesi ({focal_status}) is
therefore expected given its obligate intraperiplasmic lifestyle and
is consistent with the genome streamlining pattern observed across
all analyses in this study. Notably, CRISPR loss in Kdesi cannot be
interpreted as evidence of impaired adaptive immunity per se — multiple
alternative defence systems (restriction-modification, abortive
infection, defence islands) may substitute for CRISPR in strains
where phage exposure is low or episodic.

[NOTE FOR AUTHOR: Compare CRISPR distribution against isolation source
and lifestyle type across your 33 strains:
- Are environmental/wastewater strains more or less CRISPR-positive?
- Do strains from complex microbial communities (e.g. gut, activated sludge)
  show higher CRISPR prevalence than soil/lab strains?
- Does CRISPR presence correlate with larger genome size?
These comparisons would substantially strengthen the Discussion.]

━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
KEY REFERENCES
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━

- Makarova KS et al. (2020). Evolutionary classification of CRISPR-Cas
  systems: a burst of class 2 and derived variants. Nature Reviews
  Microbiology 18:67–83.

- Koonin EV & Makarova KS (2019). Origins and evolution of CRISPR-Cas
  systems. Philosophical Transactions B 374:20180087.

- Bernheim A & Sorek R (2020). The pan-immune system of bacteria:
  antiviral defence as a community resource. Nature Reviews Microbiology
  18:113–119.
{'='*75}
"""
    path = os.path.join(outdir, 'crispr_results_draft.txt')
    with open(path, 'w') as f:
        f.write(draft)
    print(f"\n  Draft saved: {path}")
    print(draft)
    return draft


# ─────────────────────────────────────────────────────────────────────────────
# SECTION 7: MAIN
# ─────────────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description='Bdellovibrio CRISPR-Cas Comparative Survey',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__)

    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument('--annot_dir', metavar='DIR')
    input_group.add_argument('--gff', nargs='+', metavar='FILE')

    parser.add_argument('--strains', nargs='+', default=None)
    parser.add_argument('--focal',   default='Kdesi')
    parser.add_argument('--exclude', nargs='+', default=None)
    parser.add_argument('--outdir',  default='./crispr_output')
    parser.add_argument('--dpi',     type=int, default=600)
    parser.add_argument('--fmt',     default='all',
                        choices=['png','tiff','svg','all'])
    parser.add_argument('--list',    action='store_true')

    args = parser.parse_args()

    # Resolve inputs
    if args.annot_dir:
        discovered = discover_strains(args.annot_dir, exclude=args.exclude)
        if args.list:
            print(f"\nDiscovered strains ({len(discovered)}):")
            for name, gff, fna in discovered:
                marker = '  <-- FOCAL' if name == args.focal else ''
                print(f"  {name:<25} {gff}{marker}")
            sys.exit(0)
        strain_names = [s for s,_,_ in discovered]
        gff_files    = [g for _,g,_ in discovered]
    else:
        gff_files    = args.gff
        strain_names = args.strains or [Path(f).stem for f in gff_files]
        if len(strain_names) != len(gff_files):
            sys.exit("ERROR: --gff and --strains counts must match")

    focal = args.focal
    if focal not in strain_names:
        print(f"  WARNING: focal '{focal}' not in strain list; using '{strain_names[0]}'")
        focal = strain_names[0]

    os.makedirs(args.outdir, exist_ok=True)

    print(f"\n{'='*60}")
    print(f"  Bdellovibrio CRISPR-Cas Survey")
    print(f"  Strains  : {len(strain_names)}")
    print(f"  Focal    : {focal}")
    print(f"  Output   : {args.outdir}")
    print(f"{'='*60}")

    # ── Scan all GFF files ───────────────────────────────────────────────────
    print("\n[STEP 1] Scanning GFF files for Cas genes + CRISPR arrays")
    results = []
    for strain, gff in zip(strain_names, gff_files):
        print(f"  {strain:<25}", end='', flush=True)
        r = scan_gff_for_crispr(gff, strain)

        # Also scan for repeat arrays (extract FASTA from GFF)
        seqs = extract_fasta_from_gff(gff)
        if seqs:
            arrays = scan_for_crispr_arrays(seqs)
            r['crispr_arrays']    = arrays
            r['n_crispr_arrays']  = len(arrays)
            if arrays and not r['has_crispr']:
                r['has_crispr']  = True
                r['crispr_type'] = 'Array only (no Cas genes)'
        else:
            r['crispr_arrays']   = []
            r['n_crispr_arrays'] = 0

        status = 'POSITIVE' if r['has_crispr'] else 'negative'
        print(f"  {status:<12}  {r['n_cas_genes']} Cas genes  "
              f"{r['n_crispr_arrays']} arrays  [{r['crispr_type']}]")
        results.append(r)

    # ── Save CSV ─────────────────────────────────────────────────────────────
    summary_rows = [{
        'Strain':           r['strain'],
        'CRISPR_positive':  r['has_crispr'],
        'CRISPR_type':      r['crispr_type'],
        'n_cas_genes':      r['n_cas_genes'],
        'n_crispr_arrays':  r['n_crispr_arrays'],
        'has_adaptation':   r['has_adaptation'],
        'has_processing':   r['has_processing'],
        'has_effector':     r['has_effector'],
        'cas_gene_list':    ','.join(r['cas_gene_names']),
        'total_cds':        r['total_cds'],
    } for r in results]
    pd.DataFrame(summary_rows).to_csv(
        os.path.join(args.outdir, 'crispr_survey_summary.csv'), index=False)
    print(f"\n  Summary CSV saved")

    # ── Figures ──────────────────────────────────────────────────────────────
    print(f"\n[STEP 2] Generating figures")
    fig_presence_absence(results, focal, args.outdir, args.fmt, args.dpi)
    fig_distribution_summary(results, focal, args.outdir, args.fmt, args.dpi)
    fig_crispr_on_ani_tree(results, focal, args.outdir, args.fmt, args.dpi)
    fig_cas_gene_heatmap(results, focal, args.outdir, args.fmt, args.dpi)
    fig_module_completeness(results, focal, args.outdir, args.fmt, args.dpi)

    # ── Draft ─────────────────────────────────────────────────────────────────
    print(f"\n[STEP 3] Writing Results + Discussion draft")
    write_draft(results, focal, args.outdir)

    print(f"\n{'='*60}")
    print(f"  Pipeline complete!")
    print(f"  CSV summary  : {args.outdir}/crispr_survey_summary.csv")
    print(f"  Figures      : {args.outdir}/Fig1–5_CRISPR_*.png/tiff/svg")
    print(f"  Draft text   : {args.outdir}/crispr_results_draft.txt")
    print(f"{'='*60}\n")


if __name__ == '__main__':
    main()

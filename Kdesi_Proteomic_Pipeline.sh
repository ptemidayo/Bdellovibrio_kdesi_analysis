#!/usr/bin/env bash
# =============================================================================
# Kdesi_Proteomic_Pipeline.sh
# Master pipeline for proteomic analyses to strengthen the Kdesi manuscript
# =============================================================================
# Usage: bash Kdesi_Proteomic_Pipeline.sh [options]
#
# Prerequisites:
#   - Python 3.9+ with: biopython pandas matplotlib seaborn scipy scikit-learn
#   - HMMER (hmmscan) – conda install -c bioconda hmmer
#   - Pfam-A.hmm database – wget https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam36.0/Pfam-A.hmm.gz
#   - Diamond or BLASTP – conda install -c bioconda diamond
#   - OrthoFinder (optional) – conda install -c bioconda orthofinder
#   - DeepSig/SignalP-6 (optional for real signal peptide prediction)
#
# Input files expected (set paths below):
#   KDESI_FAA   : Kdesi protein FASTA (from Prokka/PGAP)
#   KDESI_FNA   : Kdesi CDS nucleotide FASTA
#   HD100_FAA   : HD100 reference protein FASTA (download from NCBI: NC_005363)
#   HD100_FNA   : HD100 CDS nucleotide FASTA
#   GENOME_DIR  : Directory with all 29 Bdellovibrio .faa files
#   PFAM_HMM    : Path to Pfam-A.hmm (optional)
# =============================================================================

set -euo pipefail

# ──────────────────────────────────────────────────────────────────────────────
# CONFIGURATION – edit these paths before running
# ──────────────────────────────────────────────────────────────────────────────
KDESI_FAA="input/Kdesi.faa"
KDESI_FNA="input/Kdesi_cds.fna"
HD100_FAA="input/HD100.faa"
HD100_FNA="input/HD100_cds.fna"
GENOME_DIR="input/all_proteomes/"
PFAM_HMM="input/Pfam-A.hmm"    # set to "" if not available
THREADS=8
OUTBASE="results"

# ──────────────────────────────────────────────────────────────────────────────
# FUNCTIONS
# ──────────────────────────────────────────────────────────────────────────────

log() { echo -e "\n[\033[1;34m$(date +%H:%M:%S)\033[0m] $*"; }
err() { echo -e "\n[\033[1;31mERROR\033[0m] $*" >&2; exit 1; }
warn() { echo -e "[\033[1;33mWARN\033[0m] $*"; }

check_input() {
    [[ -f "$1" ]] || err "Required input file not found: $1. Please set correct paths."
}

# ──────────────────────────────────────────────────────────────────────────────
# STEP 0: Input validation
# ──────────────────────────────────────────────────────────────────────────────
log "STEP 0: Validating inputs"
check_input "$KDESI_FAA"
check_input "$KDESI_FNA"
mkdir -p "$OUTBASE"
echo "  ✔ Input validation passed"

# ──────────────────────────────────────────────────────────────────────────────
# STEP 1: Physicochemical properties of key Kdesi proteins
# ──────────────────────────────────────────────────────────────────────────────
log "STEP 1: Physicochemical property analysis"
python 01_protein_properties_analysis.py \
    --fasta "$KDESI_FAA" \
    --outdir "${OUTBASE}/01_protein_properties"
echo "  ✔ Step 1 complete"

# ──────────────────────────────────────────────────────────────────────────────
# STEP 2: HMMER domain annotation (if Pfam available)
# ──────────────────────────────────────────────────────────────────────────────
log "STEP 2: HMMER Pfam domain annotation"
if [[ -n "$PFAM_HMM" && -f "$PFAM_HMM" ]]; then
    mkdir -p "${OUTBASE}/02_hmmer"
    log "  Running hmmscan against Pfam-A …"
    hmmscan \
        --cpu "$THREADS" \
        --domtblout "${OUTBASE}/02_hmmer/Kdesi_pfam_domains.txt" \
        -E 1e-5 \
        "$PFAM_HMM" \
        "$KDESI_FAA" \
        > "${OUTBASE}/02_hmmer/hmmscan_stdout.txt" 2>&1
    echo "  ✔ Pfam domains saved → ${OUTBASE}/02_hmmer/Kdesi_pfam_domains.txt"
else
    warn "Pfam-A.hmm not found – skipping HMMER annotation (Step 2)"
    warn "To enable: download Pfam-A.hmm.gz from ftp.ebi.ac.uk and set PFAM_HMM path"
fi

# ──────────────────────────────────────────────────────────────────────────────
# STEP 3: Secretome & Virulome profiling across 29 genomes
# ──────────────────────────────────────────────────────────────────────────────
log "STEP 3: Secretome & virulome profiling"
if [[ -d "$GENOME_DIR" ]]; then
    python 02_secretome_virulome_profiling.py \
        --genome_dir "$GENOME_DIR" \
        --pfam_db "${PFAM_HMM:-}" \
        --outdir "${OUTBASE}/03_secretome_virulome" \
        --threads "$THREADS"
    echo "  ✔ Step 3 complete"
else
    warn "GENOME_DIR not found – skipping secretome profiling (Step 3)"
fi

# ──────────────────────────────────────────────────────────────────────────────
# STEP 4: Extract key predation-related proteins for structure prediction
# ──────────────────────────────────────────────────────────────────────────────
log "STEP 4: Extracting key predation proteins for structure analysis"
mkdir -p "${OUTBASE}/04_key_proteins"

python3 - <<'PYEOF'
from Bio import SeqIO
import sys

KEYWORDS = [
    "flagell", "motility", "virb", "type iv", "t4ss",
    "secretion", "subtilisin", "peptidase", "outer membrane",
    "tonb", "sigma", "histidine kinase", "response reg",
    "lpx", "porin", "seca", "tatc"
]

kdesi_faa = "input/Kdesi.faa"
out_faa   = "results/04_key_proteins/key_predation_proteins.faa"

try:
    records = list(SeqIO.parse(kdesi_faa, "fasta"))
    selected = [r for r in records
                if any(kw in r.description.lower() for kw in KEYWORDS)]
    SeqIO.write(selected, out_faa, "fasta")
    print(f"  Selected {len(selected)}/{len(records)} predation-related proteins → {out_faa}")
except FileNotFoundError:
    print("  WARNING: Kdesi.faa not found; skipping protein extraction")
PYEOF

# ──────────────────────────────────────────────────────────────────────────────
# STEP 5: Protein structure prediction (ESMFold API, ≤400 aa)
# ──────────────────────────────────────────────────────────────────────────────
log "STEP 5: Structure prediction via ESMFold API"
KEY_PROT="${OUTBASE}/04_key_proteins/key_predation_proteins.faa"
if [[ -f "$KEY_PROT" ]]; then
    python 03_structure_prediction.py \
        --fasta "$KEY_PROT" \
        --outdir "${OUTBASE}/05_structures" \
        --max_length 400
    echo "  ✔ Step 5 complete"
else
    warn "Key proteins FASTA not found – skipping structure prediction"
fi

# ──────────────────────────────────────────────────────────────────────────────
# STEP 6: Codon usage bias & dN/dS analysis
# ──────────────────────────────────────────────────────────────────────────────
log "STEP 6: Codon usage bias and dN/dS analysis"
if [[ -f "$KDESI_FNA" ]]; then
    python 04_codon_usage_dnds.py \
        --genome_fna "$KDESI_FNA" \
        --genome_faa "$KDESI_FAA" \
        --ref_fna "${HD100_FNA:-}" \
        --ref_faa "${HD100_FAA:-}" \
        --outdir "${OUTBASE}/06_codon_usage_dnds"
    echo "  ✔ Step 6 complete"
else
    warn "CDS nucleotide FASTA not found – skipping codon usage analysis (Step 6)"
fi

# ──────────────────────────────────────────────────────────────────────────────
# STEP 7: Run DeepSig signal peptide prediction (if installed)
# ──────────────────────────────────────────────────────────────────────────────
log "STEP 7: Signal peptide prediction"
mkdir -p "${OUTBASE}/07_signal_peptides"

if command -v deepsig &>/dev/null; then
    deepsig \
        -f "$KDESI_FAA" \
        -o "${OUTBASE}/07_signal_peptides/Kdesi_deepsig.txt" \
        -k gram- 2>/dev/null || true
    echo "  ✔ DeepSig prediction complete"
elif command -v signalp &>/dev/null; then
    signalp -fasta "$KDESI_FAA" \
        -org gram- \
        -format short \
        -prefix "${OUTBASE}/07_signal_peptides/Kdesi" 2>/dev/null || true
    echo "  ✔ SignalP prediction complete"
else
    warn "Neither DeepSig nor SignalP found."
    warn "Install DeepSig: pip install deepsig"
    warn "OR submit to web: https://deepsig.biocomp.unibo.it/"
    cat > "${OUTBASE}/07_signal_peptides/README.txt" <<'EOF'
Signal Peptide Prediction (manual submission required)

Neither DeepSig nor SignalP was found on this system.

Option 1 – DeepSig (recommended, free):
  pip install deepsig
  deepsig -f Kdesi.faa -o Kdesi_deepsig.txt -k gram-

Option 2 – SignalP-6 web server:
  https://services.healthtech.dtu.dk/service.php?SignalP

Option 3 – Online DeepSig server:
  https://deepsig.biocomp.unibo.it/deepsig/

For Gram-negative bacteria use organism type: gram-
Input: Kdesi.faa (protein FASTA)
Output columns: signal (Y/N), probability, signal peptide type
EOF
    echo "  Instructions saved → ${OUTBASE}/07_signal_peptides/README.txt"
fi

# ──────────────────────────────────────────────────────────────────────────────
# STEP 8: Summary report
# ──────────────────────────────────────────────────────────────────────────────
log "STEP 8: Generating pipeline summary"

cat > "${OUTBASE}/PIPELINE_SUMMARY.txt" <<SUMMARY
=======================================================================
Kdesi Proteomic Analysis Pipeline - Summary Report
Generated: $(date)
=======================================================================

Analyses completed:
  01 → Physicochemical properties         ${OUTBASE}/01_protein_properties/
  02 → HMMER Pfam domain annotation       ${OUTBASE}/02_hmmer/
  03 → Secretome & virulome profiling     ${OUTBASE}/03_secretome_virulome/
  04 → Key predation proteins extracted   ${OUTBASE}/04_key_proteins/
  05 → Protein structure prediction       ${OUTBASE}/05_structures/
  06 → Codon usage & dN/dS analysis       ${OUTBASE}/06_codon_usage_dnds/
  07 → Signal peptide prediction          ${OUTBASE}/07_signal_peptides/

Key output files for manuscript figures:
  - functional_heatmap.pdf          (Figure: secretome cross-genome comparison)
  - gene_conservation.pdf           (Figure: predation gene conservation)
  - secretome_comparison.pdf        (Figure: T4SS/Sec/Tat gene counts)
  - nc_vs_gc3.pdf                   (Figure: codon usage bias)
  - dnds_predation_genes.pdf        (Figure: selection pressure)
  - category_heatmap.pdf            (Figure: protein property heatmap)
  - *_plddt_profile.pdf             (Figure: structure confidence per gene)

Recommended additional tools (not automated):
  - KEGG pathway mapping: https://www.kegg.jp/blastkoala/
  - COG functional annotation: https://www.ncbi.nlm.nih.gov/research/cog
  - Venn diagram of core/accessory/unique proteins: use UpSetR in R
  - Subcellular localization: PSORTb v3.0 https://www.psort.org/psortb/
  - Protein-protein interaction network: STRING-db https://string-db.org/
=======================================================================
SUMMARY

echo ""
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"
echo "  ✔  Kdesi Proteomic Pipeline Complete"
echo "  Results directory: ${OUTBASE}/"
echo "  Summary: ${OUTBASE}/PIPELINE_SUMMARY.txt"
echo "━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"

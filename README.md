# Bdellovibrio & Giardia Genomics Analysis Pipeline

**Author:** Temidayo Oluyomi Elufisan, Sc.D.  
**Affiliation:** ORISE Postdoctoral Research Fellow, USDA Agricultural Research Service, Beltsville, MD  
**Year:** 2026  

---

## Overview

This repository contains a suite of Python and Bash scripts developed for comprehensive genomic, proteomic, and evolutionary analyses of *Bdellovibrio* sp. Kdesi and related predatory bacteria, as well as *Giardia duodenalis* comparative genomics. These tools were developed in support of peer-reviewed manuscripts on novel *Bdellovibrio* species characterization and *Giardia* assemblage-specific gene families.

The pipeline spans physicochemical property analysis, secretome/virulome profiling, protein structure prediction, codon usage analysis, selection pressure estimation, CRISPR-Cas comparative surveys, and orthogroup cross-referencing.

---

## Repository Structure

```
.
├── Kdesi_Proteomic_Pipeline.sh          # Master orchestration script
├── 01_protein_properties_analysis.py    # Physicochemical property profiling
├── 02_secretome_virulome_profiling.py   # Secretome & virulome comparative analysis
├── 03_structure_prediction.py           # ESMFold/AlphaFold structure prediction
├── 04_codon_usage_dnds.py               # Codon usage bias & dN/dS analysis
├── bdellovibrio_cai_pipeline.py         # Codon Adaptation Index (CAI) analysis
├── bdellovibrio_crispr_survey.py        # CRISPR-Cas comparative survey
├── compare_genes_homology.py            # Cross-genome gene homology comparison
├── crossref_unique_ogs_essential.py     # Giardia orthogroup × essential gene cross-reference
└── README.md
```

---

## Script Descriptions

### `Kdesi_Proteomic_Pipeline.sh`
Master Bash pipeline that orchestrates all downstream Python scripts in sequence. Handles input validation, calls HMMER for Pfam domain annotation, runs DeepSig/SignalP for signal peptide prediction, and generates a consolidated summary report. Configure input file paths and thread count at the top of the script before running.

**Usage:**
```bash
bash Kdesi_Proteomic_Pipeline.sh
```

---

### `01_protein_properties_analysis.py`
Computes physicochemical properties for all proteins in a *Bdellovibrio* proteome FASTA, with a focus on predation-associated functional categories (flagellar/motility, T4SS, Sec/Tat secretion, peptidases, outer membrane proteins, and more). Outputs per-protein TSV tables, a category-level summary, and three publication-quality PDF figures: pI distribution, MW vs GRAVY scatter, and a normalized property heatmap.

**Usage:**
```bash
python 01_protein_properties_analysis.py \
    --fasta Kdesi.faa \
    --genes_list key_genes.txt \       # optional
    --outdir results/protein_properties
```

---

### `02_secretome_virulome_profiling.py`
Pfam domain-based comparative profiling of 16 functional systems (100+ Pfam accessions) across multiple *Bdellovibrio* genomes. Performs Z-score enrichment analysis, Mann-Whitney U tests, PCA of functional profiles, and pairwise Pearson correlation. Outputs 9 publication-quality figures including a functional heatmap, secretome comparison, PCA plot, radar chart (Kdesi vs HD100 vs genus mean), and per-category boxplots.

**Usage:**
```bash
python 02_secretome_virulome_profiling.py \
    --genome_dir input/all_proteomes/ \
    --pfam_db input/Pfam-A.hmm \
    --outdir results/secretome_virulome \
    --threads 8
```

---

### `03_structure_prediction.py`
Submits key *Bdellovibrio* predation proteins to the ESMFold API (free, no registration required for proteins ≤400 aa) or retrieves structures from the AlphaFold database. Extracts per-residue pLDDT confidence scores, scans for conserved active-site motifs (serine protease catalytic triad, HEXXH metalloprotease motif, Walker-A ATPase box, Tat/Sec signal motifs), and estimates intrinsic disorder. Outputs per-protein pLDDT profile PDFs and a structure summary TSV.

**Usage:**
```bash
python 03_structure_prediction.py \
    --fasta key_proteins.faa \
    --outdir results/structures \
    --max_length 400
```

---

### `04_codon_usage_dnds.py`
Analyzes molecular evolution signals in *Bdellovibrio* predation genes. Calculates Relative Synonymous Codon Usage (RSCU), GC content at synonymous third-codon positions (GC3), and the Effective Number of Codons (Nc) for both predation-associated and housekeeping genes. Generates a Wright neutrality plot (Nc vs GC3). Optionally estimates dN/dS ratios between Kdesi and HD100 orthologs using a Nei-Gojobori approach with Jukes-Cantor correction, and plots selection pressure across the top predation gene orthologs.

**Usage:**
```bash
python 04_codon_usage_dnds.py \
    --genome_fna Kdesi_cds.fna \
    --genome_faa Kdesi.faa \
    --ref_fna HD100_cds.fna \      # optional, for dN/dS
    --ref_faa HD100.faa \          # optional, for dN/dS
    --outdir results/codon_usage
```

---

### `bdellovibrio_cai_pipeline.py`
Dual-mode Codon Adaptation Index (CAI) analysis pipeline for *Bdellovibrio* genomics. **Mode 1** (within-strain) calculates genome-wide CAI using ribosomal proteins as the reference set, classifies predation-associated genes into 15 functional categories, and performs Mann-Whitney U tests with Bonferroni correction against the genomic background. **Mode 2** (cross-strain comparative) builds a per-category median CAI matrix, applies hierarchical clustering, tests concordance with ANI genomospecies groupings, and generates a comparative heatmap with dendrograms. Outputs 5 publication-quality figures per strain plus a combined Results + Discussion draft text.

**Usage:**
```bash
# Auto-discover all strains (recommended)
python bdellovibrio_cai_pipeline.py \
    --annot_dir bdello_reanalysis/results/annotation \
    --focal Kdesi \
    --outdir ./CAI_atlas \
    --dpi 600 --fmt all

# Single strain
python bdellovibrio_cai_pipeline.py \
    --ffn Kdesi.ffn --strain Kdesi
```

---

### `bdellovibrio_crispr_survey.py`
Systematic CRISPR-Cas comparative survey across all *Bdellovibrio* strains in an annotation directory. Detects Cas genes from Prokka GFF annotations by keyword matching, scans for CRISPR repeat arrays by direct repeat k-mer analysis, classifies CRISPR types from Cas gene complements, and generates a presence/absence matrix mapped onto ANI genomospecies groupings. Outputs 5 publication-quality figures (PNG, TIFF, and SVG at configurable DPI) and a full draft Results + Discussion text.

**Usage:**
```bash
python bdellovibrio_crispr_survey.py \
    --annot_dir bdello_reanalysis/results/annotation \
    --focal Kdesi \
    --outdir ./CRISPR_atlas \
    --dpi 600 --fmt all
```

---

### `compare_genes_homology.py`
Cross-genome gene homology comparison tool that accepts multiple Excel/CSV/TSV gene tables and clusters genes into orthogroup-like homologous groups using pairwise sequence alignment (Biopython global alignment or a fallback naive identity). Generates a comparative Excel workbook with: per-genome gene counts, homologous group clusters, pairwise Jaccard similarity statistics, and a presence/absence matrix. Designed for comparing gene sets across multiple *Bdellovibrio* strains or any set of microbial genomes with tabular annotation files.

**Usage:**
```bash
python compare_genes_homology.py \
    --in_dir /path/to/annotation_tables/ \
    --out comparative_gene_homology.xlsx \
    --id 0.35 --cov 0.35
```

---

### `crossref_unique_ogs_essential.py`
Cross-references assemblage-specific orthogroups from OrthoFinder output with essential gene classifications (VSPs, NEK kinases, ARPs, Kinases) from *Giardia duodenalis* comparative genomics. Integrates flexible unique orthogroups, all-genome gene classifications, and per-assemblage diagnostic marker tables into a multi-sheet formatted Excel workbook. Designed for the *Giardia* assemblage A–E comparative genomics manuscript.

**Usage:**
```bash
python crossref_unique_ogs_essential.py \
    --flexible_ogs flexible_unique_orthogroups.tsv \
    --classifications all_gene_classifications.csv \
    --diagnostic_dir marker_candidates/ \
    --output results/crossref_summary.xlsx
```

---

## Dependencies

### Python (≥3.9)
```bash
pip install biopython pandas numpy matplotlib seaborn scipy scikit-learn openpyxl xlsxwriter xlrd requests
```

### External Tools (via conda/mamba recommended)
```bash
conda install -c bioconda hmmer diamond orthofinder
```

| Tool | Purpose | Source |
|------|---------|--------|
| HMMER (`hmmscan`) | Pfam domain annotation | [hmmer.org](http://hmmer.org) |
| Pfam-A.hmm | Domain database | [EBI FTP](https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam36.0/) |
| DIAMOND / BLASTP | Sequence homology | [github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond) |
| OrthoFinder | Orthogroup inference | [github.com/davidemms/OrthoFinder](https://github.com/davidemms/OrthoFinder) |
| DeepSig | Signal peptide prediction | `pip install deepsig` or [web server](https://deepsig.biocomp.unibo.it/) |

---

## Input File Requirements

| Variable | Description | Example |
|----------|-------------|---------|
| `KDESI_FAA` | Protein FASTA (Prokka/PGAP) | `Kdesi.faa` |
| `KDESI_FNA` | CDS nucleotide FASTA | `Kdesi_cds.fna` |
| `HD100_FAA` | HD100 reference proteins | From NCBI: NC_005363 |
| `HD100_FNA` | HD100 CDS nucleotide FASTA | From NCBI: NC_005363 |
| `GENOME_DIR` | Directory of all `.faa` files | `input/all_proteomes/` |
| `PFAM_HMM` | Pfam-A.hmm (optional) | `input/Pfam-A.hmm` |

---

## Key Outputs

| File | Description |
|------|-------------|
| `functional_heatmap.pdf` | Secretome functional profile heatmap across genomes |
| `secretome_comparison.pdf` | T4SS / Sec / Tat gene count comparison |
| `gene_conservation.pdf` | Predation gene conservation plot |
| `nc_vs_gc3.pdf` | Codon usage Wright neutrality plot |
| `dnds_predation_genes.pdf` | Selection pressure (ω) on predation genes |
| `category_heatmap.pdf` | Normalized physicochemical property heatmap |
| `*_plddt_profile.pdf` | Per-residue structure confidence profiles |
| `CAI_atlas/` | CAI figures and Results/Discussion draft text |
| `CRISPR_atlas/` | CRISPR presence/absence matrix and figures |
| `comparative_gene_homology.xlsx` | Cross-genome homolog groups and Jaccard statistics |

---

## Citation

If you use these scripts in your work, please cite the associated manuscripts:

> Elufisan T.O. *et al.* (in preparation). Genomic and proteomic characterization of *Bdellovibrio* sp. Kdesi, a novel predatory bacterium.

> Elufisan T.O. *et al.* (in preparation). Comparative genomics of *Giardia duodenalis* assemblages A–E.

---

## License

MIT License. See `LICENSE` for details.

---

## Contact

**Temidayo Oluyomi Elufisan, Sc.D.**  
USDA Agricultural Research Service, Beltsville, MD  
GitHub: [@your-github-username]

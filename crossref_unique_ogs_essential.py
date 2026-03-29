#!/usr/bin/env python3
"""
Cross-reference assemblage-specific orthogroups AND diagnostic markers
with essential gene classifications (VSP, NEK, ARP, Kinase).

Inputs:
  1. flexible_unique_orthogroups.tsv  (Assemblage, Orthogroup, Genes)
  2. all_gene_classifications.csv     (gene_id, genome, assemblage, category, orthogroup)
  3. excellent_assemblage_{A-E}.csv   (diagnostic markers per assemblage)
  4. excellent_markers_{A-E}.csv      (annotated diagnostic markers with function)

Output:
  - Summary tables for both unique OGs and diagnostic markers
  - Excel workbook with formatted multi-sheet results
  - CSV and text reports
"""

import pandas as pd
import os
import re
import sys
import argparse
from collections import defaultdict
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

# Defaults
DEFAULT_FLEXIBLE = "/90daydata/giardia_wgs/Temidayo/proteome/OrthoFinder_Final_Results/flexible_unique_orthogroups.tsv"
DEFAULT_CLASSIFICATIONS = "/90daydata/giardia_wgs/Temidayo/proteome/essential_genes_deduplicated_per_assemblage/all_gene_classifications.csv"
DEFAULT_DIAGNOSTIC = "/90daydata/giardia_wgs/Temidayo/proteome/assemblage_diagnostic_markers/marker_candidates"
DEFAULT_DIAGNOSTIC_ANNOT = "/90daydata/giardia_wgs/Temidayo/proteome/diagnostic_marker_annotations/tables_excellent"
DEFAULT_PROTEOME = "/project/giardia_wgs/Temidayo/giardia_annotation_pipeline/Giardia_annotation_for_downstream_analysis/proteome"
DEFAULT_OUTPUT = "/90daydata/giardia_wgs/Temidayo/proteome/essential_genes_deduplicated_per_assemblage"

ASSEMBLAGE_ORDER = ['A', 'B', 'C', 'D', 'E']
ESSENTIAL_CATEGORIES = ['VSP_True', 'VSP_Pseudogene', 'NEK', 'ARP-1', 'ARP-2', 'ARP-3', 'Kinase']


def parse_args():
    p = argparse.ArgumentParser(
        description="Cross-reference assemblage-specific OGs and diagnostic markers with essential gene classifications")
    p.add_argument('-f', '--flexible', default=DEFAULT_FLEXIBLE,
                   help='flexible_unique_orthogroups.tsv')
    p.add_argument('-c', '--classifications', default=DEFAULT_CLASSIFICATIONS,
                   help='all_gene_classifications.csv from deduplication script')
    p.add_argument('-d', '--diagnostic', default=DEFAULT_DIAGNOSTIC,
                   help='Directory with excellent_assemblage_{A-E}.csv files')
    p.add_argument('-a', '--diagnostic-annot', default=DEFAULT_DIAGNOSTIC_ANNOT,
                   help='Directory with excellent_markers_{A-E}.csv (annotated) files')
    p.add_argument('-p', '--proteome', default=DEFAULT_PROTEOME,
                   help='Directory with per-genome .faa proteome files')
    p.add_argument('-o', '--output', default=DEFAULT_OUTPUT,
                   help='Output directory')
    return p.parse_args()


# ===============================================================================
# DATA LOADING
# ===============================================================================

def load_flexible_unique(filepath):
    """Load flexible unique orthogroups TSV -> dict of {assemblage: {OG: [genes]}}"""
    print(f"\n[1a] Loading flexible unique orthogroups from: {filepath}")

    result = defaultdict(dict)

    with open(filepath, 'r') as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) < 3:
                continue
            asm_raw = parts[0].strip()
            og = parts[1].strip()
            genes_str = parts[2].strip()
            asm = asm_raw.replace('Assemblage', '').strip()
            genes = [g.strip() for g in re.split(r'[,\s]+', genes_str) if g.strip()]
            result[asm][og] = genes

    for asm in sorted(result.keys()):
        n_ogs = len(result[asm])
        n_genes = sum(len(gs) for gs in result[asm].values())
        print(f"    Assemblage {asm}: {n_ogs} OGs, {n_genes} genes")

    return result


def load_diagnostic_markers(diag_dir, annot_dir):
    """Load excellent diagnostic marker CSVs.

    Returns:
        marker_ogs: dict {asm: {OG: {genes:[], gene_count, freq_pct, genomes_present, genomes_total}}}
        annotations: dict {OG: {primary_annotation, function_category, all_domains, all_interpro, ...}}
    """
    print(f"\n[1b] Loading diagnostic markers from: {diag_dir}")

    marker_ogs = defaultdict(dict)

    for asm in ASSEMBLAGE_ORDER:
        filepath = os.path.join(diag_dir, f"excellent_assemblage_{asm}.csv")
        if not os.path.exists(filepath):
            print(f"    WARNING: {filepath} not found, skipping assemblage {asm}")
            continue

        df = pd.read_csv(filepath)
        for _, row in df.iterrows():
            og = str(row['orthogroup']).strip()
            genes_str = str(row.get('genes', ''))
            genes = [g.strip() for g in re.split(r'[;,\s]+', genes_str) if g.strip()]

            marker_ogs[asm][og] = {
                'genes': genes,
                'gene_count': int(row.get('gene_count', len(genes))),
                'frequency_percent': float(row.get('frequency_percent', 0)),
                'genomes_present': int(row.get('genomes_present', 0)),
                'genomes_total': int(row.get('genomes_total', 0)),
                'specificity': float(row.get('specificity', 1.0)),
            }

        print(f"    Assemblage {asm}: {len(marker_ogs[asm])} excellent diagnostic markers")

    # Load annotations
    print(f"\n[1c] Loading diagnostic marker annotations from: {annot_dir}")
    annotations = {}

    for asm in ASSEMBLAGE_ORDER:
        annot_file = os.path.join(annot_dir, f"excellent_markers_{asm}.csv")
        if not os.path.exists(annot_file):
            continue

        df = pd.read_csv(annot_file)
        for _, row in df.iterrows():
            og = str(row['orthogroup']).strip()
            annotations[og] = {
                'primary_annotation': str(row.get('primary_annotation', '-')),
                'function_category': str(row.get('function_category', 'Unknown')),
                'all_domains': str(row.get('all_domains', '-')),
                'all_interpro': str(row.get('all_interpro', '-')),
                'annotation_rate': float(row.get('annotation_rate', 0)),
                'avg_length': float(row.get('avg_length', 0)),
            }

    print(f"    Loaded annotations for {len(annotations)} OGs")

    return marker_ogs, annotations


def load_classifications(filepath):
    """Load all_gene_classifications.csv -> dict of {gene_id: category}"""
    print(f"\n[2] Loading essential gene classifications from: {filepath}")

    df = pd.read_csv(filepath)
    print(f"    {len(df)} total classified genes")
    print(f"    Categories: {df['category'].value_counts().to_dict()}")

    gene_to_cat = {}
    for _, row in df.iterrows():
        gid = str(row['gene_id']).strip()
        cat = str(row['category']).strip()
        gene_to_cat[gid] = cat

    return gene_to_cat


# ===============================================================================
# CROSS-REFERENCE
# ===============================================================================

def cross_reference(og_data, gene_to_cat, label="OGs"):
    """For each OG, determine if its genes are essential.

    Args:
        og_data: dict {assemblage: {OG: [genes]}} or {assemblage: {OG: {genes:[], ...}}}
        gene_to_cat: dict {gene_id: category}
        label: description for logging
    """
    print(f"\n[3] Cross-referencing {label} with essential gene classifications...")

    results = []

    for asm in ASSEMBLAGE_ORDER:
        if asm not in og_data:
            continue

        ogs = og_data[asm]

        for og, data in ogs.items():
            if isinstance(data, dict):
                genes = data.get('genes', [])
            else:
                genes = data

            categories_found = defaultdict(list)
            unclassified = []

            for gene in genes:
                cat = gene_to_cat.get(gene)
                if cat:
                    categories_found[cat].append(gene)
                else:
                    unclassified.append(gene)

            if categories_found:
                dominant = max(categories_found.keys(), key=lambda k: len(categories_found[k]))
                all_cats = sorted(categories_found.keys())
            else:
                dominant = 'Non-essential'
                all_cats = ['Non-essential']

            results.append({
                'Assemblage': asm,
                'Orthogroup': og,
                'Total_Genes': len(genes),
                'Essential_Genes': sum(len(v) for v in categories_found.values()),
                'Non_Essential_Genes': len(unclassified),
                'Dominant_Category': dominant,
                'All_Categories': ';'.join(all_cats),
                'Category_Counts': ';'.join(f"{k}:{len(v)}" for k, v in sorted(categories_found.items())),
                'Essential_Gene_IDs': ';'.join(g for gs in categories_found.values() for g in gs),
            })

    return pd.DataFrame(results)


def make_summary_tables(df_results):
    """Create summary tables from cross-reference results."""

    summary_rows = []
    for asm in ASSEMBLAGE_ORDER:
        da = df_results[df_results['Assemblage'] == asm]
        if da.empty:
            continue
        row = {'Assemblage': asm, 'Total_Unique_OGs': len(da)}
        essential_ogs = da[da['Dominant_Category'] != 'Non-essential']
        row['Essential_OGs'] = len(essential_ogs)
        row['Non_Essential_OGs'] = len(da) - len(essential_ogs)
        for cat in ESSENTIAL_CATEGORIES:
            row[cat] = len(da[da['Dominant_Category'] == cat])
        row['Total_Essential_Genes_in_Unique_OGs'] = int(da['Essential_Genes'].sum())
        row['Total_Genes_in_Unique_OGs'] = int(da['Total_Genes'].sum())
        summary_rows.append(row)
    df_summary = pd.DataFrame(summary_rows)

    any_match_rows = []
    for asm in ASSEMBLAGE_ORDER:
        da = df_results[df_results['Assemblage'] == asm]
        if da.empty:
            continue
        row = {'Assemblage': asm, 'Total_Unique_OGs': len(da)}
        for cat in ESSENTIAL_CATEGORIES:
            n = 0
            for _, r in da.iterrows():
                if cat in str(r['All_Categories']):
                    n += 1
            row[cat] = n
        row['Any_Essential'] = len(da[da['Dominant_Category'] != 'Non-essential'])
        row['Non_Essential'] = len(da[da['Dominant_Category'] == 'Non-essential'])
        any_match_rows.append(row)
    df_any = pd.DataFrame(any_match_rows)

    grouped_rows = []
    group_map = {
        'VSP': ['VSP_True', 'VSP_Pseudogene'],
        'NEK': ['NEK'],
        'ARP': ['ARP-1', 'ARP-2', 'ARP-3'],
        'Kinase': ['Kinase'],
    }
    for asm in ASSEMBLAGE_ORDER:
        da = df_results[df_results['Assemblage'] == asm]
        if da.empty:
            continue
        row = {'Assemblage': asm}
        total_ess = 0
        for group_name, cats in group_map.items():
            n = len(da[da['Dominant_Category'].isin(cats)])
            row[group_name] = n
            total_ess += n
        row['Total_Essential'] = total_ess
        row['Non_Essential'] = len(da) - total_ess
        row['Total_Unique_OGs'] = len(da)
        grouped_rows.append(row)
    df_grouped = pd.DataFrame(grouped_rows)

    return df_summary, df_any, df_grouped


def build_diagnostic_detail(df_diag_results, marker_ogs, annotations):
    """Enrich diagnostic marker results with annotation info."""

    rows = []
    for _, r in df_diag_results.iterrows():
        og = r['Orthogroup']
        asm = r['Assemblage']

        meta = marker_ogs.get(asm, {}).get(og, {})
        annot = annotations.get(og, {})

        rows.append({
            'Assemblage': asm,
            'Orthogroup': og,
            'Frequency_Percent': round(meta.get('frequency_percent', 0), 1),
            'Genomes_Present': meta.get('genomes_present', 0),
            'Genomes_Total': meta.get('genomes_total', 0),
            'Gene_Count': meta.get('gene_count', r['Total_Genes']),
            'Essential_Genes': r['Essential_Genes'],
            'Dominant_Category': r['Dominant_Category'],
            'All_Categories': r['All_Categories'],
            'Category_Counts': r['Category_Counts'],
            'Primary_Annotation': annot.get('primary_annotation', '-'),
            'Function_Category': annot.get('function_category', 'Unknown'),
            'All_Domains': annot.get('all_domains', '-'),
            'All_InterPro': annot.get('all_interpro', '-'),
            'Annotation_Rate': round(annot.get('annotation_rate', 0), 1),
            'Avg_Length': round(annot.get('avg_length', 0), 0),
            'Essential_Gene_IDs': r['Essential_Gene_IDs'],
        })

    return pd.DataFrame(rows)


# ===============================================================================
# FASTA EXTRACTION
# ===============================================================================

def load_proteome_index(proteome_dir):
    """Index all gene IDs from .faa files → {gene_id: (filepath, offset, length)}.
    
    Uses a memory-efficient approach: stores file position offsets rather than
    loading all sequences into memory.
    """
    print(f"\n[1d] Indexing proteome FASTA files from: {proteome_dir}")
    
    gene_index = {}  # {gene_id: (filepath, header_line, seq)}
    
    faa_files = sorted([f for f in os.listdir(proteome_dir) if f.endswith('.faa')])
    print(f"    Found {len(faa_files)} .faa files")
    
    total_genes = 0
    for faa in faa_files:
        filepath = os.path.join(proteome_dir, faa)
        current_id = None
        current_header = None
        current_seq = []
        
        with open(filepath, 'r') as f:
            for line in f:
                line = line.rstrip()
                if line.startswith('>'):
                    # Save previous gene
                    if current_id:
                        gene_index[current_id] = (current_header, ''.join(current_seq))
                        total_genes += 1
                    
                    current_header = line
                    # Extract gene ID (first word after >)
                    current_id = line[1:].split()[0].strip()
                    current_seq = []
                else:
                    current_seq.append(line)
            
            # Save last gene
            if current_id:
                gene_index[current_id] = (current_header, ''.join(current_seq))
                total_genes += 1
    
    print(f"    Indexed {total_genes} protein sequences across {len(faa_files)} genomes")
    return gene_index


def extract_diagnostic_marker_fastas(marker_ogs, gene_index, gene_to_cat, annotations, output_dir):
    """Extract FASTA files for each diagnostic marker OG per assemblage.
    
    Creates:
        output_dir/
            diagnostic_marker_fastas/
                AssemblageA/
                    OG0000072.faa          (per-OG FASTA)
                    OG0000095.faa
                    ...
                    AssemblageA_all_markers.faa  (combined)
                AssemblageB/
                    ...
                All_diagnostic_markers.faa      (all assemblages combined)
                extraction_summary.tsv          (stats per OG)
    """
    print(f"\n[6] Extracting FASTA sequences for diagnostic marker OGs...")
    
    fasta_dir = os.path.join(output_dir, "diagnostic_marker_fastas")
    os.makedirs(fasta_dir, exist_ok=True)
    
    summary_rows = []
    all_combined_records = []
    
    for asm in ASSEMBLAGE_ORDER:
        if asm not in marker_ogs:
            continue
        
        asm_dir = os.path.join(fasta_dir, f"Assemblage{asm}")
        os.makedirs(asm_dir, exist_ok=True)
        
        asm_records = []
        ogs = marker_ogs[asm]
        
        for og, og_data in sorted(ogs.items()):
            genes = og_data['genes']
            
            # Get annotation info
            annot = annotations.get(og, {})
            primary_annot = annot.get('primary_annotation', '-')
            func_cat = annot.get('function_category', 'Unknown')
            
            # Get essential gene category
            essential_cats = defaultdict(int)
            for gid in genes:
                cat = gene_to_cat.get(gid)
                if cat:
                    essential_cats[cat] += 1
            
            dominant_essential = max(essential_cats, key=essential_cats.get) if essential_cats else 'Non-essential'
            
            # Extract sequences
            og_records = []
            found = 0
            missing = 0
            
            for gid in genes:
                if gid in gene_index:
                    header, seq = gene_index[gid]
                    # Enrich header with OG + assemblage + category info
                    enriched_header = (
                        f">{gid} orthogroup={og} assemblage={asm} "
                        f"essential={dominant_essential} annotation={primary_annot}"
                    )
                    og_records.append((enriched_header, seq))
                    found += 1
                else:
                    missing += 1
            
            # Write per-OG FASTA
            if og_records:
                og_fasta = os.path.join(asm_dir, f"{og}.faa")
                with open(og_fasta, 'w') as f:
                    for header, seq in og_records:
                        f.write(f"{header}\n")
                        # Write sequence in 80-char lines
                        for i in range(0, len(seq), 80):
                            f.write(f"{seq[i:i+80]}\n")
                
                asm_records.extend(og_records)
                all_combined_records.extend(og_records)
            
            summary_rows.append({
                'Assemblage': asm,
                'Orthogroup': og,
                'Total_Genes_Listed': len(genes),
                'Sequences_Found': found,
                'Sequences_Missing': missing,
                'Dominant_Essential': dominant_essential,
                'Essential_Counts': ';'.join(f"{k}:{v}" for k, v in sorted(essential_cats.items())),
                'Primary_Annotation': primary_annot,
                'Function_Category': func_cat,
            })
        
        # Write per-assemblage combined FASTA
        if asm_records:
            asm_fasta = os.path.join(asm_dir, f"Assemblage{asm}_all_markers.faa")
            with open(asm_fasta, 'w') as f:
                for header, seq in asm_records:
                    f.write(f"{header}\n")
                    for i in range(0, len(seq), 80):
                        f.write(f"{seq[i:i+80]}\n")
            
            print(f"    Assemblage {asm}: {len(ogs)} OGs, {len(asm_records)} sequences → {asm_fasta}")
    
    # Write all-assemblages combined FASTA
    if all_combined_records:
        all_fasta = os.path.join(fasta_dir, "All_diagnostic_markers.faa")
        with open(all_fasta, 'w') as f:
            for header, seq in all_combined_records:
                f.write(f"{header}\n")
                for i in range(0, len(seq), 80):
                    f.write(f"{seq[i:i+80]}\n")
        print(f"    Combined: {len(all_combined_records)} total sequences → {all_fasta}")
    
    # Write extraction summary
    df_summary = pd.DataFrame(summary_rows)
    summary_file = os.path.join(fasta_dir, "extraction_summary.tsv")
    df_summary.to_csv(summary_file, sep='\t', index=False)
    print(f"    Summary: {summary_file}")
    
    # Report missing sequences
    total_missing = sum(r['Sequences_Missing'] for r in summary_rows)
    total_found = sum(r['Sequences_Found'] for r in summary_rows)
    if total_missing > 0:
        print(f"    WARNING: {total_missing} sequences not found in proteome files "
              f"({total_found} found, {total_missing} missing)")
    else:
        print(f"    All {total_found} sequences successfully extracted")
    
    return df_summary


# ===============================================================================
# EXCEL OUTPUT
# ===============================================================================

def write_excel(filepath, flex_data, diag_data):
    """Write all results to a formatted multi-sheet Excel workbook."""

    wb = Workbook()

    # Styles
    header_font = Font(name='Arial', bold=True, size=11, color='FFFFFF')
    header_fill = PatternFill(start_color='2F5496', end_color='2F5496', fill_type='solid')
    header_fill_green = PatternFill(start_color='548235', end_color='548235', fill_type='solid')
    header_align = Alignment(horizontal='center', vertical='center', wrap_text=True)

    title_font = Font(name='Arial', bold=True, size=14, color='2F5496')
    title_font_green = Font(name='Arial', bold=True, size=14, color='548235')
    subtitle_font = Font(name='Arial', bold=True, size=11, color='2F5496')

    data_font = Font(name='Arial', size=10)
    data_align_center = Alignment(horizontal='center', vertical='center')
    data_align_left = Alignment(horizontal='left', vertical='center', wrap_text=True)

    total_font = Font(name='Arial', bold=True, size=10)
    total_fill = PatternFill(start_color='D6E4F0', end_color='D6E4F0', fill_type='solid')
    pct_font = Font(name='Arial', bold=True, size=10, color='C00000')
    stripe_fill = PatternFill(start_color='F2F2F2', end_color='F2F2F2', fill_type='solid')

    thin_border = Border(
        left=Side(style='thin', color='D9D9D9'), right=Side(style='thin', color='D9D9D9'),
        top=Side(style='thin', color='D9D9D9'), bottom=Side(style='thin', color='D9D9D9')
    )

    cat_colors = {
        'VSP_True': PatternFill(start_color='E2EFDA', end_color='E2EFDA', fill_type='solid'),
        'VSP_Pseudogene': PatternFill(start_color='FFF2CC', end_color='FFF2CC', fill_type='solid'),
        'NEK': PatternFill(start_color='D9E2F3', end_color='D9E2F3', fill_type='solid'),
        'ARP-1': PatternFill(start_color='FCE4D6', end_color='FCE4D6', fill_type='solid'),
        'ARP-2': PatternFill(start_color='FCE4D6', end_color='FCE4D6', fill_type='solid'),
        'ARP-3': PatternFill(start_color='FCE4D6', end_color='FCE4D6', fill_type='solid'),
        'Kinase': PatternFill(start_color='E2D9F3', end_color='E2D9F3', fill_type='solid'),
        'Non-essential': PatternFill(start_color='F2F2F2', end_color='F2F2F2', fill_type='solid'),
    }

    func_colors = {
        'Surface/Adhesion': PatternFill(start_color='E2EFDA', end_color='E2EFDA', fill_type='solid'),
        'Signaling/Regulation': PatternFill(start_color='D9E2F3', end_color='D9E2F3', fill_type='solid'),
        'Structural': PatternFill(start_color='FCE4D6', end_color='FCE4D6', fill_type='solid'),
        'Unknown': PatternFill(start_color='F2F2F2', end_color='F2F2F2', fill_type='solid'),
    }

    def write_header(ws, row, headers, fill=None):
        hfill = fill or header_fill
        for col, h in enumerate(headers, 1):
            cell = ws.cell(row=row, column=col, value=h)
            cell.font = header_font
            cell.fill = hfill
            cell.alignment = header_align
            cell.border = thin_border

    def write_data_row(ws, row, values, is_total=False, cat_col=None, func_col=None):
        for col, v in enumerate(values, 1):
            cell = ws.cell(row=row, column=col, value=v)
            cell.border = thin_border
            if is_total:
                cell.font = total_font
                cell.fill = total_fill
            else:
                cell.font = data_font
                if row % 2 == 0:
                    cell.fill = stripe_fill
            cell.alignment = data_align_center if col > 1 else data_align_left

        if cat_col is not None and not is_total:
            cat_val = str(values[cat_col - 1]) if cat_col <= len(values) else ''
            if cat_val in cat_colors:
                ws.cell(row=row, column=cat_col).fill = cat_colors[cat_val]

        if func_col is not None and not is_total:
            func_val = str(values[func_col - 1]) if func_col <= len(values) else ''
            if func_val in func_colors:
                ws.cell(row=row, column=func_col).fill = func_colors[func_val]

    def autofit_columns(ws, min_width=10, max_width=45):
        for col in ws.columns:
            max_len = 0
            col_letter = get_column_letter(col[0].column)
            for cell in col:
                if cell.value:
                    max_len = max(max_len, len(str(cell.value)))
            ws.column_dimensions[col_letter].width = min(max(max_len + 3, min_width), max_width)

    def add_total_row(ws, row, df, cols, label='TOTAL'):
        vals = [label]
        for c in cols:
            vals.append(int(df[c].sum()) if c in df.columns else 0)
        write_data_row(ws, row, vals, is_total=True)

    # ===================================================================
    # Sheet 1: Overview
    # ===================================================================
    ws = wb.active
    ws.title = "Overview"
    ws.sheet_properties.tabColor = "2F5496"

    ws.cell(row=1, column=1, value="Essential Genes in Assemblage-Specific OGs & Diagnostic Markers").font = title_font
    ws.cell(row=3, column=1, value="Data Sources").font = subtitle_font

    info = [
        ("Assemblage-specific OGs", "Flexible unique orthogroups (present in >=75% intra, 0% inter-assemblage)"),
        ("Diagnostic markers", "Excellent classification: >=75% intra-assemblage, 100% specificity"),
        ("Essential gene sources", "VSP (Xu + InterPro), NEK/Kinase (InterPro PF00069), ARP (Pfam domains)"),
        ("Deduplication", "OrthoFinder orthogroups; each OG counted once per assemblage"),
    ]
    for i, (label, val) in enumerate(info):
        r = 5 + i
        ws.cell(row=r, column=1, value=label).font = Font(name='Arial', bold=True, size=10)
        ws.cell(row=r, column=2, value=val).font = data_font

    ws.cell(row=11, column=1, value="ASSEMBLAGE-SPECIFIC OGs: % Essential").font = subtitle_font
    r = 12
    for _, row_data in flex_data['grouped'].iterrows():
        total = row_data['Total_Unique_OGs']
        ess = row_data['Total_Essential']
        pct = ess / total * 100 if total > 0 else 0
        ws.cell(row=r, column=1, value=f"Assemblage {row_data['Assemblage']}").font = data_font
        ws.cell(row=r, column=2, value=f"{ess}/{total} ({pct:.1f}%)").font = pct_font
        r += 1

    ws.cell(row=r + 1, column=1, value="DIAGNOSTIC MARKERS: % Essential").font = Font(name='Arial', bold=True, size=11, color='548235')
    r += 2
    for _, row_data in diag_data['grouped'].iterrows():
        total = row_data['Total_Unique_OGs']
        ess = row_data['Total_Essential']
        pct = ess / total * 100 if total > 0 else 0
        ws.cell(row=r, column=1, value=f"Assemblage {row_data['Assemblage']}").font = data_font
        ws.cell(row=r, column=2, value=f"{ess}/{total} ({pct:.1f}%)").font = pct_font
        r += 1

    ws.column_dimensions['A'].width = 30
    ws.column_dimensions['B'].width = 75

    # ===================================================================
    # Sheet 2: Flex Category Breakdown
    # ===================================================================
    ws2 = wb.create_sheet("Flex Category Breakdown")
    ws2.sheet_properties.tabColor = "2F5496"
    ws2.cell(row=1, column=1, value="Assemblage-Specific OGs: Essential Gene Breakdown").font = title_font

    headers = ['Assemblage'] + ESSENTIAL_CATEGORIES + ['Non-Essential', 'Total OGs']
    write_header(ws2, 3, headers)
    r = 4
    df_s = flex_data['summary']
    for _, row_data in df_s.iterrows():
        vals = [row_data['Assemblage']] + [row_data.get(cat, 0) for cat in ESSENTIAL_CATEGORIES] + \
               [row_data.get('Non_Essential_OGs', 0), row_data.get('Total_Unique_OGs', 0)]
        write_data_row(ws2, r, vals)
        r += 1
    add_total_row(ws2, r, df_s, ESSENTIAL_CATEGORIES + ['Non_Essential_OGs', 'Total_Unique_OGs'])
    autofit_columns(ws2)

    # ===================================================================
    # Sheet 3: Flex Grouped Summary
    # ===================================================================
    ws3 = wb.create_sheet("Flex Grouped Summary")
    ws3.sheet_properties.tabColor = "BF8F00"
    ws3.cell(row=1, column=1, value="Assemblage-Specific OGs: Grouped Summary").font = title_font
    headers = ['Assemblage', 'VSP', 'NEK', 'ARP', 'Kinase', 'Total Essential', 'Non-Essential', 'Total OGs']
    write_header(ws3, 3, headers)
    r = 4
    df_g = flex_data['grouped']
    for _, row_data in df_g.iterrows():
        vals = [row_data['Assemblage'], row_data['VSP'], row_data['NEK'], row_data['ARP'],
                row_data['Kinase'], row_data['Total_Essential'], row_data['Non_Essential'], row_data['Total_Unique_OGs']]
        write_data_row(ws3, r, vals)
        r += 1
    add_total_row(ws3, r, df_g, ['VSP', 'NEK', 'ARP', 'Kinase', 'Total_Essential', 'Non_Essential', 'Total_Unique_OGs'])
    autofit_columns(ws3)

    # ===================================================================
    # Sheet 4: Flex All OGs
    # ===================================================================
    ws4 = wb.create_sheet("Flex All OGs")
    ws4.sheet_properties.tabColor = "808080"
    ws4.cell(row=1, column=1, value="All Assemblage-Specific Orthogroups with Classification").font = title_font
    headers = ['Assemblage', 'Orthogroup', 'Total Genes', 'Essential Genes',
               'Dominant Category', 'All Categories', 'Category Counts']
    write_header(ws4, 3, headers)
    r = 4
    for _, row_data in flex_data['results'].iterrows():
        vals = [row_data['Assemblage'], row_data['Orthogroup'], row_data['Total_Genes'],
                row_data['Essential_Genes'], row_data['Dominant_Category'],
                row_data['All_Categories'], row_data['Category_Counts']]
        write_data_row(ws4, r, vals, cat_col=5)
        r += 1
    autofit_columns(ws4)

    # ===================================================================
    # Sheet 5: Diag Category Breakdown
    # ===================================================================
    ws5 = wb.create_sheet("Diag Category Breakdown")
    ws5.sheet_properties.tabColor = "548235"
    ws5.cell(row=1, column=1, value="Diagnostic Markers: Essential Gene Breakdown").font = title_font_green

    headers = ['Assemblage'] + ESSENTIAL_CATEGORIES + ['Non-Essential', 'Total Markers']
    write_header(ws5, 3, headers, fill=header_fill_green)
    r = 4
    df_ds = diag_data['summary']
    for _, row_data in df_ds.iterrows():
        vals = [row_data['Assemblage']] + [row_data.get(cat, 0) for cat in ESSENTIAL_CATEGORIES] + \
               [row_data.get('Non_Essential_OGs', 0), row_data.get('Total_Unique_OGs', 0)]
        write_data_row(ws5, r, vals)
        r += 1
    add_total_row(ws5, r, df_ds, ESSENTIAL_CATEGORIES + ['Non_Essential_OGs', 'Total_Unique_OGs'])
    autofit_columns(ws5)

    # ===================================================================
    # Sheet 6: Diag Grouped Summary
    # ===================================================================
    ws6 = wb.create_sheet("Diag Grouped Summary")
    ws6.sheet_properties.tabColor = "548235"
    ws6.cell(row=1, column=1, value="Diagnostic Markers: Grouped Summary").font = title_font_green
    headers = ['Assemblage', 'VSP', 'NEK', 'ARP', 'Kinase', 'Total Essential', 'Non-Essential', 'Total Markers']
    write_header(ws6, 3, headers, fill=header_fill_green)
    r = 4
    df_dg = diag_data['grouped']
    for _, row_data in df_dg.iterrows():
        vals = [row_data['Assemblage'], row_data['VSP'], row_data['NEK'], row_data['ARP'],
                row_data['Kinase'], row_data['Total_Essential'], row_data['Non_Essential'], row_data['Total_Unique_OGs']]
        write_data_row(ws6, r, vals)
        r += 1
    add_total_row(ws6, r, df_dg, ['VSP', 'NEK', 'ARP', 'Kinase', 'Total_Essential', 'Non_Essential', 'Total_Unique_OGs'])
    autofit_columns(ws6)

    # ===================================================================
    # Sheet 7: Diag Full Detail (with annotations)
    # ===================================================================
    ws7 = wb.create_sheet("Diag Full Detail")
    ws7.sheet_properties.tabColor = "C00000"
    ws7.cell(row=1, column=1, value="Diagnostic Markers: Complete Detail with Annotations & Essential Gene Classification").font = title_font_green

    headers = ['Assemblage', 'Orthogroup', 'Freq %', 'Genomes', 'Gene Count',
               'Essential Genes', 'Dominant Category', 'Category Counts',
               'Primary Annotation', 'Function Category', 'All Domains', 'All InterPro',
               'Annotation Rate %', 'Avg Length']
    write_header(ws7, 3, headers, fill=header_fill_green)

    r = 4
    df_detail = diag_data['detail']
    for _, row_data in df_detail.iterrows():
        genomes_str = f"{row_data['Genomes_Present']}/{row_data['Genomes_Total']}"
        vals = [
            row_data['Assemblage'], row_data['Orthogroup'],
            row_data['Frequency_Percent'], genomes_str,
            row_data['Gene_Count'], row_data['Essential_Genes'],
            row_data['Dominant_Category'], row_data['Category_Counts'],
            row_data['Primary_Annotation'], row_data['Function_Category'],
            row_data['All_Domains'], row_data['All_InterPro'],
            row_data['Annotation_Rate'], row_data['Avg_Length'],
        ]
        write_data_row(ws7, r, vals, cat_col=7, func_col=10)
        r += 1

    autofit_columns(ws7)
    ws7.column_dimensions['K'].width = 50
    ws7.column_dimensions['L'].width = 50

    # ===================================================================
    # Sheet 8+: Per-Assemblage Diagnostic Markers
    # ===================================================================
    for asm in ASSEMBLAGE_ORDER:
        da = df_detail[df_detail['Assemblage'] == asm]
        if da.empty:
            continue

        ws_asm = wb.create_sheet(f"Diag Asm {asm}")
        ws_asm.sheet_properties.tabColor = "548235"

        n_ess = len(da[da['Dominant_Category'] != 'Non-essential'])
        n_total = len(da)
        pct = n_ess / n_total * 100 if n_total > 0 else 0

        ws_asm.cell(row=1, column=1,
                    value=f"Assemblage {asm} Diagnostic Markers: {n_total} total ({n_ess} essential, {pct:.1f}%)").font = title_font_green

        headers = ['Orthogroup', 'Freq %', 'Genomes', 'Gene Count', 'Essential Genes',
                   'Category', 'Primary Annotation', 'Function Category', 'All Domains']
        write_header(ws_asm, 3, headers, fill=header_fill_green)

        cat_order = {c: i for i, c in enumerate(ESSENTIAL_CATEGORIES)}
        cat_order['Non-essential'] = 99
        da_sorted = da.copy()
        da_sorted['_sort'] = da_sorted['Dominant_Category'].map(cat_order).fillna(50)
        da_sorted = da_sorted.sort_values(['_sort', 'Orthogroup'])

        r = 4
        for _, row_data in da_sorted.iterrows():
            genomes_str = f"{row_data['Genomes_Present']}/{row_data['Genomes_Total']}"
            vals = [
                row_data['Orthogroup'], row_data['Frequency_Percent'],
                genomes_str, row_data['Gene_Count'], row_data['Essential_Genes'],
                row_data['Dominant_Category'], row_data['Primary_Annotation'],
                row_data['Function_Category'], row_data['All_Domains'],
            ]
            write_data_row(ws_asm, r, vals, cat_col=6, func_col=8)
            r += 1

        autofit_columns(ws_asm)
        ws_asm.column_dimensions['I'].width = 50

    # Freeze panes
    for ws_name in wb.sheetnames:
        if ws_name == "Overview":
            continue
        wb[ws_name].freeze_panes = "A4"

    wb.save(filepath)
    print(f"    Excel workbook saved: {filepath}")
    print(f"    Sheets: {', '.join(wb.sheetnames)}")


# ===============================================================================
# CONSOLE & REPORT OUTPUT
# ===============================================================================

def print_section(title, df_summary, df_grouped):
    """Print console summary for a dataset."""

    print("\n" + "=" * 80)
    print(f"{title}: ESSENTIAL GENE BREAKDOWN (DOMINANT CATEGORY)")
    print("=" * 80)

    display = df_summary[['Assemblage'] + ESSENTIAL_CATEGORIES + ['Non_Essential_OGs', 'Total_Unique_OGs']].copy()
    display = display.rename(columns={'Non_Essential_OGs': 'Other', 'Total_Unique_OGs': 'Total'})
    display.loc[len(display)] = ['TOTAL'] + [display[c].sum() for c in display.columns[1:]]
    print(display.to_string(index=False))

    print(f"\n{'=' * 80}")
    print(f"GROUPED SUMMARY")
    print(f"{'=' * 80}")
    display2 = df_grouped[['Assemblage', 'VSP', 'NEK', 'ARP', 'Kinase', 'Total_Essential', 'Non_Essential', 'Total_Unique_OGs']].copy()
    display2 = display2.rename(columns={'Total_Essential': 'Essential', 'Non_Essential': 'Other', 'Total_Unique_OGs': 'Total'})
    display2.loc[len(display2)] = ['TOTAL'] + [display2[c].sum() for c in display2.columns[1:]]
    print(display2.to_string(index=False))

    print(f"\n{'=' * 80}")
    print(f"PERCENTAGE ESSENTIAL")
    print(f"{'=' * 80}")
    for _, row in df_grouped.iterrows():
        total = row['Total_Unique_OGs']
        ess = row['Total_Essential']
        pct = ess / total * 100 if total > 0 else 0
        print(f"  Assemblage {row['Assemblage']}: {ess}/{total} ({pct:.1f}%) essential")


def write_report(filepath, flex_data, diag_data, diag_detail):
    """Write comprehensive text report."""

    with open(filepath, 'w') as f:
        f.write("=" * 80 + "\n")
        f.write("ESSENTIAL GENES IN ASSEMBLAGE-SPECIFIC OGs & DIAGNOSTIC MARKERS\n")
        f.write("=" * 80 + "\n\n")

        # Flexible Unique OGs
        f.write("PART 1: ASSEMBLAGE-SPECIFIC (FLEXIBLE UNIQUE) ORTHOGROUPS\n")
        f.write("=" * 80 + "\n\n")

        df_s = flex_data['summary']
        display = df_s[['Assemblage'] + ESSENTIAL_CATEGORIES + ['Non_Essential_OGs', 'Total_Unique_OGs']].copy()
        display = display.rename(columns={'Non_Essential_OGs': 'Other', 'Total_Unique_OGs': 'Total'})
        display.loc[len(display)] = ['TOTAL'] + [display[c].sum() for c in display.columns[1:]]
        f.write("Category Breakdown:\n")
        f.write(display.to_string(index=False))

        df_g = flex_data['grouped']
        display2 = df_g[['Assemblage', 'VSP', 'NEK', 'ARP', 'Kinase', 'Total_Essential', 'Non_Essential', 'Total_Unique_OGs']].copy()
        display2 = display2.rename(columns={'Total_Essential': 'Essential', 'Non_Essential': 'Other', 'Total_Unique_OGs': 'Total'})
        display2.loc[len(display2)] = ['TOTAL'] + [display2[c].sum() for c in display2.columns[1:]]
        f.write("\n\nGrouped Summary:\n")
        f.write(display2.to_string(index=False))

        # Diagnostic Markers
        f.write("\n\n" + "=" * 80 + "\n")
        f.write("PART 2: EXCELLENT DIAGNOSTIC MARKERS\n")
        f.write("=" * 80 + "\n\n")

        df_ds = diag_data['summary']
        display3 = df_ds[['Assemblage'] + ESSENTIAL_CATEGORIES + ['Non_Essential_OGs', 'Total_Unique_OGs']].copy()
        display3 = display3.rename(columns={'Non_Essential_OGs': 'Other', 'Total_Unique_OGs': 'Total'})
        display3.loc[len(display3)] = ['TOTAL'] + [display3[c].sum() for c in display3.columns[1:]]
        f.write("Category Breakdown:\n")
        f.write(display3.to_string(index=False))

        df_dg = diag_data['grouped']
        display4 = df_dg[['Assemblage', 'VSP', 'NEK', 'ARP', 'Kinase', 'Total_Essential', 'Non_Essential', 'Total_Unique_OGs']].copy()
        display4 = display4.rename(columns={'Total_Essential': 'Essential', 'Non_Essential': 'Other', 'Total_Unique_OGs': 'Total'})
        display4.loc[len(display4)] = ['TOTAL'] + [display4[c].sum() for c in display4.columns[1:]]
        f.write("\n\nGrouped Summary:\n")
        f.write(display4.to_string(index=False))

        # Detailed diagnostic markers
        f.write("\n\n" + "=" * 80 + "\n")
        f.write("DIAGNOSTIC MARKER DETAIL (WITH ANNOTATIONS)\n")
        f.write("=" * 80 + "\n\n")

        for asm in ASSEMBLAGE_ORDER:
            da = diag_detail[diag_detail['Assemblage'] == asm]
            if da.empty:
                continue
            n_ess = len(da[da['Dominant_Category'] != 'Non-essential'])
            f.write(f"\nAssemblage {asm} ({len(da)} markers, {n_ess} essential):\n")
            f.write(f"  {'OG':<13} {'Category':<18} {'Annotation':<35} {'Function':<20} {'Freq%':>6} {'Genes':>6}\n")
            f.write(f"  {'---'*4:<13} {'---'*6:<18} {'---'*11:<35} {'---'*6:<20} {'---'*2:>6} {'---'*2:>6}\n")
            for _, r in da.iterrows():
                ann = str(r['Primary_Annotation'])[:33]
                func = str(r['Function_Category'])[:18]
                f.write(f"  {r['Orthogroup']:<13} {r['Dominant_Category']:<18} {ann:<35} {func:<20} {r['Frequency_Percent']:>6.1f} {r['Gene_Count']:>6}\n")

    print(f"    Report: {filepath}")


# ===============================================================================
# MAIN
# ===============================================================================

def main():
    args = parse_args()

    print("=" * 80)
    print("ESSENTIAL GENES IN ASSEMBLAGE-SPECIFIC OGs & DIAGNOSTIC MARKERS")
    print("=" * 80)

    os.makedirs(args.output, exist_ok=True)

    # Load data
    flexible = load_flexible_unique(args.flexible)
    marker_ogs, annotations = load_diagnostic_markers(args.diagnostic, args.diagnostic_annot)
    gene_to_cat = load_classifications(args.classifications)
    gene_index = load_proteome_index(args.proteome)

    # Cross-reference: Flexible Unique OGs
    df_flex_results = cross_reference(flexible, gene_to_cat, label="assemblage-specific OGs")
    df_flex_summary, df_flex_any, df_flex_grouped = make_summary_tables(df_flex_results)

    flex_essential = df_flex_results[df_flex_results['Dominant_Category'] != 'Non-essential'].copy()
    flex_essential = flex_essential[['Assemblage', 'Orthogroup', 'Total_Genes', 'Essential_Genes',
                                     'Dominant_Category', 'All_Categories', 'Category_Counts']].copy()

    flex_data = {
        'summary': df_flex_summary, 'any': df_flex_any, 'grouped': df_flex_grouped,
        'results': df_flex_results, 'essential_only': flex_essential,
    }

    # Cross-reference: Diagnostic Markers
    df_diag_results = cross_reference(marker_ogs, gene_to_cat, label="diagnostic markers")
    df_diag_summary, df_diag_any, df_diag_grouped = make_summary_tables(df_diag_results)
    df_diag_detail = build_diagnostic_detail(df_diag_results, marker_ogs, annotations)

    diag_essential = df_diag_results[df_diag_results['Dominant_Category'] != 'Non-essential'].copy()
    diag_essential = diag_essential[['Assemblage', 'Orthogroup', 'Total_Genes', 'Essential_Genes',
                                     'Dominant_Category', 'All_Categories', 'Category_Counts']].copy()

    diag_data = {
        'summary': df_diag_summary, 'any': df_diag_any, 'grouped': df_diag_grouped,
        'results': df_diag_results, 'essential_only': diag_essential, 'detail': df_diag_detail,
    }

    # Console Output
    print_section("ASSEMBLAGE-SPECIFIC OGs", df_flex_summary, df_flex_grouped)
    print_section("DIAGNOSTIC MARKERS", df_diag_summary, df_diag_grouped)

    # Save Files
    print(f"\n[5] Saving output files to {args.output}/...")

    # CSVs - Flexible
    df_flex_results.to_csv(os.path.join(args.output, "unique_OGs_essential_crossref_detailed.csv"), index=False)
    df_flex_summary.to_csv(os.path.join(args.output, "unique_OGs_essential_summary.csv"), index=False)
    df_flex_grouped.to_csv(os.path.join(args.output, "unique_OGs_essential_grouped.csv"), index=False)
    flex_essential.to_csv(os.path.join(args.output, "unique_OGs_essential_only.csv"), index=False)

    # CSVs - Diagnostic
    df_diag_results.to_csv(os.path.join(args.output, "diagnostic_markers_essential_crossref.csv"), index=False)
    df_diag_summary.to_csv(os.path.join(args.output, "diagnostic_markers_essential_summary.csv"), index=False)
    df_diag_grouped.to_csv(os.path.join(args.output, "diagnostic_markers_essential_grouped.csv"), index=False)
    df_diag_detail.to_csv(os.path.join(args.output, "diagnostic_markers_essential_detail.csv"), index=False)

    # Excel
    xlsx_path = os.path.join(args.output, "essential_crossref_results.xlsx")
    write_excel(xlsx_path, flex_data, diag_data)

    # Text report
    rpt = os.path.join(args.output, "ESSENTIAL_CROSSREF_REPORT.txt")
    write_report(rpt, flex_data, diag_data, df_diag_detail)

    # FASTA extraction for diagnostic markers
    df_fasta_summary = extract_diagnostic_marker_fastas(
        marker_ogs, gene_index, gene_to_cat, annotations, args.output
    )

    print(f"\n{'=' * 80}")
    print(f"All output: {args.output}/")
    print(f"  diagnostic_marker_fastas/")
    print(f"    Assemblage{{A-E}}/       Per-OG .faa files")
    print(f"    Assemblage{{A-E}}_all_markers.faa  Combined per assemblage")
    print(f"    All_diagnostic_markers.faa         All assemblages combined")
    print(f"    extraction_summary.tsv             Extraction stats")
    print(f"{'=' * 80}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
compare_genes_homology.py

Comprehensively compare genes across multiple tables (Excel/CSV/TSV) and
compute sequence-based homology (not just name similarity). Produces a
comparative Excel workbook summarizing:
  - Per-genome counts
  - Homologous groups (orthogroup-like clusters)
  - Pairwise overlaps & Jaccard similarity
  - Presence/absence matrix
  - Detailed pairwise matches

Usage
-----
python3 compare_genes_homology.py \
  --in_dir "/mnt/c/Users/ptemi/OneDrive/Desktop/Revision_Kdesi" \
  --out "/mnt/c/Users/ptemi/OneDrive/Desktop/Revision_Kdesi/comparative_gene_homology.xlsx" \
  --id 0.35 --cov 0.35

Notes
-----
- Supports .xls, .xlsx, .csv, .tsv.
- For .xls you need xlrd<2.0 (e.g., xlrd==1.2.0). Install with:
    pip install "xlrd<2"
- Requires pandas. For sequence homology, Biopython is recommended:
    pip install biopython
- If Biopython is not available, a fallback approximate similarity is used.

Homology definition (defaults; configurable via flags):
- Identity >= --id (e.g., 0.35 means 35% identical residues)
- Coverage >= --cov (min(aligned_len/len(seqA), aligned_len/len(seqB))) >= --cov
  Coverage is based on the alignment length from the aligner/fallback.
"""

import argparse, os, sys, re, math, glob, itertools, statistics
from pathlib import Path
import pandas as pd
import numpy as np

# ---------- Optional Biopython alignment ----------
try:
    from Bio import pairwise2
    _BIOPAIRED = True
except Exception:
    _BIOPAIRED = False

# ---------- Sequence utilities ----------
_AA_ALPHABET = set("ABCDEFGHIKLMNPQRSTVWYXZ*")  # permissive
_DNA_ALPHABET = set("ACGTUNWSMKRYBDHV-")

def is_aa(seq: str) -> bool:
    s = set([c.upper() for c in seq if c.strip()])
    aa_count = len(s & _AA_ALPHABET)
    nt_count = len(s & _DNA_ALPHABET)
    return aa_count >= nt_count

def clean_seq(x):
    if not isinstance(x, str):
        return None
    s = x.strip().replace(" ", "").replace("\n", "")
    return s if s else None

def simple_identity(a: str, b: str):
    """Fallback similarity if Biopython not installed:
    Performs a naive global-like comparison by padding the shorter
    and computing direct identity over min length."""
    if not a or not b:
        return 0.0, 0
    la, lb = len(a), len(b)
    n = min(la, lb)
    if n == 0:
        return 0.0, 0
    # naive: compare first n residues
    matches = sum(1 for i in range(n) if a[i] == b[i])
    return matches / n, n

def align_identity_coverage(a: str, b: str):
    """Return (pid, coverage, aligned_len).
    pid in [0..1], coverage in [0..1].
    """
    a = clean_seq(a) or ""
    b = clean_seq(b) or ""
    if not a or not b:
        return 0.0, 0.0, 0

    if _BIOPAIRED:
        # Global alignment with typical protein-friendly scores:
        # match=2, mismatch=-1, gap open=-10, gap extend=-0.5
        # works for AA and NT roughly.
        aligns = pairwise2.align.globalms(a, b, 2, -1, -10, -0.5, one_alignment_only=True)
        if not aligns:
            return 0.0, 0.0, 0
        aln_a, aln_b, score, start, end = aligns[0]
        aligned_len = sum(1 for x, y in zip(aln_a, aln_b) if x != '-' and y != '-')
        matches = sum(1 for x, y in zip(aln_a, aln_b) if x == y and x != '-' and y != '-')
        pid = matches / aligned_len if aligned_len > 0 else 0.0
        cov = aligned_len / min(len(a), len(b)) if min(len(a), len(b)) > 0 else 0.0
        return pid, cov, aligned_len
    else:
        pid, aligned_len = simple_identity(a, b)
        cov = aligned_len / min(len(a), len(b)) if min(len(a), len(b)) > 0 else 0.0
        return pid, cov, aligned_len

# ---------- Column detection ----------
CAND_ID = ['gene', 'gene_id', 'locus_tag', 'locus', 'protein_id', 'id', 'feature_id', 'query']
CAND_NAME = ['product', 'annotation', 'function', 'gene_name', 'name', 'protein', 'note', 'description']
CAND_AA = ['aa', 'aa_seq', 'aa_sequence', 'protein_seq', 'protein_sequence', 'translation', 'pep']
CAND_NT = ['nt', 'nt_seq', 'nt_sequence', 'cds', 'dna', 'sequence']

def find_col(cols, candidates):
    cols_lower = {c.lower(): c for c in cols}
    for key in candidates:
        for c in cols:
            if c.lower() == key:
                return cols_lower[key]
        for c in cols:
            if key in c.lower():
                return c
    return None

def load_table(path: Path):
    # Decide reader based on suffix
    suf = path.suffix.lower()
    engine = None
    if suf == ".xls":
        # Needs xlrd<2
        try:
            df = pd.read_excel(path, engine="xlrd")
        except Exception:
            # try default (in case)
            df = pd.read_excel(path)
    elif suf == ".xlsx":
        df = pd.read_excel(path)
    elif suf == ".csv":
        df = pd.read_csv(path)
    elif suf == ".tsv":
        df = pd.read_csv(path, sep="\t")
    else:
        # last resort: try Excel then CSV
        try:
            df = pd.read_excel(path)
        except Exception:
            df = pd.read_csv(path)
    # Normalize columns: strip
    df.columns = [str(c).strip() for c in df.columns]
    return df

def extract_records(df: pd.DataFrame, genome_name: str):
    id_col = find_col(df.columns, CAND_ID) or "ID"
    name_col = find_col(df.columns, CAND_NAME) or "Product"
    aa_col = find_col(df.columns, CAND_AA)
    nt_col = find_col(df.columns, CAND_NT)

    # Ensure columns exist
    if id_col not in df.columns:
        df[id_col] = [f"{genome_name}_row{i+1}" for i in range(len(df))]
    if name_col not in df.columns:
        df[name_col] = ""

    # Build standardized records
    records = []
    for _, row in df.iterrows():
        rid = str(row.get(id_col, "")).strip()
        rname = str(row.get(name_col, "")).strip()
        aa = row.get(aa_col) if aa_col else None
        nt = row.get(nt_col) if nt_col else None
        aa = clean_seq(str(aa)) if aa is not None and not (isinstance(aa, float) and np.isnan(aa)) else None
        nt = clean_seq(str(nt)) if nt is not None and not (isinstance(nt, float) and np.isnan(nt)) else None

        seq = None
        seq_type = None
        if aa and len(aa) >= 10:
            seq = aa
            seq_type = "AA"
        elif nt and len(nt) >= 30:
            seq = nt
            seq_type = "NT"
        # else: no usable sequence

        records.append({
            "genome": genome_name,
            "gene_id": rid if rid else f"{genome_name}_unknown",
            "product": rname,
            "sequence": seq,
            "seq_type": seq_type
        })
    return pd.DataFrame(records)

# ---------- Clustering via Union-Find ----------
class DSU:
    def __init__(self, n):
        self.p = list(range(n))
        self.r = [0]*n
    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x
    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.r[ra] < self.r[rb]:
            self.p[ra] = rb
        elif self.r[ra] > self.r[rb]:
            self.p[rb] = ra
        else:
            self.p[rb] = ra
            self.r[ra] += 1

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in_dir", required=True, help="Directory containing .xls/.xlsx/.csv/.tsv files")
    ap.add_argument("--out", required=True, help="Output Excel workbook path")
    ap.add_argument("--id", type=float, default=0.35, help="Minimum identity threshold (e.g., 0.35)")
    ap.add_argument("--cov", type=float, default=0.35, help="Minimum coverage threshold (e.g., 0.35)")
    ap.add_argument("--max_pairs", type=int, default=0, help="Optional cap on pairwise comparisons (0=all)")
    args = ap.parse_args()

    in_dir = Path(args.in_dir)
    files = sorted([p for p in in_dir.iterdir() if p.suffix.lower() in (".xls",".xlsx",".csv",".tsv")])
    if not files:
        print(f"[ERROR] No input tables found in {in_dir}")
        sys.exit(1)

    all_records = []
    for f in files:
        try:
            df = load_table(f)
        except Exception as e:
            print(f"[WARN] Failed to load {f.name}: {e}")
            continue
        genome_name = f.stem
        recs = extract_records(df, genome_name)
        all_records.append(recs)

    if not all_records:
        print("[ERROR] No records loaded. Check file formats and dependencies (xlrd for .xls).")
        sys.exit(2)

    records = pd.concat(all_records, ignore_index=True)
    # Keep only rows with a sequence for homology; keep metadata for later
    seq_df = records.dropna(subset=["sequence"]).reset_index(drop=True)

    N = len(seq_df)
    if N == 0:
        print("[ERROR] No sequences found in the provided files.")
        sys.exit(3)

    # Pre-compute lengths
    seq_df["seq_len"] = seq_df["sequence"].str.len()
    seq_df["is_aa"] = seq_df["sequence"].apply(is_aa)

    # Pairwise comparisons
    pairs = []
    idxs = list(range(N))
    total_pairs = N*(N-1)//2
    cap = args.max_pairs if args.max_pairs and args.max_pairs > 0 else total_pairs
    c = 0

    # Pre-index by genome to avoid same-gene self-pairs
    for i in range(N):
        gi = seq_df.at[i, "genome"]
        si = seq_df.at[i, "sequence"]
        for j in range(i+1, N):
            gj = seq_df.at[j, "genome"]
            if gi == gj:
                continue  # skip within-genome homology for clustering across genomes
            sj = seq_df.at[j, "sequence"]
            pid, cov, alen = align_identity_coverage(si, sj)
            hit = (pid >= args.id) and (cov >= args.cov)
            if hit:
                pairs.append({
                    "i": i, "j": j,
                    "genome_i": gi, "gene_i": seq_df.at[i, "gene_id"],
                    "genome_j": gj, "gene_j": seq_df.at[j, "gene_id"],
                    "pid": pid, "cov": cov, "aligned_len": alen,
                    "len_i": len(si), "len_j": len(sj),
                    "product_i": seq_df.at[i, "product"], "product_j": seq_df.at[j, "product"]
                })
            c += 1
            if c >= cap:
                break
        if c >= cap:
            break

    pair_df = pd.DataFrame(pairs)
    # Build clusters via DSU (across all sequences, union only homolog pairs)
    dsu = DSU(N)
    for row in pairs:
        dsu.union(row["i"], row["j"])
    groups = {}
    for i in range(N):
        r = dsu.find(i)
        groups.setdefault(r, []).append(i)

    # Create group table
    group_rows = []
    for gid, members in enumerate(groups.values(), start=1):
        genomes = sorted(set(seq_df.loc[members, "genome"]))
        products = [seq_df.at[m, "product"] for m in members if isinstance(seq_df.at[m, "product"], str) and seq_df.at[m, "product"]]
        consensus = ""
        if products:
            # naive consensus: most common non-empty product description
            consensus = pd.Series(products).value_counts().index[0]
        lengths = [seq_df.at[m, "seq_len"] for m in members]
        rep_idx = members[np.argmax(lengths)]
        group_rows.append({
            "group_id": f"G{gid:05d}",
            "n_members": len(members),
            "genomes": ";".join(genomes),
            "member_ids": ";".join(f"{seq_df.at[m, 'genome']}::{seq_df.at[m, 'gene_id']}" for m in members),
            "consensus_product": consensus,
            "rep_genome": seq_df.at[rep_idx, "genome"],
            "rep_gene_id": seq_df.at[rep_idx, "gene_id"],
            "rep_length": seq_df.at[rep_idx, "seq_len"]
        })
    groups_df = pd.DataFrame(group_rows).sort_values(["n_members","group_id"], ascending=[False, True])

    # Presence/absence matrix
    genomes = sorted(records["genome"].unique())
    group_to_genomes = groups_df[["group_id","genomes"]].copy()
    group_to_genomes["genome_set"] = group_to_genomes["genomes"].apply(lambda s: set(s.split(";")) if isinstance(s,str) and s else set())
    presence = []
    for _, row in group_to_genomes.iterrows():
        pres = {"group_id": row["group_id"]}
        for g in genomes:
            pres[g] = 1 if g in row["genome_set"] else 0
        presence.append(pres)
    presence_df = pd.DataFrame(presence)
    presence_df = presence_df[["group_id"] + genomes]

    # Pairwise stats
    # Overlap = number of groups that contain both genomes
    pair_stats = []
    for a, b in itertools.combinations(genomes, 2):
        both = presence_df[(presence_df[a] == 1) & (presence_df[b] == 1)].shape[0]
        only_a = presence_df[(presence_df[a] == 1) & (presence_df[b] == 0)].shape[0]
        only_b = presence_df[(presence_df[a] == 0) & (presence_df[b] == 1)].shape[0]
        union = both + only_a + only_b
        jacc = both / union if union > 0 else 0.0
        pair_stats.append({"genome_a": a, "genome_b": b, "shared_groups": both, "union_groups": union, "jaccard": jacc})
    pair_stats_df = pd.DataFrame(pair_stats).sort_values(["jaccard"], ascending=False)

    # Summary
    totals = records.groupby("genome").size().rename("total_rows")
    with_seq = records.dropna(subset=["sequence"]).groupby("genome").size().rename("with_sequence")
    unique_groups_per_genome = {g: presence_df[presence_df[g] == 1].shape[0] for g in genomes}
    core_groups = presence_df[[g for g in genomes]].sum(axis=1).eq(len(genomes)).sum()
    summary_df = pd.DataFrame({
        "genome": genomes,
        "total_rows": [int(totals.get(g, 0)) for g in genomes],
        "with_sequence": [int(with_seq.get(g, 0)) for g in genomes],
        "groups_present": [unique_groups_per_genome[g] for g in genomes],
    })
    summary_footer = pd.DataFrame([{"metric": "core_groups_across_all_genomes", "value": int(core_groups)}])

    # Write Excel
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(out_path, engine="xlsxwriter") as xw:
        summary_df.to_excel(xw, index=False, sheet_name="Summary")
        # Footer on separate sheet for clarity
        summary_footer.to_excel(xw, index=False, sheet_name="Core_Summary")
        groups_df.to_excel(xw, index=False, sheet_name="Homologous_Groups")
        presence_df.to_excel(xw, index=False, sheet_name="Presence_Absence")
        pair_stats_df.to_excel(xw, index=False, sheet_name="Pairwise_Stats")
        if not pair_df.empty:
            pair_df.to_excel(xw, index=False, sheet_name="Pairwise_Matches")

    print(f"[DONE] Wrote comparative workbook: {out_path}")

if __name__ == "__main__":
    main()

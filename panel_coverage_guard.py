#!/usr/bin/env python3
"""
panel_coverage_guard.py - Open Clinical Oncology Panel-Coverage & Silent CNA Zero-Fill Verifier
License: Apache-2.0
Author:  Supercell Research (https://supercell.im/benchmark | DOI: 10.7303/syn79158428)

Problem solved:
  Targeted cancer sequencing matrices distributed in cBioPortal / AACR Project GENIE format
  (data_CNA.txt) frequently encode genes that were NOT assayed on a patient's sequencing panel
  as '0' (indistinguishable from a measured diploid/wild-type call). Downstream survival models,
  biomarker prevalence estimates, and clinical AI benchmarks that treat all '0' cells as measured
  wild-type silently contaminate diploid control arms with unassayed tumours and introduce
  sequencing-era and institution collider bias.

What this tool does (zero external dependencies; Python 3.9+ stdlib only):
  1. Parses data_clinical_sample.txt (SAMPLE_ID -> SEQ_ASSAY_ID), all data_gene_panel_*.txt
     assay manifests, and data_CNA.txt (plus optional genomic_information.txt coding territory).
  2. Classifies every (gene, assay) pair using BOTH declared panel membership AND empirical
     CNA calling support (whether the assay ever emits a non-zero CNA value for that gene).
  3. Separates every cell in data_CNA.txt into:
       - ASSAYED_ALTERED (non-zero on an assayed panel)
       - MEASURED_DIPLOID_ZERO (0 on an assayed panel)
       - SILENT_ZERO_FILL (0 on an unassayed panel -> masked to NA in cleaned output)
       - EXPLICIT_NA (NA / missing sample)
  4. Writes a strictly aggregate-only JSON audit report (zero patient or sample IDs) and
     optionally writes a cleaned, panel-verified data_CNA_verified.txt with silent zero-fills
     replaced by NA.

Usage:
  python3 panel_coverage_guard.py /path/to/study_dir \
      --genes MTAP,CDKN2A,ERBB2,FGFR3,BRCA1,PTEN,RB1 \
      --audit-json coverage_audit.json \
      --out-mask data_CNA_verified.txt

  python3 panel_coverage_guard.py --self-test
"""

from __future__ import annotations

import argparse
import collections
import datetime
import glob
import json
import os
import sys
import tempfile
from typing import Dict, Iterable, List, Optional, Set, Tuple

ZERO_TOKENS = frozenset({"0", "0.0", "-0", "-0.0"})
NA_TOKENS = frozenset({"", "NA", "NaN", "nan", "NULL", "null", "."})


def read_tsv_rows(path: str) -> Iterable[Dict[str, str]]:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        header: Optional[List[str]] = None
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            if header is None:
                header = parts
                continue
            yield dict(zip(header, parts))


def load_panel_gene_lists(study_dir: str) -> Dict[str, Set[str]]:
    """Load declared gene lists from all data_gene_panel_<ASSAY>.txt files."""
    panels: Dict[str, Set[str]] = {}
    for fp in sorted(glob.glob(os.path.join(study_dir, "data_gene_panel_*.txt"))):
        base = os.path.basename(fp)
        assay = base[len("data_gene_panel_") : -len(".txt")]
        genes: Set[str] = set()
        with open(fp, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("gene_list:"):
                    raw = line.split(":", 1)[1].strip()
                    for tok in raw.replace(",", "\t").split():
                        tok = tok.strip().upper()
                        if tok:
                            genes.add(tok)
        panels[assay] = genes
    return panels


def load_sample_assays(study_dir: str) -> Dict[str, str]:
    """Map SAMPLE_ID -> SEQ_ASSAY_ID from data_clinical_sample.txt."""
    fp = os.path.join(study_dir, "data_clinical_sample.txt")
    if not os.path.exists(fp):
        raise FileNotFoundError(f"Missing required file: {fp}")
    sample_assay: Dict[str, str] = {}
    for row in read_tsv_rows(fp):
        sid = (row.get("SAMPLE_ID") or "").strip()
        assay = (row.get("SEQ_ASSAY_ID") or "").strip()
        if sid:
            sample_assay[sid] = assay
    return sample_assay


def compute_panel_territories_mb(study_dir: str) -> Dict[str, float]:
    """Compute non-overlapping exonic coding territory (Mb) per SEQ_ASSAY_ID if genomic_information.txt exists."""
    gi_path = os.path.join(study_dir, "genomic_information.txt")
    if not os.path.exists(gi_path):
        return {}
    spans: Dict[str, Dict[str, List[Tuple[int, int]]]] = collections.defaultdict(
        lambda: collections.defaultdict(list)
    )
    for row in read_tsv_rows(gi_path):
        panel = (row.get("SEQ_ASSAY_ID") or "").strip()
        if not panel:
            continue
        ftype = (row.get("Feature_Type") or "").strip().lower()
        if ftype not in ("exon", ""):
            continue
        if (row.get("includeInPanel") or "TRUE").strip().upper() == "FALSE":
            continue
        try:
            chrom = (row.get("Chromosome") or "").strip()
            start = int(float(row["Start_Position"]))
            end = int(float(row["End_Position"]))
            if chrom and end >= start:
                spans[panel][chrom].append((start, end))
        except (KeyError, ValueError):
            continue
    territories: Dict[str, float] = {}
    for panel, chrom_map in spans.items():
        bp = 0
        for intervals in chrom_map.values():
            intervals.sort()
            cs = ce = None
            for s, e in intervals:
                if cs is None:
                    cs, ce = s, e
                elif s <= ce + 1:
                    ce = max(ce, e)
                else:
                    bp += ce - cs + 1
                    cs, ce = s, e
            if cs is not None and ce is not None:
                bp += ce - cs + 1
        territories[panel] = round(bp / 1e6, 4)
    return territories


def audit_and_mask_study(
    study_dir: str,
    genes_filter: Optional[Set[str]] = None,
    require_empirical_support: bool = False,
    out_mask_path: Optional[str] = None,
    min_tmb_territory_mb: float = 0.8,
) -> Dict[str, object]:
    """
    Two-pass streaming audit (and optional NA-masking) of data_CNA.txt against official panel files.
    Returns strictly aggregate-only summary dictionary (zero sample or patient IDs).
    """
    cna_path = os.path.join(study_dir, "data_CNA.txt")
    if not os.path.exists(cna_path):
        raise FileNotFoundError(f"Missing required file: {cna_path}")

    panels = load_panel_gene_lists(study_dir)
    sample_assay = load_sample_assays(study_dir)
    territories = compute_panel_territories_mb(study_dir)

    # Pass 1: discover empirical non-zero CNA support per (assay, gene) and samples present in data_CNA.txt
    emp_nonzero: Dict[str, Set[str]] = collections.defaultdict(set)
    assay_sample_counts: Dict[str, int] = collections.Counter()
    cna_sample_ids: List[str] = []
    col_assays: List[str] = []

    with open(cna_path, "r", encoding="utf-8", errors="replace") as fh:
        header_line = fh.readline().rstrip("\r\n")
        header = header_line.split("\t")
        if len(header) < 2:
            raise ValueError("data_CNA.txt header has fewer than 2 columns")
        cna_sample_ids = header[1:]
        col_assays = [sample_assay.get(sid, "") for sid in cna_sample_ids]
        for a in col_assays:
            assay_sample_counts[a] += 1

        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            gene = parts[0].strip().upper()
            if genes_filter is not None and gene not in genes_filter:
                continue
            vals = parts[1:]
            for idx, v in enumerate(vals):
                if idx >= len(col_assays):
                    break
                if v not in ZERO_TOKENS and v not in NA_TOKENS:
                    emp_nonzero[col_assays[idx]].add(gene)

    cna_sample_set = set(cna_sample_ids)
    total_clinical_samples = len(sample_assay)
    cna_absent_samples = sum(1 for sid in sample_assay if sid not in cna_sample_set)
    tmb_undoc_samples = (
        sum(1 for a in sample_assay.values() if territories.get(a, 0.0) < min_tmb_territory_mb)
        if territories
        else None
    )

    def is_assayed(gene: str, assay: str) -> bool:
        if not assay:
            return False
        declared = gene in panels.get(assay, set())
        if not declared:
            return False
        if require_empirical_support:
            return gene in emp_nonzero.get(assay, set())
        return True

    # Pass 2: count exact categories per gene (and optionally stream cleaned data_CNA_verified.txt)
    by_gene: Dict[str, Dict[str, int]] = {}
    out_fh = open(out_mask_path, "w", encoding="utf-8") if out_mask_path else None
    try:
        with open(cna_path, "r", encoding="utf-8", errors="replace") as fh:
            hdr_line = fh.readline()
            if out_fh:
                out_fh.write(hdr_line)
            for line in fh:
                if not line.strip():
                    continue
                parts = line.rstrip("\r\n").split("\t")
                gene_raw = parts[0].strip()
                gene = gene_raw.upper()
                in_scope = genes_filter is None or gene in genes_filter
                vals = parts[1:]

                if in_scope:
                    rec = by_gene.setdefault(
                        gene,
                        {
                            "assayedAltered": 0,
                            "assayedHomdel": 0,
                            "assayedAmp": 0,
                            "measuredDiploidZero": 0,
                            "silentZeroFill": 0,
                            "explicitNa": 0,
                            "unassayedNonZero": 0,
                        },
                    )
                    new_vals = list(vals) if out_fh else None
                    for idx, v in enumerate(vals):
                        if idx >= len(col_assays):
                            break
                        assay = col_assays[idx]
                        assayed = is_assayed(gene, assay)
                        if v in NA_TOKENS:
                            rec["explicitNa"] += 1
                        elif v in ZERO_TOKENS:
                            if assayed:
                                rec["measuredDiploidZero"] += 1
                            else:
                                rec["silentZeroFill"] += 1
                                if new_vals is not None:
                                    new_vals[idx] = "NA"
                        else:
                            if assayed:
                                rec["assayedAltered"] += 1
                                try:
                                    fv = float(v)
                                    if fv <= -2.0:
                                        rec["assayedHomdel"] += 1
                                    elif fv >= 2.0:
                                        rec["assayedAmp"] += 1
                                except ValueError:
                                    pass
                            else:
                                rec["unassayedNonZero"] += 1
                    if out_fh and new_vals is not None:
                        out_fh.write(gene_raw + "\t" + "\t".join(new_vals) + "\n")
                elif out_fh:
                    out_fh.write(line)
    finally:
        if out_fh:
            out_fh.close()

    enriched_genes = {}
    for g, rec in sorted(by_gene.items()):
        total_zeros = rec["measuredDiploidZero"] + rec["silentZeroFill"]
        false_zero_pct = round(100.0 * rec["silentZeroFill"] / total_zeros, 2) if total_zeros > 0 else 0.0
        naive_denom = rec["assayedAltered"] + total_zeros
        ver_denom = rec["assayedAltered"] + rec["measuredDiploidZero"]
        naive_prev_pct = round(100.0 * rec["assayedAltered"] / naive_denom, 2) if naive_denom > 0 else 0.0
        ver_prev_pct = round(100.0 * rec["assayedAltered"] / ver_denom, 2) if ver_denom > 0 else 0.0
        wt_inflation_pct = (
            round(100.0 * rec["silentZeroFill"] / rec["measuredDiploidZero"], 2)
            if rec["measuredDiploidZero"] > 0
            else None
        )
        enriched_genes[g] = {
            **rec,
            "falseZeroShareOfAllZerosPct": false_zero_pct,
            "wtControlInflationPct": wt_inflation_pct,
            "naiveAlterationPrevalencePct": naive_prev_pct,
            "verifiedAlterationPrevalencePct": ver_prev_pct,
        }

    return {
        "schemaVersion": "panel-coverage-guard/1.0",
        "license": "Apache-2.0",
        "generatedAt": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "requireEmpiricalSupport": require_empirical_support,
        "totalClinicalSamples": total_clinical_samples,
        "cnaMatrixSamples": len(cna_sample_ids),
        "cnaMatrixAbsentSamples": cna_absent_samples,
        "panelsDiscovered": len(panels),
        "tmbUndocumentedSmallPanelSamples": tmb_undoc_samples,
        "panelTerritoriesMb": territories if territories else None,
        "byGene": enriched_genes,
    }


def run_self_test() -> None:
    """Synthetic self-test verifying silent zero-fill detection and NA masking (zero real patient data)."""
    with tempfile.TemporaryDirectory() as td:
        with open(os.path.join(td, "data_clinical_sample.txt"), "w") as f:
            f.write("SAMPLE_ID\tSEQ_ASSAY_ID\nS1\tPANEL_LARGE\nS2\tPANEL_LARGE\nS3\tPANEL_SMALL\nS4\tPANEL_SMALL\n")
        with open(os.path.join(td, "data_gene_panel_PANEL_LARGE.txt"), "w") as f:
            f.write("stable_id: PANEL_LARGE\ngene_list:\tMTAP\tCDKN2A\n")
        with open(os.path.join(td, "data_gene_panel_PANEL_SMALL.txt"), "w") as f:
            f.write("stable_id: PANEL_SMALL\ngene_list:\tCDKN2A\n")
        with open(os.path.join(td, "data_CNA.txt"), "w") as f:
            f.write("Hugo_Symbol\tS1\tS2\tS3\tS4\n")
            f.write("MTAP\t-2\t0\t0\t0\n")
            f.write("CDKN2A\t-2\t0\t-2\t0\n")

        out_mask = os.path.join(td, "data_CNA_verified.txt")
        report = audit_and_mask_study(td, out_mask_path=out_mask)
        mtap = report["byGene"]["MTAP"]
        cdkn2a = report["byGene"]["CDKN2A"]
        assert mtap["assayedHomdel"] == 1
        assert mtap["measuredDiploidZero"] == 1
        assert mtap["silentZeroFill"] == 2
        assert abs(mtap["falseZeroShareOfAllZerosPct"] - 66.67) < 0.05
        assert cdkn2a["assayedHomdel"] == 2
        assert cdkn2a["measuredDiploidZero"] == 2
        assert cdkn2a["silentZeroFill"] == 0

        lines = open(out_mask).read().strip().splitlines()
        assert lines[1] == "MTAP\t-2\t0\tNA\tNA", f"Unexpected masked MTAP row: {lines[1]}"
        assert lines[2] == "CDKN2A\t-2\t0\t-2\t0", f"Unexpected masked CDKN2A row: {lines[2]}"
    print("SELF-TEST PASS: silent zero-fill detection and NA masking verified cleanly.")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Audit and mask silent unassayed CNA zero-fills in cBioPortal / AACR GENIE studies."
    )
    parser.add_argument("study_dir", nargs="?", help="Directory containing data_CNA.txt, data_clinical_sample.txt, data_gene_panel_*.txt")
    parser.add_argument("--genes", help="Comma-separated Hugo symbols to audit (default: all genes in data_CNA.txt)")
    parser.add_argument("--require-empirical", action="store_true", help="Also require >=1 non-zero CNA call per (assay, gene) in the study (recommended only for large/pan-cohort datasets where every assayed gene has non-zero calls)")
    parser.add_argument("--audit-json", help="Path to write aggregate-only JSON audit report")
    parser.add_argument("--out-mask", help="Path to write cleaned data_CNA_verified.txt with silent zero-fills replaced by NA")
    parser.add_argument("--self-test", action="store_true", help="Run built-in synthetic self-test and exit")
    args = parser.parse_args()

    if args.self_test:
        run_self_test()
        return
    if not args.study_dir:
        parser.error("study_dir is required unless --self-test is passed")

    genes_filter = (
        {g.strip().upper() for g in args.genes.split(",") if g.strip()}
        if args.genes
        else None
    )
    report = audit_and_mask_study(
        args.study_dir,
        genes_filter=genes_filter,
        require_empirical_support=args.require_empirical,
        out_mask_path=args.out_mask,
    )
    if args.audit_json:
        with open(args.audit_json, "w", encoding="utf-8") as fh:
            json.dump(report, fh, indent=2)
        print(f"Wrote aggregate coverage audit -> {args.audit_json}")
    else:
        print(json.dumps(report, indent=2))
    if args.out_mask:
        print(f"Wrote panel-verified CNA matrix -> {args.out_mask}")


if __name__ == "__main__":
    main()

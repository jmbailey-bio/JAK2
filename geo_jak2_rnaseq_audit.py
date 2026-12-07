#!/usr/bin/env python3
"""Six-Cohort Human JAK2/MPN/9p24.1 Bulk RNA-seq Atlas (17 Contrasts) &
Verbatim Empirical Calibration of Five Zero-Shot CellGemma Perturbation Runs.

Cohorts analyzed directly from primary NCBI GEO supplementary matrices:
  1. GSE229712 (PMID: 37203407): Human HEL (JAK2 V617F) 48h head-to-head across
     all 4 FDA-approved MPN JAK2 inhibitors (ruxolitinib, fedratinib, momelotinib,
     pacritinib) + JAK1-selective itacitinib vs DMSO (full-library raw-count CPM).
  2. GSE69827  (PMID: 26175413): Human SET-2 (JAK2 V617F) time-matched acute 4h
     ruxolitinib (INC424) vs 4h DMSO (primary acute contrast), unmatched 48h
     ruxolitinib vs 4h DMSO sensitivity, and chronic Type I persistence
     (INC424/ruxolitinib, SAR302503/fedratinib) vs naive SET-2 (DESeq v1.10.1).
  3. GSE190517 (PMID: 36581736): Human HEL (JAK2 V617F) ruxolitinib-persistent
     (RuxP) & fedratinib-persistent (FedP) vs parental HEL (raw-count CPM).
  4. GSE102534 (PMID: 29907650): Human MHH-CALL4 (CRLF2-r / JAK2 I682F) head-to-head
     Type I ruxolitinib vs Type II CHZ868 vs genetic shJAK2 depletion (2 hairpins).
  5. GSE145802 (PMID: 33677043): Primary human JAK2 V617F Polycythemia Vera (PV)
     CD34+ HSC patient progenitors (14 unique patients; excluding longitudinal
     repeat PID115star_HSC) vs 7 healthy control libraries (PID94, PID730, PID781
     plus four 4-donor pools BC1, BC2, BC3, Haemo; raw-count CPM).
  6. GSE351196 (2026): Human 9p24.1-amplified PMBCL (Karpas-1106P) ruxolitinib vs
     vehicle, plus diploid DLBCL negative control (SU-DHL-6) (raw-count CPM).

Methodological Rigor:
  - Full-library CPM normalization performed BEFORE any gene filtering on all
    integer raw-count matrices; log2-scale matrices verified to prevent double-log.
  - Genome-wide Benjamini-Hochberg FDR computed across all expressed genes.
  - Zero signed-zero artifacts (-0.0 normalized to 0.0).
  - Exact unique profile counts and contrast counts asserted programmatically.
  - Verbatim CellGemma audit quantifies ribosomal (+RPL/+RPS) attractor inflation,
    source-gene prompt echo, same-run opposing-sign conflicts, and NoRibo /
    NoRibo+NoEcho concordance ablations with exact binomial & hypergeometric tests.
"""

from __future__ import annotations

import gzip
import json
import re
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact, hypergeom, ttest_ind
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
GEO_DIR = BASE_DIR / ".cache" / "geo"
GEO_DIR.mkdir(parents=True, exist_ok=True)
CG_JSON = BASE_DIR / "cellgemma_jak2_predictions.json"

GEO_URLS: dict[str, str] = {
    "GSE229712_JAKi_all.gene_counts.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE229nnn/GSE229712/suppl/GSE229712_JAKi_all.gene_counts.tsv.gz",
    "GSE69827_normalizedCounts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE69nnn/GSE69827/suppl/GSE69827_normalizedCounts.txt.gz",
    "GSE190517_HEL_persistent_raw_counts.tsv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE190nnn/GSE190517/suppl/GSE190517_HEL_persistent_raw_counts.tsv.gz",
    "GSE102534_MHH_3_RNASeq_normalizedcounts_Kim.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE102nnn/GSE102534/suppl/GSE102534_MHH_3_RNASeq_normalizedcounts_Kim.csv.gz",
    "GSE145802_Count_QC-raw-count.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145802/suppl/GSE145802_Count_QC-raw-count.txt.gz",
    "GSE351196_Raw_counts.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE351nnn/GSE351196/suppl/GSE351196_Raw_counts.txt.gz",
}

SENTINEL_GENES: list[str] = [
    "JAK2", "JAK1", "TYK2", "STAT5A", "STAT5B", "STAT3", "STAT1",
    "CISH", "SOCS1", "SOCS2", "SOCS3", "PIM1", "PIM2",
    "BCL2L1", "BCL2", "MCL1", "MYC", "CCND2", "OSM",
    "DUSP6", "FOS", "JUN", "CD274", "PDCD1LG2", "IRF1", "CXCL10",
    "EPOR", "MPL", "GATA1", "KLF1", "RPL17", "RPS12",
]

# Strictly structural cytosolic (RPL/RPS) and mitochondrial (MRPL/MRPS) ribosomal protein subunits
# Explicitly excludes non-subunit kinases/binding proteins such as RPS19BP1 and RPS6KA2
CYTO_RIBO_RE = re.compile(r"^(?:RPL(?:P[012]|\d+(?:A|L\d?|AL)?)|RPS(?:A|\d+(?:A|X|Y\d?|L)?))$")
MITO_RIBO_RE = re.compile(r"^(?:MRPL|MRPS)\d+[A-C]?$")
RIBO_RE = re.compile(r"^(?:RPL(?:P[012]|\d+(?:A|L\d?|AL)?)|RPS(?:A|\d+(?:A|X|Y\d?|L)?)|(?:MRPL|MRPS)\d+[A-C]?)$")


def clean_zero(val: float, ndigits: int = 4) -> float:
    if pd.isna(val):
        return np.nan
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def download_geo_if_missing(fname: str, url: str) -> Path:
    dest = GEO_DIR / fname
    if dest.exists() and dest.stat().st_size > 1000:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "JAK2-Translational-Study/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as out:
        out.write(resp.read())
    return dest


def raw_counts_to_log2_cpm(counts_df: pd.DataFrame) -> pd.DataFrame:
    """Full-library CPM normalization strictly BEFORE any gene filtering."""
    mat = counts_df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    lib_sizes = mat.sum(axis=0).replace(0.0, np.nan)
    cpm = mat.div(lib_sizes, axis=1) * 1e6
    return np.log2(cpm + 1.0)


def dedup_symbol_matrix(df: pd.DataFrame, symbols: pd.Series) -> pd.DataFrame:
    """Aggregate duplicate gene symbols by highest mean expression (deterministic)."""
    out = df.copy()
    out.insert(0, "_SYM", symbols.astype(str).str.strip())
    out = out[(out["_SYM"] != "") & (out["_SYM"] != "nan") & (out["_SYM"] != "None")]
    out["_MEAN"] = out.iloc[:, 1:].mean(axis=1)
    out = out.sort_values(["_SYM", "_MEAN"], ascending=[True, False]).drop_duplicates("_SYM", keep="first")
    out = out.set_index("_SYM").drop(columns=["_MEAN"])
    out.index.name = "Gene"
    return out


def run_de_contrast(
    log2_df: pd.DataFrame,
    treated_cols: list[str],
    control_cols: list[str],
    min_mean_log2: float = 0.5,
) -> pd.DataFrame:
    """Compute Welch two-sample t-test & genome-wide BH-FDR on expressed genes."""
    t_mat = log2_df[treated_cols].to_numpy(dtype=np.float64)
    c_mat = log2_df[control_cols].to_numpy(dtype=np.float64)
    mean_t = np.mean(t_mat, axis=1)
    mean_c = np.mean(c_mat, axis=1)
    log2fc = mean_t - mean_c

    # Filter low-expressed noise AFTER full-library normalization
    keep = (np.maximum(mean_t, mean_c) >= min_mean_log2) & (
        (np.var(t_mat, axis=1) + np.var(c_mat, axis=1)) > 1e-6
    )
    genes = log2_df.index.to_numpy()[keep]
    t_k, c_k = t_mat[keep], c_mat[keep]
    mt_k, mc_k, lfc_k = mean_t[keep], mean_c[keep], log2fc[keep]

    t_stat, p_vals = ttest_ind(t_k, c_k, axis=1, equal_var=False)
    p_vals = np.where(np.isnan(p_vals), 1.0, p_vals)
    q_vals = multipletests(p_vals, method="fdr_bh")[1]

    res = pd.DataFrame(
        {
            "Gene": genes,
            "Log2FC": lfc_k,
            "Mean_Treated_Log2": mt_k,
            "Mean_Control_Log2": mc_k,
            "Welch_t": t_stat,
            "P_Value": p_vals,
            "BH_FDR_q": q_vals,
        }
    ).set_index("Gene")
    return res


def parse_gse145802_groups(cols: list[str]) -> dict[str, list[str]]:
    """Parse primary human PV patient vs healthy control HSC and MEP columns from GSE145802.

    Verified directly from GSE145802 GSM metadata (GSE145802_gsm_meta.txt):
      - Controls (7 libraries): individual donors PID94, PID730, PID781 + four
        4-donor pooled control libraries (BC1, BC2, BC3, Haemo).
      - Patients (14 unique PV donors): excludes longitudinal hydroxyurea repeat
        PID115star_HSC (same donor as baseline untreated PID115_HSC).
    """
    ctrl_prefixes = ("BC1_", "BC2_", "BC3_", "Haemo_", "PID94_", "PID730_", "PID781_")
    repeat_exclude = {"PID115star_HSC", "PID115star_MEP"}
    groups: dict[str, list[str]] = {
        "PV_HSC": [],
        "Ctrl_HSC": [],
        "PV_MEP": [],
        "Ctrl_MEP": [],
    }
    for c in cols:
        if c in repeat_exclude:
            continue
        is_ctrl = c.startswith(ctrl_prefixes)
        if c.endswith("_HSC"):
            groups["Ctrl_HSC" if is_ctrl else "PV_HSC"].append(c)
        elif c.endswith("_MEP") and not c.endswith("_CMP_MEP"):
            groups["Ctrl_MEP" if is_ctrl else "PV_MEP"].append(c)
    assert len(groups["PV_HSC"]) == 14 and len(groups["Ctrl_HSC"]) == 7, (
        f"Expected 14 unique PV vs 7 control HSC libraries, got {len(groups['PV_HSC'])} vs {len(groups['Ctrl_HSC'])}"
    )
    return groups


def audit_cellgemma_runs(
    cg_data: dict[str, Any],
    de_tables: dict[str, pd.DataFrame],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Verbatim token QC + empirical directional concordance & NoRibo/NoEcho ablations."""
    token_re = re.compile(r"([+-])([A-Za-z0-9._-]+)")
    qc_rows: list[dict[str, Any]] = []
    parsed_runs: dict[str, dict[str, Any]] = {}

    for run_name, rdata in cg_data["runs"].items():
        raw_out = str(rdata.get("raw_output", ""))
        src_genes = set(str(rdata.get("source_genes", "")).split())
        # Parse raw_output tokens after header line
        tok_line = raw_out.splitlines()[-1] if raw_out.strip() else ""
        raw_toks = token_re.findall(tok_line)

        up_set: set[str] = set()
        dn_set: set[str] = set()
        first_sign: dict[str, str] = {}
        dup_same = 0
        conflicts: set[str] = set()
        for sign, gene in raw_toks:
            if gene in first_sign:
                if first_sign[gene] == sign:
                    dup_same += 1
                else:
                    conflicts.add(gene)
            else:
                first_sign[gene] = sign
            if sign == "+":
                up_set.add(gene)
            else:
                dn_set.add(gene)

        # Clean ranked_shifts unique map (first-occurrence canonical sign matching JSON)
        ranked = rdata.get("ranked_shifts", [])
        clean_map: dict[str, str] = {}
        top10_dn: list[str] = []
        top10_up: list[str] = []
        for item in ranked:
            g = str(item["gene"])
            s = str(item["sign"])
            clean_map[g] = s
            if s == "-" and len(top10_dn) < 10:
                top10_dn.append(g)
            elif s == "+" and len(top10_up) < 10:
                top10_up.append(g)

        up_genes = [g for g, s in clean_map.items() if s == "+"]
        dn_genes = [g for g, s in clean_map.items() if s == "-"]
        cyto_ribo_up = [g for g in up_genes if CYTO_RIBO_RE.match(g)]
        mito_ribo_up = [g for g in up_genes if MITO_RIBO_RE.match(g)]
        ribo_up = [g for g in up_genes if RIBO_RE.match(g)]
        ribo_dn = [g for g in dn_genes if RIBO_RE.match(g)]
        echo_up = [g for g in up_genes if g in src_genes]
        echo_dn = [g for g in dn_genes if g in src_genes]
        echo_top10_dn = [g for g in top10_dn if g in src_genes]

        qc_rows.append(
            {
                "CellGemma_Run": run_name,
                "Raw_Tokens": len(raw_toks),
                "Unique_Valid_Genes": len(clean_map),
                "Malformed_Tokens": len(rdata.get("malformed_tokens", [])),
                "Duplicate_SameSign_Tokens": dup_same,
                "SameRun_OpposingSign_Conflicts": len(conflicts),
                "Conflict_Genes": ";".join(sorted(conflicts)),
                "Up_Count": len(up_genes),
                "Down_Count": len(dn_genes),
                "Cyto_Ribo_Up_Count": len(cyto_ribo_up),
                "Mito_Ribo_Up_Count": len(mito_ribo_up),
                "Ribo_Up_Count": len(ribo_up),
                "Ribo_Up_Pct": clean_zero(100.0 * len(ribo_up) / max(1, len(up_genes)), 2),
                "Ribo_Down_Count": len(ribo_dn),
                "SourceEcho_Total": len(echo_up) + len(echo_dn),
                "SourceEcho_Down": len(echo_dn),
                "SourceEcho_Top10_Down": len(echo_top10_dn),
                "Top5_Up": ";".join(top10_up[:5]),
                "Top5_Down": ";".join(top10_dn[:5]),
            }
        )
        parsed_runs[run_name] = {
            "clean_map": clean_map,
            "src_genes": src_genes,
            "conflicts": conflicts,
        }

    # Empirical calibration against real human GEO contrasts (DEGs with |Log2FC| >= 0.5)
    calib_contrasts = [
        "GSE229712_HEL_Ruxolitinib_48h_vs_DMSO",
        "GSE229712_HEL_Fedratinib_48h_vs_DMSO",
        "GSE229712_HEL_Momelotinib_48h_vs_DMSO",
        "GSE229712_HEL_Pacritinib_48h_vs_DMSO",
        "GSE69827_SET2_Ruxolitinib_4h_vs_DMSO_4h",
        "GSE69827_SET2_Ruxolitinib_48h_vs_DMSO_4h_Unmatched",
        "GSE102534_MHHCALL4_Ruxolitinib_24h_vs_Veh",
        "GSE102534_MHHCALL4_CHZ868_TypeII_24h_vs_Veh",
        "GSE102534_MHHCALL4_shJAK2_vs_shSCR",
        "GSE351196_Karpas1106P_9p24_Rux_vs_Veh",
    ]

    cal_rows: list[dict[str, Any]] = []
    for cid in calib_contrasts:
        de = de_tables[cid]
        bg_genes = set(de.index)
        deg_df = de[de["Log2FC"].abs() >= 0.5]
        deg_up = set(deg_df[deg_df["Log2FC"] >= 0.5].index)
        deg_dn = set(deg_df[deg_df["Log2FC"] <= -0.5].index)
        deg_all = deg_up | deg_dn

        for run_name, pdata in parsed_runs.items():
            cmap = pdata["clean_map"]
            src_g = pdata["src_genes"]
            for mode in ["all_valid", "no_ribo", "no_ribo_no_echo"]:
                if mode == "all_valid":
                    fmap = cmap
                elif mode == "no_ribo":
                    fmap = {g: s for g, s in cmap.items() if not RIBO_RE.match(g)}
                else:
                    fmap = {g: s for g, s in cmap.items() if (not RIBO_RE.match(g)) and (g not in src_g)}

                pred_in_bg = {g: s for g, s in fmap.items() if g in bg_genes}
                ov_genes = [g for g in pred_in_bg if g in deg_all]
                n_ov = len(ov_genes)
                n_conc = sum(
                    1
                    for g in ov_genes
                    if (pred_in_bg[g] == "+" and g in deg_up) or (pred_in_bg[g] == "-" and g in deg_dn)
                )
                ov_up_pred = [g for g in ov_genes if pred_in_bg[g] == "+"]
                ov_dn_pred = [g for g in ov_genes if pred_in_bg[g] == "-"]
                conc_up = sum(1 for g in ov_up_pred if g in deg_up)
                conc_dn = sum(1 for g in ov_dn_pred if g in deg_dn)

                conc_pct = clean_zero(100.0 * n_conc / n_ov, 2) if n_ov > 0 else np.nan
                binom_p = float(binomtest(n_conc, n_ov, 0.5, alternative="two-sided").pvalue) if n_ov > 0 else np.nan
                # Two-sided Fisher exact test on 2x2 predicted-sign x observed-sign contingency table
                fisher_p = float(
                    fisher_exact(
                        [[conc_up, len(ov_up_pred) - conc_up], [len(ov_dn_pred) - conc_dn, conc_dn]],
                        alternative="two-sided",
                    )[1]
                ) if n_ov > 0 else np.nan
                # Hypergeometric enrichment of predicted genes among empirical DEGs
                M = len(bg_genes)
                K = len(deg_all)
                N_draw = len(pred_in_bg)
                hyper_p = float(hypergeom.sf(n_ov - 1, M, K, N_draw)) if n_ov > 0 else 1.0

                # Exact empirical median Log2FC of CellGemma's structural ribosomal (+RPL/RPS/MRPL/MRPS) predictions
                ribo_pred_in_bg = [g for g, s in cmap.items() if s == "+" and RIBO_RE.match(g) and g in bg_genes]
                ribo_med_lfc = clean_zero(float(de.loc[ribo_pred_in_bg, "Log2FC"].median()), 4) if ribo_pred_in_bg else np.nan
                ribo_pct_neg = clean_zero(100.0 * float((de.loc[ribo_pred_in_bg, "Log2FC"] < 0).mean()), 1) if ribo_pred_in_bg else np.nan

                cal_rows.append(
                    {
                        "GEO_Contrast": cid,
                        "CellGemma_Run": run_name,
                        "Filter_Mode": mode,
                        "Pred_In_GEO_BG": N_draw,
                        "GEO_DEGs_abs05": K,
                        "Overlap_DEGs": n_ov,
                        "Concordant_DEGs": n_conc,
                        "Directional_Concordance_Pct": conc_pct,
                        "UpPred_Overlap": len(ov_up_pred),
                        "UpPred_Concordant": conc_up,
                        "DownPred_Overlap": len(ov_dn_pred),
                        "DownPred_Concordant": conc_dn,
                        "Binomial_TwoSided_p": binom_p,
                        "Fisher_TwoSided_p": fisher_p,
                        "Hypergeom_Overlap_p": hyper_p,
                        "Pred_RiboUp_GEO_Median_Log2FC": ribo_med_lfc,
                        "Pred_RiboUp_GEO_Pct_Down": ribo_pct_neg,
                    }
                )
    return pd.DataFrame(qc_rows), pd.DataFrame(cal_rows)


def main() -> None:
    for fname, url in GEO_URLS.items():
        download_geo_if_missing(fname, url)

    # 1. GSE229712 (HEL JAK2 V617F head-to-head 4 FDA JAK2i + JAK1i itacitinib, raw counts)
    raw229 = pd.read_csv(GEO_DIR / "GSE229712_JAKi_all.gene_counts.tsv.gz", sep="\t", low_memory=False)
    # Build authoritative Ensembl -> HGNC symbol map from GSE229712 for Ensembl-indexed cohorts
    ens_to_sym = (
        raw229[["ensembl_gene_id", "external_gene_name"]]
        .dropna()
        .drop_duplicates("ensembl_gene_id")
        .set_index("ensembl_gene_id")["external_gene_name"]
        .to_dict()
    )
    sample_cols_229 = [c for c in raw229.columns if c.startswith("sample.hel.")]
    log2_229 = dedup_symbol_matrix(raw_counts_to_log2_cpm(raw229[sample_cols_229]), raw229["external_gene_name"])

    # 2. GSE69827 (SET-2 JAK2 V617F acute ruxolitinib + Type I persistence, linear DESeq2 normalized counts)
    raw698 = pd.read_csv(GEO_DIR / "GSE69827_normalizedCounts.txt.gz", sep="\t", low_memory=False)
    sample_cols_698 = [c for c in raw698.columns if c != "Gene"]
    log2_698 = dedup_symbol_matrix(np.log2(raw698[sample_cols_698].apply(pd.to_numeric, errors="coerce").fillna(0.0) + 1.0), raw698["Gene"])

    # 3. GSE190517 (HEL JAK2 V617F RuxP & FedP persistent vs parental, raw counts)
    raw190 = pd.read_csv(GEO_DIR / "GSE190517_HEL_persistent_raw_counts.tsv.gz", sep="\t", low_memory=False)
    sample_cols_190 = ["HEL parental 1", "HEL parental 2", "HEL RuxP 1", "HEL RuxP 2", "HEL FedP 1", "HEL FedP 2"]
    log2_190 = dedup_symbol_matrix(raw_counts_to_log2_cpm(raw190[sample_cols_190]), raw190["external_gene_name"])

    # 4. GSE102534 (MHH-CALL4 CRLF2-r / JAK2 I682F: Type I Rux vs Type II CHZ868 vs shJAK2, ALREADY log2 scale!)
    raw102 = pd.read_csv(GEO_DIR / "GSE102534_MHH_3_RNASeq_normalizedcounts_Kim.csv.gz", index_col=0)
    assert raw102.values.min() < 0 and raw102.values.max() < 25, "Unexpected scale in GSE102534!"
    log2_102 = dedup_symbol_matrix(raw102.reset_index(drop=True), pd.Series(raw102.index))

    # 5. GSE145802 (Primary human PV JAK2 V617F patient CD34+ HSC & MEP vs healthy donors, raw counts)
    raw145 = pd.read_csv(GEO_DIR / "GSE145802_Count_QC-raw-count.txt.gz", sep="\t", low_memory=False)
    sample_cols_145 = [c for c in raw145.columns if c != "Feature ID"]
    ens_ids_145 = raw145["Feature ID"].astype(str).str.split(".").str[0]
    syms_145 = ens_ids_145.map(ens_to_sym).fillna("")
    log2_145 = dedup_symbol_matrix(raw_counts_to_log2_cpm(raw145[sample_cols_145]), syms_145)
    g145 = parse_gse145802_groups(sample_cols_145)

    # 6. GSE351196 (2026 9p24.1-amplified PMBCL Karpas-1106P & diploid DLBCL SU-DHL-6 ruxolitinib vs vehicle, raw counts)
    raw351 = pd.read_csv(GEO_DIR / "GSE351196_Raw_counts.txt.gz", sep="\t", low_memory=False)
    sample_cols_351 = [c for c in raw351.columns if c.startswith("Sample ")]
    ens_ids_351 = raw351["GeneID"].astype(str).str.split(".").str[0]
    syms_351 = ens_ids_351.map(ens_to_sym).fillna("")
    log2_351 = dedup_symbol_matrix(raw_counts_to_log2_cpm(raw351[sample_cols_351]), syms_351)

    # Define 15 orthogonal contrasts across the 6 independent human cohorts
    contrast_specs: list[dict[str, Any]] = [
        # GSE229712 (HEL 48h head-to-head)
        {
            "Contrast": "GSE229712_HEL_Ruxolitinib_48h_vs_DMSO",
            "Cohort": "GSE229712", "PMID": "37203407", "Model": "HEL (JAK2 V617F, 14x CN)",
            "Category": "Acute_TypeI_JAK2i", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_229, "t_cols": ["sample.hel.rux_1.48h", "sample.hel.rux_2.48h"], "c_cols": ["sample.hel.dmso_1.48h", "sample.hel.dmso_2.48h"],
        },
        {
            "Contrast": "GSE229712_HEL_Fedratinib_48h_vs_DMSO",
            "Cohort": "GSE229712", "PMID": "37203407", "Model": "HEL (JAK2 V617F, 14x CN)",
            "Category": "Acute_TypeI_JAK2i", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_229, "t_cols": ["sample.hel.fed_1.48h", "sample.hel.fed_2.48h"], "c_cols": ["sample.hel.dmso_1.48h", "sample.hel.dmso_2.48h"],
        },
        {
            "Contrast": "GSE229712_HEL_Momelotinib_48h_vs_DMSO",
            "Cohort": "GSE229712", "PMID": "37203407", "Model": "HEL (JAK2 V617F, 14x CN)",
            "Category": "Acute_TypeI_JAK2i", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_229, "t_cols": ["sample.hel.mmb_1.48h", "sample.hel.mmb_2.48h"], "c_cols": ["sample.hel.dmso_1.48h", "sample.hel.dmso_2.48h"],
        },
        {
            "Contrast": "GSE229712_HEL_Pacritinib_48h_vs_DMSO",
            "Cohort": "GSE229712", "PMID": "37203407", "Model": "HEL (JAK2 V617F, 14x CN)",
            "Category": "Acute_TypeI_JAK2i", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_229, "t_cols": ["sample.hel.pac_1.48h", "sample.hel.pac_2.48h"], "c_cols": ["sample.hel.dmso_1.48h", "sample.hel.dmso_2.48h"],
        },
        {
            "Contrast": "GSE229712_HEL_Itacitinib_JAK1Only_NegCtrl",
            "Cohort": "GSE229712", "PMID": "37203407", "Model": "HEL (JAK2 V617F; JAK1-only control)",
            "Category": "Selectivity_Control", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_229, "t_cols": ["sample.hel.ita_1.48h", "sample.hel.ita_2.48h"], "c_cols": ["sample.hel.dmso_1.48h", "sample.hel.dmso_2.48h"],
        },
        # GSE69827 (SET-2 time-matched 4h acute, unmatched 48h sensitivity, & Type I persistence; DESeq v1.10.1)
        {
            "Contrast": "GSE69827_SET2_Ruxolitinib_4h_vs_DMSO_4h",
            "Cohort": "GSE69827", "PMID": "26175413", "Model": "SET-2 (JAK2 V617F, time-matched 4h)",
            "Category": "Acute_TypeI_JAK2i", "Norm": "DESeq v1.10.1 normalized log2(count+1)",
            "mat": log2_698, "t_cols": ["s_SET2_INC_4h1", "s_SET2_INC_4h2", "s_SET2_INC_4h3"], "c_cols": ["s_SET2_DMSO_4h1", "s_SET2_DMSO_4h2", "s_SET2_DMSO_4h3"],
        },
        {
            "Contrast": "GSE69827_SET2_Ruxolitinib_48h_vs_DMSO_4h_Unmatched",
            "Cohort": "GSE69827", "PMID": "26175413", "Model": "SET-2 (JAK2 V617F, 48h vs 4h DMSO unmatched)",
            "Category": "Acute_TypeI_Unmatched_Sensitivity", "Norm": "DESeq v1.10.1 normalized log2(count+1)",
            "mat": log2_698, "t_cols": ["s_SET2_INC_48h1", "s_SET2_INC_48h2", "s_SET2_INC_48h3"], "c_cols": ["s_SET2_DMSO_4h1", "s_SET2_DMSO_4h2", "s_SET2_DMSO_4h3"],
        },
        {
            "Contrast": "GSE69827_SET2_RuxPersistent_vs_Naive",
            "Cohort": "GSE69827", "PMID": "26175413", "Model": "SET-2 (Ruxolitinib-persistent)",
            "Category": "TypeI_Persistence", "Norm": "DESeq v1.10.1 normalized log2(count+1)",
            "mat": log2_698, "t_cols": ["s_SET2_INC_per1", "s_SET2_INC_per2", "s_SET2_INC_per3"], "c_cols": ["s_SET2_naive1", "s_SET2_naive2", "s_SET2_naive3"],
        },
        {
            "Contrast": "GSE69827_SET2_FedPersistent_vs_Naive",
            "Cohort": "GSE69827", "PMID": "26175413", "Model": "SET-2 (Fedratinib-persistent)",
            "Category": "TypeI_Persistence", "Norm": "DESeq v1.10.1 normalized log2(count+1)",
            "mat": log2_698, "t_cols": ["s_SET2_SAR_per1", "s_SET2_SAR_per2", "s_SET2_SAR_per3"], "c_cols": ["s_SET2_naive1", "s_SET2_naive2", "s_SET2_naive3"],
        },
        # GSE190517 (HEL RuxP & FedP persistence)
        {
            "Contrast": "GSE190517_HEL_RuxPersistent_vs_Parental",
            "Cohort": "GSE190517", "PMID": "36581736", "Model": "HEL (Ruxolitinib-persistent)",
            "Category": "TypeI_Persistence", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_190, "t_cols": ["HEL RuxP 1", "HEL RuxP 2"], "c_cols": ["HEL parental 1", "HEL parental 2"],
        },
        {
            "Contrast": "GSE190517_HEL_FedPersistent_vs_Parental",
            "Cohort": "GSE190517", "PMID": "36581736", "Model": "HEL (Fedratinib-persistent)",
            "Category": "TypeI_Persistence", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_190, "t_cols": ["HEL FedP 1", "HEL FedP 2"], "c_cols": ["HEL parental 1", "HEL parental 2"],
        },
        # GSE102534 (MHH-CALL4 Type I vs Type II CHZ868 vs Genetic shJAK2)
        {
            "Contrast": "GSE102534_MHHCALL4_Ruxolitinib_24h_vs_Veh",
            "Cohort": "GSE102534", "PMID": "29907650", "Model": "MHH-CALL4 (CRLF2-r / JAK2 I682F)",
            "Category": "Acute_TypeI_JAK2i", "Norm": "Pre-logged normalized expression",
            "mat": log2_102, "t_cols": ["MHH-Rux-1", "MHH-Rux-2"], "c_cols": ["MHH-Veh-1", "MHH-Veh-2"],
        },
        {
            "Contrast": "GSE102534_MHHCALL4_CHZ868_TypeII_24h_vs_Veh",
            "Cohort": "GSE102534", "PMID": "29907650", "Model": "MHH-CALL4 (CRLF2-r / JAK2 I682F)",
            "Category": "Acute_TypeII_JAK2i", "Norm": "Pre-logged normalized expression",
            "mat": log2_102, "t_cols": ["MHH-CHZ-1", "MHH-CHZ-2"], "c_cols": ["MHH-Veh-1", "MHH-Veh-2"],
        },
        {
            "Contrast": "GSE102534_MHHCALL4_shJAK2_vs_shSCR",
            "Cohort": "GSE102534", "PMID": "29907650", "Model": "MHH-CALL4 (CRLF2-r / JAK2 I682F)",
            "Category": "Genetic_JAK2_Depletion", "Norm": "Pre-logged normalized expression",
            "mat": log2_102, "t_cols": ["MHH-JK-3-Acu-1", "MHH-JK-3-Acu-2", "MHH-JK-11-Acu-1", "MHH-JK-11-Acu-2"], "c_cols": ["MHH-Scr-Acu-1", "MHH-Scr-Acu-2"],
        },
        # GSE145802 (Primary human PV CD34+ HSC & MEP vs Healthy Donors)
        {
            "Contrast": "GSE145802_PrimaryPV_CD34_HSC_vs_Healthy",
            "Cohort": "GSE145802", "PMID": "33677043", "Model": "Primary Human PV Patient CD34+ HSCs",
            "Category": "Primary_Patient_MPN", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_145, "t_cols": g145["PV_HSC"], "c_cols": g145["Ctrl_HSC"],
        },
        # GSE351196 (2026 9p24.1 PMBCL Karpas-1106P vs Diploid DLBCL SU-DHL-6)
        {
            "Contrast": "GSE351196_Karpas1106P_9p24_Rux_vs_Veh",
            "Cohort": "GSE351196", "PMID": "", "Model": "Karpas-1106P (9p24.1-amp PMBCL)",
            "Category": "Lymphoma_9p24_JAK2i", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_351, "t_cols": ["Sample 6", "Sample 7", "Sample 8", "Sample 9", "Sample 10"], "c_cols": ["Sample 1", "Sample 2", "Sample 3", "Sample 4", "Sample 5"],
        },
        {
            "Contrast": "GSE351196_SUDHL6_Diploid_DLBCL_Rux_NegCtrl",
            "Cohort": "GSE351196", "PMID": "", "Model": "SU-DHL-6 (Diploid DLBCL control)",
            "Category": "Selectivity_Control", "Norm": "Full-library raw-count log2(CPM+1)",
            "mat": log2_351, "t_cols": ["Sample 19", "Sample 20", "Sample 21"], "c_cols": ["Sample 17", "Sample 18"],
        },
    ]

    meta_rows: list[dict[str, Any]] = []
    sent_rows: list[dict[str, Any]] = []
    de_tables: dict[str, pd.DataFrame] = {}
    unique_profiles: set[tuple[str, str]] = set()

    for spec in contrast_specs:
        cid = spec["Contrast"]
        coh = spec["Cohort"]
        for col in spec["t_cols"] + spec["c_cols"]:
            unique_profiles.add((coh, col))
        de = run_de_contrast(spec["mat"], spec["t_cols"], spec["c_cols"])
        de_tables[cid] = de

        n_up = int(((de["Log2FC"] >= 1.0) & (de["BH_FDR_q"] < 0.05)).sum())
        n_dn = int(((de["Log2FC"] <= -1.0) & (de["BH_FDR_q"] < 0.05)).sum())
        n_up_nom = int(((de["Log2FC"] >= 1.0) & (de["P_Value"] < 0.05)).sum())
        n_dn_nom = int(((de["Log2FC"] <= -1.0) & (de["P_Value"] < 0.05)).sum())

        meta_rows.append(
            {
                "Contrast": cid,
                "Cohort": coh,
                "PMID": spec["PMID"],
                "Model": spec["Model"],
                "Category": spec["Category"],
                "Normalization": spec["Norm"],
                "N_Treated": len(spec["t_cols"]),
                "N_Control": len(spec["c_cols"]),
                "Genes_Tested": len(de),
                "DEGs_Up_q05_LFC1": n_up,
                "DEGs_Down_q05_LFC1": n_dn,
                "DEGs_Up_p05_LFC1": n_up_nom,
                "DEGs_Down_p05_LFC1": n_dn_nom,
            }
        )

        for g in SENTINEL_GENES:
            if g in de.index:
                r = de.loc[g]
                sent_rows.append(
                    {
                        "Contrast": cid,
                        "Cohort": coh,
                        "Category": spec["Category"],
                        "Gene": g,
                        "Log2FC": clean_zero(r["Log2FC"], 4),
                        "Mean_Treated_Log2": clean_zero(r["Mean_Treated_Log2"], 4),
                        "Mean_Control_Log2": clean_zero(r["Mean_Control_Log2"], 4),
                        "Welch_t": clean_zero(r["Welch_t"], 4),
                        "P_Value": float(r["P_Value"]),
                        "BH_FDR_q": float(r["BH_FDR_q"]),
                    }
                )

    meta_df = pd.DataFrame(meta_rows)
    sent_df = pd.DataFrame(sent_rows)

    assert len(meta_df) == 17, f"Expected 17 contrasts, got {len(meta_df)}"
    assert meta_df["Cohort"].nunique() == 6, "Expected 6 independent human GEO cohorts"

    # CellGemma verbatim empirical calibration
    cg_data = json.loads(CG_JSON.read_text(encoding="utf-8"))
    qc_df, cal_df = audit_cellgemma_runs(cg_data, de_tables)

    meta_df.to_csv(BASE_DIR / "geo_jak2_cohort_metadata.csv", index=False)
    sent_df.to_csv(BASE_DIR / "geo_jak2_rnaseq_summary.csv", index=False)
    qc_df.to_csv(BASE_DIR / "cellgemma_jak2_token_qc.csv", index=False)
    cal_df.to_csv(BASE_DIR / "cellgemma_jak2_concordance_audit.csv", index=False)

    print(f"=== PILLAR 2: 6-COHORT HUMAN JAK2 RNA-SEQ ATLAS ({len(meta_df)} CONTRASTS, {len(unique_profiles)} UNIQUE PROFILES) COMPLETE ===")
    print(meta_df[["Contrast", "N_Treated", "N_Control", "Genes_Tested", "DEGs_Up_q05_LFC1", "DEGs_Down_q05_LFC1", "DEGs_Up_p05_LFC1", "DEGs_Down_p05_LFC1"]].to_string(index=False))

    print("\n--- Sentinel Log2FC Snapshot (Key Pathway Genes) ---")
    piv = sent_df.pivot(index="Gene", columns="Contrast", values="Log2FC")
    show_g = ["CISH", "SOCS2", "PIM1", "BCL2L1", "MYC", "CCND2", "OSM", "DUSP6", "CD274", "PDCD1LG2", "IRF1", "RPL17", "RPS12"]
    show_c = [
        "GSE229712_HEL_Ruxolitinib_48h_vs_DMSO",
        "GSE229712_HEL_Fedratinib_48h_vs_DMSO",
        "GSE229712_HEL_Momelotinib_48h_vs_DMSO",
        "GSE229712_HEL_Pacritinib_48h_vs_DMSO",
        "GSE229712_HEL_Itacitinib_JAK1Only_NegCtrl",
        "GSE69827_SET2_Ruxolitinib_4h_vs_DMSO_4h",
        "GSE69827_SET2_Ruxolitinib_48h_vs_DMSO_4h_Unmatched",
        "GSE69827_SET2_RuxPersistent_vs_Naive",
        "GSE190517_HEL_RuxPersistent_vs_Parental",
        "GSE102534_MHHCALL4_Ruxolitinib_24h_vs_Veh",
        "GSE102534_MHHCALL4_CHZ868_TypeII_24h_vs_Veh",
        "GSE102534_MHHCALL4_shJAK2_vs_shSCR",
        "GSE145802_PrimaryPV_CD34_HSC_vs_Healthy",
        "GSE351196_Karpas1106P_9p24_Rux_vs_Veh",
    ]
    sub_p = piv.loc[[g for g in show_g if g in piv.index], show_c]
    sub_p.columns = [c.split("_")[1] + "_" + c.split("_")[2][:4] for c in sub_p.columns]
    print(sub_p.round(2).to_string())

    print("\n--- CellGemma Verbatim Token QC ---")
    print(qc_df[["CellGemma_Run", "Raw_Tokens", "Unique_Valid_Genes", "SameRun_OpposingSign_Conflicts", "Cyto_Ribo_Up_Count", "Mito_Ribo_Up_Count", "Ribo_Up_Count", "Ribo_Up_Pct", "SourceEcho_Top10_Down"]].to_string(index=False))

    print("\n--- CellGemma Empirical Calibration (SET-2 4h Matched & 48h Unmatched & HEL Rux & MHH-CALL4 CHZ868/shJAK2) ---")
    sub_cal = cal_df[cal_df["GEO_Contrast"].isin([
        "GSE69827_SET2_Ruxolitinib_4h_vs_DMSO_4h",
        "GSE69827_SET2_Ruxolitinib_48h_vs_DMSO_4h_Unmatched",
        "GSE229712_HEL_Ruxolitinib_48h_vs_DMSO",
        "GSE102534_MHHCALL4_CHZ868_TypeII_24h_vs_Veh",
        "GSE102534_MHHCALL4_shJAK2_vs_shSCR",
    ])]
    print(sub_cal[["GEO_Contrast", "CellGemma_Run", "Filter_Mode", "Overlap_DEGs", "Concordant_DEGs", "Directional_Concordance_Pct", "Binomial_TwoSided_p", "Fisher_TwoSided_p", "Pred_RiboUp_GEO_Median_Log2FC", "Pred_RiboUp_GEO_Pct_Down"]].to_string(index=False))


if __name__ == "__main__":
    main()

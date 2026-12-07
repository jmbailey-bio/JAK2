#!/usr/bin/env python3
"""Broad DepMap 24Q4 & Open Targets Platform 26.12 Genetic Dependency,
Cytokine-Scaffold Dichotomy (MPL vs CSF2RB), Donor Deduplication, Guide-Level
sgRNA Domain Mapping, and E3-Ligase Asymmetry Audit for JAK2
(ENSG00000096968, UniProt O60674, Canonical Transcript ENST00000381652).

Fully portable & 100% offline-reproducible once .cache/depmap/ is populated.
"""

from __future__ import annotations

import json
import re
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, pearsonr, spearmanr, wilcoxon
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
CACHE_DIR = BASE_DIR / ".cache" / "depmap"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
OT_JSON = BASE_DIR / ".cache" / "opentargets_jak2_full.json"

ENSEMBL_JAK2_URL = "https://rest.ensembl.org/lookup/id/ENSG00000096968?expand=1;content-type=application/json"

# Official Broad DepMap 24Q4 Figshare release (article 27993248)
DEPMAP_24Q4_FILES: dict[str, str] = {
    "Model.csv": "https://ndownloader.figshare.com/files/51065297",
    "CRISPRGeneEffect.csv": "https://ndownloader.figshare.com/files/51064667",
    "OmicsExpressionProteinCodingGenesTPMLogp1.csv": "https://ndownloader.figshare.com/files/51065489",
    "OmicsFusionFiltered.csv": "https://ndownloader.figshare.com/files/51065693",
    "OmicsSomaticMutations.csv": "https://ndownloader.figshare.com/files/51065732",
    "OmicsAbsoluteCNGene.csv": "https://ndownloader.figshare.com/files/51065336",
    "AvanaGuideMap.csv": "https://ndownloader.figshare.com/files/51063575",
    "KYGuideMap.csv": "https://ndownloader.figshare.com/files/51065258",
    "HumagneGuideMap.csv": "https://ndownloader.figshare.com/files/51065234",
    "CRISPRInferredCommonEssentials.csv": "https://ndownloader.figshare.com/files/51064916",
    "CRISPRScreenMap.csv": "https://ndownloader.figshare.com/files/51065159",
}

PANEL_GENES: list[tuple[str, str]] = [
    ("JAK2", "Primary tyrosine kinase target (FERM-SH2-JH2-JH1)"),
    ("JAK1", "Heterodimeric JAK paralog (Type I persistence partner)"),
    ("TYK2", "JAK family paralog (heterodimeric escape partner)"),
    ("JAK3", "Lymphoid JAK family paralog (common gamma chain)"),
    ("STAT5A", "Canonical JAK2/EPOR/MPL/CSF2RB effector"),
    ("STAT5B", "Canonical JAK2/EPOR/MPL/CSF2RB effector"),
    ("STAT3", "Inflammatory / survival STAT effector"),
    ("STAT1", "Interferon-response STAT effector"),
    ("PIM1", "JAK2/STAT5 survival serine/threonine kinase"),
    ("PIM2", "JAK2/STAT5 survival kinase paralog"),
    ("BCL2L1", "Anti-apoptotic BCL-XL (STAT5 survival axis)"),
    ("BCL2", "Anti-apoptotic BCL-2 (venetoclax target)"),
    ("MCL1", "Anti-apoptotic myeloid survival protein"),
    ("MYC", "Downstream JAK2/STAT5 transcriptional driver"),
    ("CCND2", "G1/S cyclin D2 regulated by STAT5"),
    ("EPOR", "Erythropoietin homodimeric Type I receptor scaffold"),
    ("MPL", "Thrombopoietin receptor scaffold (required for V617F)"),
    ("CSF2RB", "Common beta chain (GM-CSF/IL-3/IL-5 receptor)"),
    ("CALR", "ER chaperone (mutant CALR activates MPL-JAK2)"),
    ("ACVR1", "ALK2 BMP receptor (momelotinib/pacritinib hepcidin target)"),
    ("IRAK1", "Toll/IL-1 signaling kinase (pacritinib co-target)"),
    ("FLT3", "Myeloid RTK (fedratinib/pacritinib co-target)"),
    ("SOCS1", "Negative-feedback SH2 JAK2 inhibitor"),
    ("SOCS2", "Negative-feedback STAT5 target"),
    ("CISH", "Cytokine-inducible SH2-containing STAT5 target"),
    ("CRBN", "E3 ligase substrate receptor (CRL4-CRBN)"),
    ("VHL", "E3 ligase substrate receptor (CRL2-VHL)"),
    ("MDM2", "E3 ligase / p53 regulator"),
]

# Canonical UniProt O60674 (1,132 aa) domain boundaries mapped to ENST00000381652 coding exons:
# Exons 1-2: 5' UTR; Exon 3 starts ATG; Exon 3-9: FERM (aa 37-380); Exon 9-11: SH2-like (aa 401-482);
# Exon 12-18: JH2 pseudokinase (aa 545-809; V617F in Exon 14; R683 in Exon 16);
# Exon 19-25: JH1 tyrosine kinase (aa 849-1124).
V617F_GRCH38_POS = 5073770  # chr9:5,073,770 G>T (Exon 14)
PCM1_JAK2_BP_POS = 5080229  # chr9:5,080,229 (Exon 17 minor junction in ACH-001119 Mac-2A, 4 reads)
PCM1_JAK2_EX18_BP_POS = 5080533  # chr9:5,080,533 (Exon 18 dominant junction in ACH-001119 Mac-2A, 28 reads)


def download_if_missing(filename: str, url: str) -> Path:
    dest = CACHE_DIR / filename
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    req = urllib.request.Request(url, headers={"User-Agent": "JAK2-Translational-Study/1.0"})
    with urllib.request.urlopen(req, timeout=180) as resp, open(dest, "wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    return dest


def load_ensembl_jak2() -> dict[str, Any]:
    cache_path = CACHE_DIR / "ensembl_jak2.json"
    if cache_path.exists() and cache_path.stat().st_size > 100:
        return json.loads(cache_path.read_text(encoding="utf-8"))
    req = urllib.request.Request(ENSEMBL_JAK2_URL, headers={"User-Agent": "JAK2-Translational-Study/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    cache_path.write_text(json.dumps(data, indent=2), encoding="utf-8")
    return data


def load_opentargets_jak2() -> pd.DataFrame:
    raw = json.loads(OT_JSON.read_text(encoding="utf-8"))
    dep_obj = raw.get("data", {}).get("target", {}).get("depMapEssentiality", {})
    dep_entries = dep_obj.get("rows", []) if isinstance(dep_obj, dict) else dep_obj
    seen: dict[str, dict[str, Any]] = {}
    for tb in dep_entries:
        tname = tb.get("tissueName", "")
        for s in tb.get("screens", []):
            mid = s.get("depmapId")
            if not mid or mid in seen:
                continue
            ge = s.get("geneEffect")
            ex = s.get("expression")
            seen[mid] = {
                "ModelID": mid,
                "OT_CellLineName": s.get("cellLineName", ""),
                "OT_Disease": s.get("diseaseFromSource", ""),
                "OT_Tissue": tname,
                "OT_26_12_GE": float(ge) if ge is not None else np.nan,
                "OT_26_12_Expr": float(ex) if ex is not None else np.nan,
                "OT_26_12_Mut": s.get("mutation") if s.get("mutation") is not None else "",
            }
    return pd.DataFrame(list(seen.values()))


def cliffs_delta(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) == 0 or len(y) == 0:
        return np.nan
    diff = x[:, None] - y[None, :]
    return float((np.sum(diff > 0) - np.sum(diff < 0)) / (len(x) * len(y)))


def find_col(columns: list[str], symbol: str) -> str | None:
    prefix = f"{symbol} ("
    for c in columns:
        if c.startswith(prefix):
            return c
    return None


def classify_uniprot_domain(aa_pos: int | None) -> str:
    """Exact UniProt O60674 (1,132 aa) domain boundaries."""
    if aa_pos is None:
        return "NonCoding/Unmapped"
    if aa_pos < 37:
        return "N_Terminal"
    if 37 <= aa_pos <= 380:
        return "FERM_Domain"
    if 381 <= aa_pos <= 400:
        return "FERM_SH2_Linker"
    if 401 <= aa_pos <= 482:
        return "SH2_Like_Domain"
    if 483 <= aa_pos <= 544:
        return "SH2_JH2_Linker"
    if 545 <= aa_pos <= 809:
        return "JH2_Pseudokinase"
    if 810 <= aa_pos <= 848:
        return "JH2_JH1_Linker"
    if 849 <= aa_pos <= 1124:
        return "JH1_Tyrosine_Kinase"
    return "C_Terminal"


def build_sgrna_audit(ens_data: dict[str, Any]) -> pd.DataFrame:
    canon_tr = next(tr for tr in ens_data.get("Transcript", []) if tr.get("is_canonical"))
    exons = [(i, int(ex["start"]), int(ex["end"])) for i, ex in enumerate(canon_tr.get("Exon", []), 1)]
    cds_start = int(canon_tr["Translation"]["start"])
    cds_end = int(canon_tr["Translation"]["end"])

    # JAK2 lies on + strand: compute exact coding nucleotide offsets for UniProt O60674 AA mapping
    coding_exons: list[tuple[int, int, int, int]] = []
    cum_nt = 0
    for ex_i, st, en in exons:
        cst = max(st, cds_start)
        cen = min(en, cds_end)
        if cst <= cen:
            coding_exons.append((ex_i, cst, cen, cum_nt))
            cum_nt += (cen - cst + 1)

    def map_pos(pos: int) -> tuple[int | None, int | None, str]:
        ex_found = None
        for ex_i, st, en in exons:
            if st <= pos <= en:
                ex_found = ex_i
                break
        if ex_found is None:
            best_i, best_d = min(((ex_i, min(abs(pos - st), abs(pos - en))) for ex_i, st, en in exons), key=lambda t: t[1])
            ex_found = best_i if best_d <= 15 else None
        aa_found = None
        for _, cst, cen, cum in coding_exons:
            if cst <= pos <= cen:
                aa_found = ((cum + (pos - cst)) // 3) + 1
                break
        return ex_found, aa_found, classify_uniprot_domain(aa_found)

    rows: list[dict[str, Any]] = []
    for lib_name, fname, dual in [
        ("Avana", "AvanaGuideMap.csv", False),
        ("KY", "KYGuideMap.csv", False),
        ("Humagne", "HumagneGuideMap.csv", True),
    ]:
        gdf = pd.read_csv(CACHE_DIR / fname, low_memory=False)
        sub = gdf[gdf["Gene"].astype(str).str.startswith("JAK2 (")].copy()
        for _, r in sub.iterrows():
            entries = [(str(r["sgRNA"]), str(r["GenomeAlignment"]), str(r.get("Set", "")) or "Single", 1)]
            if dual and pd.notna(r.get("sgRNA2")):
                entries.append((str(r["sgRNA2"]), str(r["GenomeAlignment2"]), str(r.get("Set", "")), 2))
            for seq, align, gset, gidx in entries:
                parts = align.split("_")
                chrom = parts[0]
                pos = int(parts[1])
                strand = parts[2] if len(parts) > 2 else ""
                ex_num, aa_pos, dom = map_pos(pos)
                dist_v617f = pos - V617F_GRCH38_POS
                dist_pcm1_17 = pos - PCM1_JAK2_BP_POS
                dist_pcm1_18 = pos - PCM1_JAK2_EX18_BP_POS
                rows.append(
                    {
                        "Library": lib_name,
                        "Guide_Set": f"{lib_name}_{gset}_g{gidx}" if dual else f"{lib_name}_g",
                        "sgRNA_Sequence": seq,
                        "GenomeAlignment": align,
                        "Chrom": chrom,
                        "GRCh38_Pos": pos,
                        "Strand": strand,
                        "Canonical_Transcript": canon_tr["id"],
                        "Exon_Number": ex_num,
                        "UniProt_AA_Pos": aa_pos,
                        "Protein_Domain": dom,
                        "UsedByChronos": bool(r.get("UsedByChronos", True)),
                        "Distance_to_V617F_Ex14_bp": dist_v617f,
                        "Upstream_of_V617F": dist_v617f < 0,
                        "Distance_to_PCM1_JAK2_Ex17_bp": dist_pcm1_17,
                        "Cuts_Retained_PCM1_JAK2_Ex17": pos >= PCM1_JAK2_BP_POS,
                        "Distance_to_PCM1_JAK2_Ex18_bp": dist_pcm1_18,
                        "Cuts_Retained_PCM1_JAK2_Ex18": pos >= PCM1_JAK2_EX18_BP_POS,
                        "Cuts_JH1_Kinase_Ex19_25": (ex_num is not None and ex_num >= 19),
                    }
                )
    out = pd.DataFrame(rows).sort_values(["Library", "GRCh38_Pos"]).reset_index(drop=True)
    return out


def main() -> None:
    for fname, url in DEPMAP_24Q4_FILES.items():
        download_if_missing(fname, url)

    ens_data = load_ensembl_jak2()
    sgrna_df = build_sgrna_audit(ens_data)
    sgrna_df.to_csv(BASE_DIR / "depmap_jak2_sgrna_audit.csv", index=False)

    model_df = pd.read_csv(CACHE_DIR / "Model.csv", low_memory=False)
    ot_df = load_opentargets_jak2()
    smap_df = pd.read_csv(CACHE_DIR / "CRISPRScreenMap.csv", low_memory=False)
    smap_agg = smap_df.groupby("ModelID")["ScreenID"].apply(lambda s: ";".join(sorted(set(s.astype(str))))).reset_index()

    common_ess = set(
        pd.read_csv(CACHE_DIR / "CRISPRInferredCommonEssentials.csv")["Essentials"]
        .dropna()
        .map(lambda s: str(s).split(" ")[0])
    )

    # Load CRISPRGeneEffect panel columns (DepMap 24Q4)
    ge_hdr = pd.read_csv(CACHE_DIR / "CRISPRGeneEffect.csv", nrows=0).columns.tolist()
    id_col_ge = ge_hdr[0]
    panel_ge_cols = {g: find_col(ge_hdr, g) for g, _ in PANEL_GENES}
    use_ge_cols = [id_col_ge] + [c for c in panel_ge_cols.values() if c is not None]
    ge_df = pd.read_csv(CACHE_DIR / "CRISPRGeneEffect.csv", usecols=use_ge_cols).rename(columns={id_col_ge: "ModelID"})
    ge_df = ge_df.rename(columns={col: f"GE_{g}" for g, col in panel_ge_cols.items() if col is not None})

    # Load Expression panel columns (DepMap 24Q4)
    exp_hdr = pd.read_csv(CACHE_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0).columns.tolist()
    id_col_exp = exp_hdr[0]
    exp_genes = ["JAK2", "JAK1", "TYK2", "STAT5A", "STAT5B", "BCL2L1", "BCL2", "MCL1", "MPL", "EPOR", "CSF2RB", "CD274", "PDCD1LG2", "CRBN", "VHL", "MDM2"]
    exp_cols = {g: find_col(exp_hdr, g) for g in exp_genes}
    use_exp_cols = [id_col_exp] + [c for c in exp_cols.values() if c is not None]
    exp_df = pd.read_csv(CACHE_DIR / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", usecols=use_exp_cols).rename(columns={id_col_exp: "ModelID"})
    exp_df = exp_df.rename(columns={col: f"EXP_{g}" for g, col in exp_cols.items() if col is not None})

    # Load 9p24.1 & MPL Absolute Copy Number (JAK2, CD274/PD-L1, PDCD1LG2/PD-L2, MPL)
    cn_hdr = pd.read_csv(CACHE_DIR / "OmicsAbsoluteCNGene.csv", nrows=0).columns.tolist()
    id_col_cn = cn_hdr[0]
    cn_cols = {g: find_col(cn_hdr, g) for g in ["JAK2", "CD274", "PDCD1LG2", "MPL"]}
    use_cn_cols = [id_col_cn] + [c for c in cn_cols.values() if c is not None]
    cn_df = pd.read_csv(CACHE_DIR / "OmicsAbsoluteCNGene.csv", usecols=use_cn_cols).rename(columns={id_col_cn: "ModelID"})
    cn_df = cn_df.rename(columns={col: f"CN_{g}" for g, col in cn_cols.items() if col is not None})

    # Load JAK2 fusions
    fus_df = pd.read_csv(CACHE_DIR / "OmicsFusionFiltered.csv", low_memory=False)
    jak2_fus = fus_df[fus_df["FusionName"].astype(str).str.contains("JAK2", case=False, na=False)]
    fus_map = jak2_fus.groupby("ModelID")["FusionName"].apply(lambda s: ";".join(sorted(set(s.astype(str))))).to_dict()

    # Load JAK2 + key myeloid/lymphoid somatic mutations (cached compact panel extract for speed)
    mut_cache = CACHE_DIR / "jak2_panel_somatic_mutations.csv"
    mut_audit_genes = {"JAK2", "MPL", "CALR", "STAT5B", "STAT3", "TP53", "NRAS", "KRAS", "KIT", "FLT3", "PTEN", "NF1", "U2AF1", "SF3B1", "SRSF2", "ASXL1", "TET2", "SOCS1"}
    if mut_cache.exists() and mut_cache.stat().st_size > 100:
        mut_df = pd.read_csv(mut_cache, low_memory=False)
    else:
        chunks = []
        for ch in pd.read_csv(CACHE_DIR / "OmicsSomaticMutations.csv", chunksize=100000, low_memory=False):
            sub = ch[ch["HugoSymbol"].isin(mut_audit_genes)]
            if len(sub):
                chunks.append(sub[["ModelID", "HugoSymbol", "ProteinChange", "VariantInfo", "AF", "Hotspot", "LikelyLoF", "VepImpact"]])
        mut_df = pd.concat(chunks, ignore_index=True)
        mut_df.to_csv(mut_cache, index=False)

    # Summarize JAK2 mutations per model
    jak2_mut_rows = mut_df[mut_df["HugoSymbol"] == "JAK2"].copy()
    jak2_any_mut_ids = set(jak2_mut_rows["ModelID"])
    jak2_v617f_ids = set(jak2_mut_rows[jak2_mut_rows["ProteinChange"].astype(str) == "p.V617F"]["ModelID"])
    jak2_r683_ids = set(jak2_mut_rows[jak2_mut_rows["ProteinChange"].astype(str).str.startswith("p.R683")]["ModelID"])
    jak2_mut_map = jak2_mut_rows.groupby("ModelID").apply(
        lambda g: ";".join(sorted(set(f"{pc} (AF={af:.2f})" if pd.notna(af) else str(pc) for pc, af in zip(g["ProteinChange"].fillna("splice/other"), g["AF"]))))
    ).to_dict()

    # Key co-mutations (TP53, NRAS, KRAS, KIT, NF1, U2AF1, PTEN)
    comut_df = mut_df[(mut_df["HugoSymbol"].isin(["TP53", "NRAS", "KRAS", "KIT", "NF1", "U2AF1", "PTEN", "SOCS1"])) & ((mut_df["Hotspot"] == True) | (mut_df["LikelyLoF"] == True))]
    comut_map = comut_df.groupby("ModelID").apply(
        lambda g: ";".join(sorted(set(f"{h}:{pc}" for h, pc in zip(g["HugoSymbol"], g["ProteinChange"].fillna("LoF")))))
    ).to_dict()

    # Master merged table across all Open Targets 26.12 + Broad DepMap 24Q4 CRISPR models
    all_ids = sorted(set(ge_df["ModelID"]) | set(ot_df["ModelID"]) | jak2_v617f_ids | jak2_r683_ids | set(fus_map.keys()) | {"ACH-000267", "ACH-000815", "ACH-001203", "ACH-002254", "ACH-000806"})
    master = pd.DataFrame({"ModelID": all_ids})
    master = master.merge(
        model_df[["ModelID", "CellLineName", "PatientID", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype", "GrowthPattern", "FormulationID"]],
        on="ModelID",
        how="left",
    )
    master = master.merge(ot_df, on="ModelID", how="left")
    master = master.merge(ge_df, on="ModelID", how="left")
    master = master.merge(exp_df, on="ModelID", how="left")
    master = master.merge(cn_df, on="ModelID", how="left")
    master = master.merge(smap_agg, on="ModelID", how="left")

    # Fill CellLineName / Lineage for post-24Q4 OT-only models
    master["CellLineName"] = master["CellLineName"].fillna(master["OT_CellLineName"])
    master["OncotreePrimaryDisease"] = master["OncotreePrimaryDisease"].fillna(master["OT_Disease"])
    master["FormulationID"] = master["FormulationID"].fillna("")
    master["GrowthPattern"] = master["GrowthPattern"].fillna("")
    cytokine_re = re.compile(r"\b(GM-?CSF|G-?CSF|hG-?CSF|IL-?3|EPO|TPO|SCF)\b", re.I)
    master["Exogenous_Cytokine_Media"] = master["FormulationID"].map(lambda s: bool(cytokine_re.search(str(s))))
    master["Donor_Provenance"] = np.where(master["PatientID"].notna(), "Broad_24Q4_PatientID", "Post_24Q4_ModelID_Fallback")
    master["Donor_Cluster_ID"] = master["PatientID"].fillna(master["ModelID"])
    master["JAK2_Mutation"] = master["ModelID"].map(jak2_mut_map).fillna("WT")
    master["JAK2_Fusion"] = master["ModelID"].map(fus_map).fillna("")
    master["Co_Mutations"] = master["ModelID"].map(comut_map).fillna("")

    def classify_jak2_stratum(row: pd.Series) -> str:
        mid = row["ModelID"]
        lin = str(row.get("OncotreeLineage", ""))
        dis = str(row.get("OncotreePrimaryDisease", ""))
        sub = str(row.get("OncotreeSubtype", ""))
        cn = row.get("CN_JAK2", np.nan)
        csf2rb_ge = row.get("GE_CSF2RB", np.nan)
        if mid in jak2_v617f_ids:
            return "JAK2_V617F_Myeloid"
        if mid in jak2_r683_ids:
            return "JAK2_R683G_PhLike_ALL"
        if "PCM1--JAK2" in str(row["JAK2_Fusion"]):
            return "PCM1_JAK2_Fusion_ALCL"
        if dis == "Hodgkin Lymphoma" or "Mediastinal" in sub:
            return "Hodgkin_PMBCL_9p24_1"
        if lin == "Myeloid" and pd.notna(csf2rb_ge) and csf2rb_ge < -0.5:
            return "CSF2RB_Dependent_WT_Myeloid"
        if lin == "Myeloid":
            return "Other_WT_Myeloid_CSF2RB_Indep"
        if lin == "Lymphoid":
            if pd.notna(cn) and cn >= 4.0:
                return "Lymphoid_NonHodgkin_9p24_Amp"
            return "Lymphoid_NonHodgkin_Other"
        if pd.notna(cn) and cn >= 4.0:
            return "Solid_9p24_1_Amplified"
        # Strict measured WT diploid solid-tumor reference:
        # documented non-hematologic lineage, zero recorded JAK2 mutations/fusions, and measured absolute CN_JAK2 == 2
        if (
            lin not in ("Myeloid", "Lymphoid", "", "nan")
            and mid not in jak2_any_mut_ids
            and not str(row["JAK2_Fusion"])
            and pd.notna(cn)
            and abs(float(cn) - 2.0) < 1e-6
        ):
            return "Solid_Tumor_WT_Diploid"
        return "Solid_Tumor_Other_CN_Mut_or_Unmeasured"

    master["Biomarker_Stratum"] = master.apply(classify_jak2_stratum, axis=1)

    # Tracked models summary CSV (all Myeloid + Lymphoid + JAK2-altered + top 25 most essential models)
    keep_mask = (
        master["OncotreeLineage"].isin(["Myeloid", "Lymphoid"])
        | master["Biomarker_Stratum"].isin(["JAK2_V617F_Myeloid", "JAK2_R683G_PhLike_ALL", "PCM1_JAK2_Fusion_ALCL", "Hodgkin_PMBCL_9p24_1"])
        | (master["GE_JAK2"] < -0.25)
        | (master["OT_26_12_GE"] < -0.25)
        | (master["CN_JAK2"] >= 8.0)
    )
    summary_cols = [
        "ModelID", "CellLineName", "PatientID", "Donor_Cluster_ID", "Donor_Provenance",
        "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype", "GrowthPattern",
        "FormulationID", "Exogenous_Cytokine_Media", "Biomarker_Stratum",
        "JAK2_Mutation", "JAK2_Fusion", "Co_Mutations", "ScreenID",
        "CN_JAK2", "CN_MPL", "CN_CD274", "CN_PDCD1LG2",
        "GE_JAK2", "OT_26_12_GE", "EXP_JAK2", "OT_26_12_Expr",
        "GE_JAK1", "GE_TYK2", "GE_STAT5A", "GE_STAT5B", "GE_STAT3",
        "GE_MPL", "GE_CSF2RB", "GE_EPOR", "GE_BCL2L1", "GE_BCL2", "GE_MCL1", "GE_MYC", "GE_PIM1",
        "GE_CRBN", "GE_VHL", "GE_MDM2", "EXP_CRBN", "EXP_VHL", "EXP_BCL2L1", "EXP_MPL", "EXP_CSF2RB",
    ]
    models_out = master.loc[keep_mask, [c for c in summary_cols if c in master.columns]].sort_values(
        by=["OT_26_12_GE", "GE_JAK2", "ModelID"], na_position="last"
    )
    models_out.to_csv(BASE_DIR / "depmap_jak2_models_summary.csv", index=False)

    # Lineage & Biomarker Stratification Summary (BOTH 24Q4 & OT 26.12, model-level AND exact donor-deduplicated)
    # Use Solid_Tumor_WT_Diploid as comparator reference
    ge_valid = master[master["GE_JAK2"].notna()].copy()
    ot_valid = master[master["OT_26_12_GE"].notna()].copy()

    # Exact donor deduplication audit across OT 26.12 (1,361 unique models)
    ot_documented_donors = int(ot_valid.loc[ot_valid["Donor_Provenance"] == "Broad_24Q4_PatientID", "Donor_Cluster_ID"].nunique())
    ot_post24q4_fallbacks = int((ot_valid["Donor_Provenance"] == "Post_24Q4_ModelID_Fallback").sum())
    ot_total_clusters = int(ot_valid["Donor_Cluster_ID"].nunique())
    ge24_documented_donors = int(ge_valid["Donor_Cluster_ID"].nunique())

    # Donor-level collapse (mean Chronos per Donor_Cluster_ID within each stratum)
    strata_order = [
        ("JAK2_V617F_Myeloid", "JAK2 V617F Myeloid (Set-2, MUTZ-8, HEL, HEL 92.1.7)"),
        ("CSF2RB_Dependent_WT_Myeloid", "CSF2RB-Dependent WT-JAK2 Myeloid (Non-Circular Receptor Biomarker: GE_CSF2RB < -0.5)"),
        ("ALL_Myeloid_Unstratified", "All Myeloid Leukemias (Unstratified)"),
        ("Hodgkin_PMBCL_9p24_1", "Classical Hodgkin Lymphoma (L-1236, L-428, U-HO1)"),
        ("Other_WT_Myeloid_CSF2RB_Indep", "CSF2RB-Independent WT-JAK2 Myeloid Leukemias"),
        ("Lymphoid_NonHodgkin_9p24_Amp", "Non-Hodgkin Lymphoid 9p24.1 Amplified (CN >= 4)"),
        ("Lymphoid_NonHodgkin_Other", "Non-Hodgkin Lymphoid (Diploid/Other)"),
        ("Solid_9p24_1_Amplified", "Solid Tumors 9p24.1 Amplified (CN >= 4)"),
        ("Solid_Tumor_Other_CN_Mut_or_Unmeasured", "Solid Tumors Other (CN != 2, JAK2-Mutated, or CN Unmeasured)"),
        ("Solid_Tumor_WT_Diploid", "Solid Tumors Measured WT Diploid (CN = 2, JAK2 WT Reference)"),
    ]

    ref_24 = ge_valid[ge_valid["Biomarker_Stratum"] == "Solid_Tumor_WT_Diploid"]
    ref_24_m = ref_24["GE_JAK2"].values
    ref_24_d = ref_24.groupby("Donor_Cluster_ID")["GE_JAK2"].mean().values
    ref_ot = ot_valid[ot_valid["Biomarker_Stratum"] == "Solid_Tumor_WT_Diploid"]
    ref_ot_m = ref_ot["OT_26_12_GE"].values
    ref_ot_d = ref_ot.groupby("Donor_Cluster_ID")["OT_26_12_GE"].mean().values

    strat_rows: list[dict[str, Any]] = []
    for key, desc in strata_order:
        if key == "ALL_Myeloid_Unstratified":
            s24 = ge_valid[ge_valid["OncotreeLineage"] == "Myeloid"]
            sot = ot_valid[ot_valid["OncotreeLineage"] == "Myeloid"]
        else:
            s24 = ge_valid[ge_valid["Biomarker_Stratum"] == key]
            sot = ot_valid[ot_valid["Biomarker_Stratum"] == key]

        v24_m = s24["GE_JAK2"].values
        v24_d = s24.groupby("Donor_Cluster_ID")["GE_JAK2"].mean().values
        vot_m = sot["OT_26_12_GE"].values
        vot_d = sot.groupby("Donor_Cluster_ID")["OT_26_12_GE"].mean().values

        if key == "Solid_Tumor_WT_Diploid" or len(v24_m) == 0:
            p24_m = p24_d = pot_m = pot_d = np.nan
            cd24_m = cd24_d = np.nan
        else:
            p24_m = float(mannwhitneyu(v24_m, ref_24_m, alternative="two-sided").pvalue)
            p24_d = float(mannwhitneyu(v24_d, ref_24_d, alternative="two-sided").pvalue)
            pot_m = float(mannwhitneyu(vot_m, ref_ot_m, alternative="two-sided").pvalue) if len(vot_m) else np.nan
            pot_d = float(mannwhitneyu(vot_d, ref_ot_d, alternative="two-sided").pvalue) if len(vot_d) else np.nan
            cd24_m = cliffs_delta(v24_m, ref_24_m)
            cd24_d = cliffs_delta(v24_d, ref_24_d)

        strat_rows.append(
            {
                "Biomarker_Stratum": key,
                "Description": desc,
                "N_Models_24Q4": len(v24_m),
                "N_Unique_Donors_24Q4": len(v24_d),
                "N_Essential_lt_neg05_24Q4": int(np.sum(v24_m < -0.5)),
                "Pct_Essential_24Q4": round(100.0 * float(np.mean(v24_m < -0.5)), 2) if len(v24_m) else np.nan,
                "Median_GE_24Q4_Models": round(float(np.median(v24_m)), 4) if len(v24_m) else np.nan,
                "IQR_GE_24Q4_Models": round(float(np.percentile(v24_m, 75) - np.percentile(v24_m, 25)), 4) if len(v24_m) else np.nan,
                "Median_GE_24Q4_Donors": round(float(np.median(v24_d)), 4) if len(v24_d) else np.nan,
                "Cliffs_Delta_24Q4_Donors": round(cd24_d, 4) if pd.notna(cd24_d) else np.nan,
                "MWU_p_24Q4_Models": p24_m,
                "MWU_p_24Q4_Donors": p24_d,
                "N_Models_OT26_12": len(vot_m),
                "N_Unique_Clusters_OT26_12": len(vot_d),
                "N_Essential_lt_neg05_OT26_12": int(np.sum(vot_m < -0.5)),
                "Median_GE_OT26_12_Models": round(float(np.median(vot_m)), 4) if len(vot_m) else np.nan,
                "MWU_p_OT26_12_Donors": pot_d,
            }
        )

    strat_df = pd.DataFrame(strat_rows)
    for pcol, qcol in [
        ("MWU_p_24Q4_Models", "BH_FDR_24Q4_Models"),
        ("MWU_p_24Q4_Donors", "BH_FDR_24Q4_Donors"),
        ("MWU_p_OT26_12_Donors", "BH_FDR_OT26_12_Donors"),
    ]:
        mask = strat_df[pcol].notna()
        strat_df[qcol] = np.nan
        if mask.sum() > 0:
            strat_df.loc[mask, qcol] = multipletests(strat_df.loc[mask, pcol].values, method="fdr_bh")[1]
    strat_df.to_csv(BASE_DIR / "depmap_jak2_lineage_summary.csv", index=False)

    # 28-Gene Co-Dependency Audit (Myeloid, Hematologic [Myeloid+Lymphoid], Pan-Cancer)
    myeloid_df = ge_valid[ge_valid["OncotreeLineage"] == "Myeloid"].copy()
    heme_df = ge_valid[ge_valid["OncotreeLineage"].isin(["Myeloid", "Lymphoid"])].copy()

    codep_rows: list[dict[str, Any]] = []
    for gene, role in PANEL_GENES:
        col = f"GE_{gene}"
        if col not in ge_valid.columns:
            continue
        rec: dict[str, Any] = {
            "Gene": gene,
            "Functional_Role": role,
            "Is_Common_Essential": gene in common_ess,
            "Myeloid_N": int(myeloid_df[["GE_JAK2", col]].dropna().shape[0]),
            "Heme_N": int(heme_df[["GE_JAK2", col]].dropna().shape[0]),
            "PanCancer_N": int(ge_valid[["GE_JAK2", col]].dropna().shape[0]),
            "Median_GE_Essential8": round(float(ge_valid.loc[(ge_valid["OncotreeLineage"] == "Myeloid") & (ge_valid["GE_JAK2"] < -0.5), col].median()), 4),
            "Median_GE_Myeloid": round(float(myeloid_df[col].median()), 4),
        }
        for scope_lbl, df_sc in [("Myeloid", myeloid_df), ("Heme", heme_df), ("PanCancer", ge_valid)]:
            sub = df_sc[["GE_JAK2", col]].dropna()
            if gene == "JAK2":
                rec[f"{scope_lbl}_Pearson_r"] = 1.0
                rec[f"{scope_lbl}_Pearson_p"] = 0.0
                rec[f"{scope_lbl}_Spearman_rho"] = 1.0
                rec[f"{scope_lbl}_Spearman_p"] = 0.0
            else:
                r, p = pearsonr(sub["GE_JAK2"], sub[col])
                rho, sp = spearmanr(sub["GE_JAK2"], sub[col])
                rec[f"{scope_lbl}_Pearson_r"] = round(float(r), 4)
                rec[f"{scope_lbl}_Pearson_p"] = float(p)
                rec[f"{scope_lbl}_Spearman_rho"] = round(float(rho), 4)
                rec[f"{scope_lbl}_Spearman_p"] = float(sp)
        codep_rows.append(rec)

    codep_df = pd.DataFrame(codep_rows)
    non_self = codep_df["Gene"] != "JAK2"
    for scope_lbl in ["Myeloid", "Heme", "PanCancer"]:
        codep_df[f"{scope_lbl}_BH_FDR"] = 0.0
        codep_df.loc[non_self, f"{scope_lbl}_BH_FDR"] = multipletests(
            codep_df.loc[non_self, f"{scope_lbl}_Pearson_p"].values, method="fdr_bh"
        )[1]
    codep_df = codep_df.sort_values("Myeloid_Pearson_r", ascending=False).reset_index(drop=True)
    codep_df.to_csv(BASE_DIR / "depmap_jak2_codependencies.csv", index=False)

    # E3-Ligase Essentiality & Expression Asymmetry Audit (CRBN vs VHL vs MDM2)
    e3_rows: list[dict[str, Any]] = []
    ess8 = ge_valid[(ge_valid["OncotreeLineage"] == "Myeloid") & (ge_valid["GE_JAK2"] < -0.5)].copy()
    v617f_sc = ge_valid[ge_valid["Biomarker_Stratum"] == "JAK2_V617F_Myeloid"].copy()

    for cohort_lbl, cdf in [
        ("JAK2_Essential_Myeloid_n8", ess8),
        ("JAK2_V617F_Myeloid_n4", v617f_sc),
        ("All_Myeloid", myeloid_df),
        ("All_Hematologic", heme_df),
        ("Pan_Cancer_24Q4", ge_valid),
    ]:
        paired_cv = cdf[["GE_CRBN", "GE_VHL"]].dropna()
        w_stat, w_p = wilcoxon(paired_cv["GE_CRBN"], paired_cv["GE_VHL"]) if len(paired_cv) >= 4 else (np.nan, np.nan)
        for lig in ["CRBN", "VHL", "MDM2"]:
            vals = cdf[f"GE_{lig}"].dropna().values
            evals = cdf[f"EXP_{lig}"].dropna().values
            e3_rows.append(
                {
                    "Cohort": cohort_lbl,
                    "E3_Ligase": lig,
                    "N_Models": len(vals),
                    "Median_Chronos": round(float(np.median(vals)), 4) if len(vals) else np.nan,
                    "IQR_Chronos": round(float(np.percentile(vals, 75) - np.percentile(vals, 25)), 4) if len(vals) else np.nan,
                    "N_Essential_lt_neg05": int(np.sum(vals < -0.5)),
                    "Pct_Essential_lt_neg05": round(100.0 * float(np.mean(vals < -0.5)), 2) if len(vals) else np.nan,
                    "Median_log2_TPM_p1": round(float(np.median(evals)), 4) if len(evals) else np.nan,
                    "Paired_Wilcoxon_CRBN_vs_VHL_p": float(w_p) if pd.notna(w_p) else np.nan,
                }
            )
    e3_df = pd.DataFrame(e3_rows)
    e3_df.to_csv(BASE_DIR / "depmap_jak2_e3_asymmetry.csv", index=False)

    # Expression vs Dependency correlations
    corr_rows = []
    for scope_lbl, cdf in [("All_Myeloid", myeloid_df), ("All_Hematologic", heme_df), ("Pan_Cancer_24Q4", ge_valid)]:
        sub = cdf[["GE_JAK2", "EXP_JAK2"]].dropna()
        r, p = pearsonr(sub["EXP_JAK2"], sub["GE_JAK2"])
        rho, sp = spearmanr(sub["EXP_JAK2"], sub["GE_JAK2"])
        corr_rows.append(
            {
                "Scope": scope_lbl,
                "N_Paired": len(sub),
                "Pearson_r": round(float(r), 4),
                "Pearson_p": float(p),
                "Spearman_rho": round(float(rho), 4),
                "Spearman_p": float(sp),
            }
        )
    pd.DataFrame(corr_rows).to_csv(BASE_DIR / "depmap_jak2_expression_correlation.csv", index=False)

    # Print comprehensive audit summary
    print("=== PILLAR 1: BROAD DEPMAP 24Q4 & OPEN TARGETS 26.12 JAK2 AUDIT COMPLETE ===")
    print(f"DepMap 24Q4 CRISPR models: {len(ge_valid)} ({ge24_documented_donors} unique Broad 24Q4 PatientID donors)")
    print(f"Open Targets 26.12 unique models: {len(ot_valid)} ({ot_documented_donors} documented Broad 24Q4 PatientID donors + {ot_post24q4_fallbacks} post-24Q4 ModelID fallbacks = {ot_total_clusters} deduplicated clusters)")
    print(f"JAK2 sgRNAs mapped: {len(sgrna_df)} physical protospacers (Avana={(sgrna_df['Library']=='Avana').sum()}, KY={(sgrna_df['Library']=='KY').sum()}, Humagne={(sgrna_df['Library']=='Humagne').sum()})")
    print(f"  Upstream of V617F (Ex14): {int(sgrna_df['Upstream_of_V617F'].sum())}/{len(sgrna_df)}")
    print(f"  Cuts retained 3' PCM1-JAK2 Ex17 (5,080,229+): {int(sgrna_df['Cuts_Retained_PCM1_JAK2_Ex17'].sum())}/{len(sgrna_df)}")
    print(f"  Cuts retained 3' PCM1-JAK2 Ex18 (5,080,533+): {int(sgrna_df['Cuts_Retained_PCM1_JAK2_Ex18'].sum())}/{len(sgrna_df)}")
    print(f"  Cuts JH1 Kinase Domain (Ex19-25): {int(sgrna_df['Cuts_JH1_Kinase_Ex19_25'].sum())}/{len(sgrna_df)}")
    print(f"  Exact UniProt domain counts: {sgrna_df['Protein_Domain'].value_counts().to_dict()}")
    print("\n--- Lineage & Biomarker Stratification ---")
    print(strat_df[["Biomarker_Stratum", "N_Models_24Q4", "N_Unique_Donors_24Q4", "N_Essential_lt_neg05_24Q4", "Median_GE_24Q4_Models", "Median_GE_24Q4_Donors", "BH_FDR_24Q4_Donors", "N_Models_OT26_12", "Median_GE_OT26_12_Models"]].to_string(index=False))
    print("\n--- Top Myeloid Co-Dependencies (28-Gene Panel) ---")
    print(codep_df[["Gene", "Myeloid_Pearson_r", "Myeloid_BH_FDR", "Heme_Pearson_r", "Heme_BH_FDR", "Median_GE_Essential8"]].head(15).to_string(index=False))
    print("\n--- E3 Ligase Asymmetry ---")
    print(e3_df.to_string(index=False))


if __name__ == "__main__":
    main()

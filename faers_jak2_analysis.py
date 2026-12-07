#!/usr/bin/env python3
"""27-Quarter Official FDA FAERS ASCII QDE Pharmacovigilance (2020Q1-2026Q3) &
Verbatim 2026 NIH DailyMed SPL XML Audit Across All Four FDA-Approved Oncology
JAK2 Inhibitors (Oral JAKAFI/Ruxolitinib, INREBIC/Fedratinib, VONJO/Pacritinib,
and OJJAARA/Momelotinib) with Explicit Topical OPZELURA & GVHD Segregation.

Methodological Rigor:
  - Streams all 27 official FDA FAERS ASCII Quarterly Data Extract (QDE) ZIPs (2020Q1-2026Q3).
  - Global case-level deduplication by latest (caseversion, fda_dt, primaryid).
  - Strict FDA DELET purge matching "DELET" in member name across all 27 ZIPs
    (purging 60,429 FDA-deleted cases -> canonical N = 9,779,939 unique surviving cases).
  - Explicitly excludes ROLE_COD == 'DN' (Drug Not Administered).
  - Enforces explicit INDI_DRUG_SEQ-to-Primary-Suspect (PS) DRUG_SEQ linkage.
  - Segregates oral JAKAFI (MPN_Myelofibrosis_PV_Only vs GVHD_Only) from topical
    OPZELURA cream (brand + dosage form + route + dermatology hierarchy, explicitly
    detecting and auditing the 2025-2026 FAERS JAKAFI/JAKAVI route='TOPICAL' coding
    artifact with strict route-concordant sensitivity analysis) using word-bounded (\b)
    mutually disjoint indication regexes with zero vitiligo/dermatitis leakage.
  - Computes ROR (95% CI), PRR, WHO-UMC Norén IC & IC025, two-sided Fisher exact p
    + BH-FDR, and strictly disjoint (0-overlap) head-to-head ORs across purified
    MedDRA clusters (separating strict Wernicke PT, strict diarrhea, strict named
    withdrawal PTs excluding splenomegaly, NMSC excluding melanoma, and secondary
    lymphoma vs AML transformation).
  - Computes SIGNED THER start-date deltas (comed_start - jak2i_start in days),
    interval-overlap verification (including strict two-complete-interval overlap
    and non-overlapping subset rates) for fluconazole, pure azole inhibitors, broad
    CYP3A4 inhibitors (azoles + clarithromycin + ritonavir/Paxlovid), and
    anticoagulants, benchmarked transparently against statin & levothyroxine
    negative controls across all tested endpoints.
  - Downloads and parses verbatim June-July 2026 NIH DailyMed SPL XML labels for
    JAKAFI, INREBIC, VONJO, OJJAARA, and OPZELURA (asserting non-empty setId &
    versionNumber).
"""

from __future__ import annotations

import datetime as dt
import json
import math
import re
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

BASE_DIR = Path(__file__).resolve().parent
FAERS_ZIP_DIR = BASE_DIR / ".cache" / "faers_zips"
DAILYMED_DIR = BASE_DIR / ".cache" / "dailymed"
FAERS_ZIP_DIR.mkdir(parents=True, exist_ok=True)
DAILYMED_DIR.mkdir(parents=True, exist_ok=True)

QUARTERS = [
    f"{yr}q{q}"
    for yr in range(2020, 2027)
    for q in range(1, 5)
    if not (yr == 2026 and q == 4)
]

FDA_QDE_URL_TMPL = "https://fis.fda.gov/content/Exports/faers_ascii_{q}.zip"

# Verified June-July 2026 NIH DailyMed SPL setIds (Effective_Time: 20260630-20260730)
DAILYMED_LABELS: dict[str, tuple[str, str]] = {
    "ruxolitinib_oral": ("JAKAFI", "f1c82580-87ae-11e0-bc84-0002a5d5c51b"),
    "fedratinib": ("INREBIC", "f0f55a2a-4e0c-4cba-8571-03e1424486d7"),
    "pacritinib": ("VONJO", "4b5ab444-0e1a-4984-99db-76ad11a298ee"),
    "momelotinib": ("OJJAARA", "4a672fd1-eb7b-4aa9-9b23-845e4b5dc400"),
    "ruxolitinib_topical": ("OPZELURA", "24da5509-6631-4795-9d42-273faecd08e7"),
}

# Drug, brand, route, and dosage-form patterns (normalized uppercase)
RUX_ANY_RE = re.compile(r"\b(RUXOLITINIB|JAKAFI|JAKAVI|OPZELURA|INCB018424|INC424)\b")
OPZELURA_BRAND_RE = re.compile(r"\bOPZELURA\b")
ORAL_BRAND_RE = re.compile(r"\b(JAKAFI|JAKAVI)\b")
TOPICAL_ROUTE_RE = re.compile(r"\b(TOPICAL|CUTANEOUS|TRANSDERMAL|DERMAL|CREAM|OINTMENT|LOTION|SKIN)\b")
ORAL_ROUTE_RE = re.compile(r"\b(ORAL|ORAL USE|PER OS)\b")
TOPICAL_FORM_TEXT_RE = re.compile(r"(?:\b(CREAM|OINTMENT|TOPICAL|LOTION)\b|(?<!\w)1\.5%(?!\w))")
ORAL_FORM_TEXT_RE = re.compile(r"\b(TABLET|CAPSULE|ORAL SOLUTION|ORAL SUSPENSION)\b")

JAK2_OTHER_PATTERNS: dict[str, re.Pattern[str]] = {
    "fedratinib": re.compile(r"\b(FEDRATINIB|INREBIC|TG101348|SAR302503)\b"),
    "pacritinib": re.compile(r"\b(PACRITINIB|VONJO|SB1518)\b"),
    "momelotinib": re.compile(r"\b(MOMELOTINIB|OJJAARA|OMJJARA|CYT387|GS-0387)\b"),
}

CONCOMITANT_PATTERNS: dict[str, re.Pattern[str]] = {
    "broad_cyp3a4_inhib": re.compile(
        r"\b(FLUCONAZOLE|DIFLUCAN|POSACONAZOLE|NOXAFIL|VORICONAZOLE|VFEND|"
        r"ITRACONAZOLE|SPORANOX|KETOCONAZOLE|CLARITHROMYCIN|BIAXIN|RITONAVIR|PAXLOVID|NIRMATRELVIR)\b"
    ),
    "pure_azole_inhib": re.compile(
        r"\b(FLUCONAZOLE|DIFLUCAN|POSACONAZOLE|NOXAFIL|VORICONAZOLE|VFEND|"
        r"ITRACONAZOLE|SPORANOX|KETOCONAZOLE)\b"
    ),
    "fluconazole": re.compile(r"\b(FLUCONAZOLE|DIFLUCAN)\b"),
    "strong_azole": re.compile(r"\b(POSACONAZOLE|NOXAFIL|VORICONAZOLE|VFEND|ITRACONAZOLE|SPORANOX|KETOCONAZOLE)\b"),
    "anticoag_antiplatelet": re.compile(
        r"\b(APIXABAN|ELIQUIS|RIVAROXABAN|XARELTO|WARFARIN|COUMADIN|DABIGATRAN|PRADAXA|"
        r"EDOXABAN|SAVAYSA|ENOXAPARIN|LOVENOX|HEPARIN|CLOPIDOGREL|PLAVIX|PRASUGREL|TICAGRELOR|"
        r"ASPIRIN|ACETYLSALICYLIC ACID)\b"
    ),
    "anticoag_only": re.compile(
        r"\b(APIXABAN|ELIQUIS|RIVAROXABAN|XARELTO|WARFARIN|COUMADIN|DABIGATRAN|PRADAXA|EDOXABAN|ENOXAPARIN)\b"
    ),
    "statin_negctrl": re.compile(r"\b(ATORVASTATIN|LIPITOR|ROSUVASTATIN|CRESTOR|SIMVASTATIN|ZOCOR|PRAVASTATIN)\b"),
    "levothyroxine_negctrl": re.compile(r"\b(LEVOTHYROXINE|SYNTHROID|EUTHYROX|LEVOXYL)\b"),
}

# Strictly word-bounded (\b), mutually disjoint indication regexes
MPN_INDI_RE = re.compile(
    r"\b("
    r"MYELOFIBROSIS|PRIMARY MYELOFIBROSIS|SECONDARY MYELOFIBROSIS|"
    r"POST-POLYCYTHAEMIA VERA MYELOFIBROSIS|POST-POLYCYTHEMIA VERA MYELOFIBROSIS|"
    r"POST-ESSENTIAL THROMBOCYTHAEMIA MYELOFIBROSIS|POST-ESSENTIAL THROMBOCYTHEMIA MYELOFIBROSIS|"
    r"POLYCYTHAEMIA VERA|POLYCYTHEMIA VERA|"
    r"ESSENTIAL THROMBOCYTHAEMIA|ESSENTIAL THROMBOCYTHEMIA|"
    r"MYELOPROLIFERATIVE NEOPLASM|MYELOPROLIFERATIVE DISORDER|CHRONIC MYELOPROLIFERATIVE|"
    r"MYELOID METAPLASIA|AGNOGENIC MYELOID METAPLASIA"
    r")\b"
)
GVHD_INDI_RE = re.compile(
    r"\b(GRAFT VERSUS HOST|GRAFT-VERSUS-HOST|GVHD|AGVHD|CGVHD|ACUTE GRAFT VERSUS HOST|CHRONIC GRAFT VERSUS HOST)\b"
)
DERM_INDI_RE = re.compile(
    r"\b(VITILIGO|ATOPIC DERMATITIS|DERMATITIS ATOPIC|ECZEMA|ALOPECIA|PSORIASIS|LICHEN PLANUS|PRURIGO|HIDRADENITIS|SEBORRHOEIC DERMATITIS)\b"
)

# 20 Mechanistically Grounded MedDRA PT Clusters (including purified narrow/strict single-PT clusters)
AE_CLUSTERS: dict[str, set[str]] = {
    "Wernicke_Encephalopathy_Thiamine": {
        "WERNICKE'S ENCEPHALOPATHY",
        "ENCEPHALOPATHY",
        "THIAMINE DEFICIENCY",
        "VITAMIN B1 DEFICIENCY",
        "METABOLIC ENCEPHALOPATHY",
        "TOXIC ENCEPHALOPATHY",
        "CONFUSIONAL STATE",
        "ATAXIA",
        "OPHTHALMOPLEGIA",
        "NYSTAGMUS",
    },
    "Wernicke_Thiamine_Composite": {
        "WERNICKE'S ENCEPHALOPATHY",
        "THIAMINE DEFICIENCY",
        "VITAMIN B1 DEFICIENCY",
    },
    "Wernicke_Encephalopathy_Exact": {
        "WERNICKE'S ENCEPHALOPATHY",
    },
    "Herpes_Zoster_Opportunistic_Infection": {
        "HERPES ZOSTER",
        "HERPES ZOSTER DISSEMINATED",
        "HERPES ZOSTER OPHTHALMIC",
        "OPHTHALMIC HERPES ZOSTER",
        "HERPES ZOSTER MENINGITIS",
        "HERPES ZOSTER OTICUS",
        "HERPES ZOSTER CUTANEOUS DISSEMINATED",
        "HEPATITIS B REACTIVATION",
        "CYTOMEGALOVIRUS INFECTION",
        "CYTOMEGALOVIRUS VIRAEMIA",
        "CYTOMEGALOVIRUS VIREMIA",
        "PROGRESSIVE MULTIFOCAL LEUKOENCEPHALOPATHY",
        "TUBERCULOSIS",
        "PULMONARY TUBERCULOSIS",
        "DISSEMINATED TUBERCULOSIS",
        "MYCOBACTERIUM AVIUM COMPLEX INFECTION",
        "PNEUMOCYSTIS JIROVECII PNEUMONIA",
        "CRYPTOCOCCAL MENINGITIS",
        "CRYPTOCOCCOSIS",
        "INVASIVE ASPERGILLOSIS",
        "ASPERGILLUS INFECTION",
    },
    "Herpes_Zoster_Strict": {
        "HERPES ZOSTER",
        "HERPES ZOSTER DISSEMINATED",
        "HERPES ZOSTER OPHTHALMIC",
        "OPHTHALMIC HERPES ZOSTER",
        "HERPES ZOSTER MENINGITIS",
        "HERPES ZOSTER OTICUS",
        "HERPES ZOSTER CUTANEOUS DISSEMINATED",
    },
    "NMSC_Skin_Cancer": {
        "SQUAMOUS CELL CARCINOMA OF SKIN",
        "BASAL CELL CARCINOMA",
        "SKIN CANCER",
        "MERKEL CELL CARCINOMA",
        "SQUAMOUS CELL CARCINOMA",
        "KERATOACANTHOMA",
        "BOWEN'S DISEASE",
        "METASTATIC SQUAMOUS CELL CARCINOMA",
    },
    "NMSC_Strict_cSCC_BCC_Merkel": {
        "SQUAMOUS CELL CARCINOMA OF SKIN",
        "BASAL CELL CARCINOMA",
        "MERKEL CELL CARCINOMA",
    },
    "Secondary_Lymphoma_Only": {
        "LYMPHOMA",
        "B-CELL LYMPHOMA",
        "DIFFUSE LARGE B-CELL LYMPHOMA",
        "NON-HODGKIN'S LYMPHOMA",
        "HODGKIN'S DISEASE",
    },
    "AML_Leukemic_Transformation": {
        "ACUTE MYELOID LEUKAEMIA",
        "ACUTE MYELOID LEUKEMIA",
        "LEUKAEMIC TRANSFORMATION",
        "BLAST CRISIS IN MYELOGENOUS LEUKAEMIA",
    },
    "Anemia_Transfusion": {
        "ANAEMIA",
        "ANEMIA",
        "HAEMOGLOBIN DECREASED",
        "HEMOGLOBIN DECREASED",
        "RED BLOOD CELL COUNT DECREASED",
        "BLOOD TRANSFUSION",
        "RED BLOOD CELL TRANSFUSION",
        "ERYTHROPENIA",
        "NORMOCYTIC ANAEMIA",
    },
    "Thrombocytopenia": {
        "THROMBOCYTOPENIA",
        "PLATELET COUNT DECREASED",
        "IMMUNE THROMBOCYTOPENIA",
    },
    "Hemorrhage_Major_Bleeding": {
        "HAEMORRHAGE",
        "HEMORRHAGE",
        "GASTROINTESTINAL HAEMORRHAGE",
        "UPPER GASTROINTESTINAL HAEMORRHAGE",
        "LOWER GASTROINTESTINAL HAEMORRHAGE",
        "INTRACRANIAL HAEMORRHAGE",
        "CEREBRAL HAEMORRHAGE",
        "SUBDURAL HAEMATOMA",
        "EPISTAXIS",
        "HAEMATOMA",
        "MELAENA",
        "MELENA",
        "HAEMATURIA",
        "RECTAL HAEMORRHAGE",
        "HAEMORRHAGE INTRACRANIAL",
        "INTERNAL HAEMORRHAGE",
    },
    "QTc_Prolongation_Arrhythmia": {
        "ELECTROCARDIOGRAM QT PROLONGED",
        "LONG QT SYNDROME",
        "TORSADE DE POINTES",
        "VENTRICULAR TACHYCARDIA",
        "VENTRICULAR FIBRILLATION",
        "VENTRICULAR ARRHYTHMIA",
        "CARDIAC ARREST",
        "SUDDEN CARDIAC DEATH",
        "ELECTROCARDIOGRAM QT INTERVAL ABNORMAL",
    },
    "GI_Diarrhea_Nausea_Vomiting": {
        "DIARRHOEA",
        "DIARRHEA",
        "NAUSEA",
        "VOMITING",
        "DEHYDRATION",
        "COLITIS",
        "GASTROINTESTINAL TOXICITY",
    },
    "GI_Diarrhea_Strict": {
        "DIARRHOEA",
        "DIARRHEA",
    },
    "MACE_Thrombosis_VTE": {
        "MYOCARDIAL INFARCTION",
        "ACUTE MYOCARDIAL INFARCTION",
        "CEREBROVASCULAR ACCIDENT",
        "ISCHAEMIC STROKE",
        "PULMONARY EMBOLISM",
        "DEEP VEIN THROMBOSIS",
        "PORTAL VEIN THROMBOSIS",
        "THROMBOSIS",
        "ARTERIAL THROMBOSIS",
        "SPLANCHNIC VEIN THROMBOSIS",
        "VENOUS THROMBOSIS",
    },
    "Withdrawal_Named_PT_Strict": {
        "DRUG WITHDRAWAL SYNDROME",
        "WITHDRAWAL SYNDROME",
        "REBOUND EFFECT",
    },
    "Withdrawal_Rebound_Broad_Incl_Splenomegaly": {
        "DRUG WITHDRAWAL SYNDROME",
        "WITHDRAWAL SYNDROME",
        "REBOUND EFFECT",
        "SPLENOMEGALY",
        "SYSTEMIC INFLAMMATORY RESPONSE SYNDROME",
        "CYTOKINE RELEASE SYNDROME",
        "CYTOKINE STORM",
        "DISSEMINATED INTRAVASCULAR COAGULATION",
        "ACUTE RESPIRATORY DISTRESS SYNDROME",
        "TUMOUR LYSIS SYNDROME",
    },
    "Hepatotoxicity_DILI": {
        "DRUG-INDUCED LIVER INJURY",
        "HEPATOTOXICITY",
        "HEPATITIS",
        "HEPATIC FAILURE",
        "ACUTE HEPATIC FAILURE",
        "LIVER INJURY",
        "HEPATIC FUNCTION ABNORMAL",
        "TRANSAMINASES INCREASED",
        "ALANINE AMINOTRANSFERASE INCREASED",
        "ASPARTATE AMINOTRANSFERASE INCREASED",
        "HYPERBILIRUBINAEMIA",
        "BLOOD BILIRUBIN INCREASED",
    },
    "Peripheral_Neuropathy": {
        "NEUROPATHY PERIPHERAL",
        "PERIPHERAL SENSORY NEUROPATHY",
        "POLYNEUROPATHY",
        "PARAESTHESIA",
        "PARESTHESIA",
    },
}


def query_openfda_count_verify(endpoint: str, search_expr: str) -> int:
    """Portable OpenFDA query helper with strict NOT_FOUND->0 vs RuntimeError handling."""
    url = f"https://api.fda.gov/{endpoint}?search={urllib.parse.quote(search_expr)}&limit=1"
    req = urllib.request.Request(url, headers={"User-Agent": "JAK2-Translational-Study/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            payload = json.loads(resp.read().decode("utf-8"))
            return int(payload.get("meta", {}).get("results", {}).get("total", 0))
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        if exc.code == 404 and "NOT_FOUND" in body and "ENDPOINT_NOT_FOUND" not in body:
            return 0
        raise RuntimeError(f"OpenFDA HTTP {exc.code} for {endpoint}: {body[:200]}") from exc


def find_member(zf: zipfile.ZipFile, prefix: str) -> str | None:
    pref_u = prefix.upper()
    for n in zf.namelist():
        bn = Path(n).name.upper()
        if bn.startswith(pref_u) and bn.endswith(".TXT"):
            return n
    return None


def ensure_qde_zips() -> list[Path]:
    paths: list[Path] = []
    for q in QUARTERS:
        p = FAERS_ZIP_DIR / f"faers_ascii_{q}.zip"
        if not p.exists():
            url = FDA_QDE_URL_TMPL.format(q=q)
            req = urllib.request.Request(url, headers={"User-Agent": "JAK2-Translational-Study/1.0"})
            with urllib.request.urlopen(req, timeout=180) as resp, open(p, "wb") as out:
                while True:
                    chunk = resp.read(1024 * 1024)
                    if not chunk:
                        break
                    out.write(chunk)
        paths.append(p)
    return paths


def parse_age_years(val: str, unit: str) -> float | None:
    if not val:
        return None
    try:
        x = float(val)
    except ValueError:
        return None
    if x < 0:
        return None
    u = unit.upper()
    if u in ("YR", ""):
        y = x
    elif u == "MON":
        y = x / 12.0
    elif u == "WK":
        y = x / 52.1775
    elif u == "DY":
        y = x / 365.25
    elif u == "DEC":
        y = x * 10.0
    elif u == "HR":
        y = x / 8766.0
    else:
        return None
    return y if 0.0 <= y <= 120.0 else None


def parse_faers_date_int(s: str) -> int | None:
    s = s.strip()
    if len(s) == 8 and s.isdigit():
        return int(s)
    if len(s) == 6 and s.isdigit():
        return int(s + "15")
    if len(s) == 4 and s.isdigit():
        return int(s + "0615")
    return None


def parse_exact_date(s: str) -> dt.date | None:
    s = s.strip()
    if len(s) == 8 and s.isdigit():
        try:
            d = dt.date(int(s[:4]), int(s[4:6]), int(s[6:8]))
            if 1990 <= d.year <= 2027:
                return d
        except ValueError:
            return None
    return None


def intervals_overlap(
    iv_a: list[tuple[int | None, int | None]],
    iv_b: list[tuple[int | None, int | None]],
) -> str:
    valid_a = [(s, e) for s, e in iv_a if s is not None or e is not None]
    valid_b = [(s, e) for s, e in iv_b if s is not None or e is not None]
    if not valid_a or not valid_b:
        return "dates_missing"
    for sa, ea in valid_a:
        lo_a = sa if sa is not None else ea
        hi_a = ea if ea is not None else 20991231
        if hi_a < lo_a:
            lo_a, hi_a = hi_a, lo_a
        for sb, eb in valid_b:
            lo_b = sb if sb is not None else eb
            hi_b = eb if eb is not None else 20991231
            if hi_b < lo_b:
                lo_b, hi_b = hi_b, lo_b
            if max(lo_a, lo_b) <= min(hi_a, hi_b):
                return "overlap_confirmed"
    return "non_overlapping"


def clean_round(val: float, ndigits: int = 3) -> float:
    if pd.isna(val):
        return np.nan
    r = round(float(val), ndigits)
    return 0.0 if r == 0.0 else r


def calc_disprop(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    N = a + b + c + d
    if a == 0 and c == 0:
        ror = ror_lo = ror_hi = np.nan
        corr = 0.0
    else:
        corr = 0.5 if min(a, b, c, d) == 0 else 0.0
        aa, bb, cc, dd = a + corr, b + corr, c + corr, d + corr
        ror = (aa * dd) / (bb * cc) if (bb * cc) > 0 else np.nan
        se_ln_ror = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd) if min(aa, bb, cc, dd) > 0 else np.nan
        ror_lo = math.exp(math.log(ror) - 1.96 * se_ln_ror) if pd.notna(ror) and ror > 0 else np.nan
        ror_hi = math.exp(math.log(ror) + 1.96 * se_ln_ror) if pd.notna(ror) and ror > 0 else np.nan

    p1 = (a / (a + b)) if (a + b) > 0 else 0.0
    p2 = (c / (c + d)) if (c + d) > 0 else 0.0
    prr = (p1 / p2) if p2 > 0 else np.nan

    E = ((a + b) * (a + c)) / N if N > 0 else 0.0
    ic = math.log2((a + 0.5) / (E + 0.5)) if (E + 0.5) > 0 else np.nan
    ic025 = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5) if pd.notna(ic) else np.nan

    _, p_fisher = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return {
        "a_drug_ae": int(a),
        "b_drug_noae": int(b),
        "c_comp_ae": int(c),
        "d_comp_noae": int(d),
        "Drug_AE_Pct": clean_round(100.0 * p1, 2),
        "Comp_AE_Pct": clean_round(100.0 * p2, 2),
        "ROR": clean_round(ror, 3),
        "ROR_CI95_Low": clean_round(ror_lo, 3),
        "ROR_CI95_High": clean_round(ror_hi, 3),
        "PRR": clean_round(prr, 3),
        "IC": clean_round(ic, 3),
        "IC025": clean_round(ic025, 3),
        "Fisher_p": float(p_fisher),
        "Haldane_Corrected": corr > 0,
    }


def intervals_overlap_strict_complete(
    iv_a: list[tuple[dt.date | None, dt.date | None]],
    iv_b: list[tuple[dt.date | None, dt.date | None]],
) -> bool:
    """True ONLY when both drugs have complete exact 8-digit start AND end dates with non-empty intersection."""
    for sa, ea in iv_a:
        if sa is None or ea is None or ea < sa:
            continue
        for sb, eb in iv_b:
            if sb is None or eb is None or eb < sb:
                continue
            if max(sa, sb) <= min(ea, eb):
                return True
    return False


def fetch_and_parse_dailymed_labels() -> pd.DataFrame:
    """Download verbatim June-July 2026 NIH DailyMed SPL XMLs into .cache/dailymed/."""
    ns = {"hl7": "urn:hl7-org:v3"}
    rows = []
    for drug_key, (brand, setid) in DAILYMED_LABELS.items():
        xml_path = DAILYMED_DIR / f"{brand}_{setid}.xml"
        if not xml_path.exists() or xml_path.stat().st_size < 1000:
            url = f"https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml"
            resp = requests.get(url, headers={"User-Agent": "JAK2-Translational-Study/1.0"}, timeout=60)
            resp.raise_for_status()
            xml_path.write_bytes(resp.content)

        root = ET.fromstring(xml_path.read_bytes())
        set_el = root.find("hl7:setId", ns)
        ver_el = root.find("hl7:versionNumber", ns)
        eff_el = root.find("hl7:effectiveTime", ns)
        set_id_val = set_el.attrib.get("root", "") if set_el is not None else ""
        ver_val = ver_el.attrib.get("value", "") if ver_el is not None else ""
        eff_val = eff_el.attrib.get("value", "") if eff_el is not None else ""
        assert set_id_val and ver_val, f"Empty setId or versionNumber in DailyMed SPL XML for {brand}!"

        sec_texts: dict[str, str] = {}
        for sec in root.findall(".//hl7:section", ns):
            code_el = sec.find("hl7:code", ns)
            if code_el is None:
                continue
            code = code_el.attrib.get("code", "")
            if code in ("34066-1", "43685-7", "34073-7", "34067-9", "34068-7", "34084-4", "34090-1", "43679-0"):
                txt = " ".join("".join(sec.itertext()).split())
                if code not in sec_texts or len(txt) > len(sec_texts[code]):
                    sec_texts[code] = txt

        bw = sec_texts.get("34066-1", "")
        wp = sec_texts.get("43685-7", "")
        ddi = sec_texts.get("34073-7", "")
        ind = sec_texts.get("34067-9", "")
        ar = sec_texts.get("34084-4", "")
        cp = f"{sec_texts.get('34090-1', '')} {sec_texts.get('43679-0', '')}"
        full_warn = f"{bw} {wp} {ddi}".upper()
        ar_u = ar.upper()
        cp_u = cp.upper()

        # Word-bounded ENCEPHALOPATHY check prevents false-positive substring match on LEUKOENCEPHALOPATHY (PML)!
        has_wernicke = ("WERNICKE" in full_warn) or bool(re.search(r"\bENCEPHALOPATHY\b", full_warn))
        has_sec5_neuro = bool(re.search(r"\b(PERIPHERAL NEUROPATHY|POLYNEUROPATHY|NEUROPATHY PERIPHERAL)\b", full_warn))
        has_sec6_neuro = bool(re.search(r"\b(PERIPHERAL NEUROPATHY|POLYNEUROPATHY|NEUROPATHY PERIPHERAL|PERIPHERAL MOTOR NEUROPATHY)\b", ar_u))
        has_acvr1 = "ACVR1" in cp_u or "ALK2" in cp_u

        rows.append(
            {
                "Drug": drug_key,
                "Brand_Name": brand,
                "DailyMed_SetID": set_id_val,
                "SPL_Version": ver_val,
                "Effective_Time": eff_val,
                "Has_Boxed_Warning": bool(bw),
                "Boxed_Warning_Excerpt": bw[:420],
                "Label_Wernicke_Encephalopathy": has_wernicke,
                "Label_Herpes_Zoster_Infection": "HERPES ZOSTER" in full_warn or "OPPORTUNISTIC" in full_warn,
                "Label_NMSC_Skin_Cancer": "NON-MELANOMA SKIN CANCER" in full_warn or "BASAL CELL" in full_warn or "SQUAMOUS CELL" in full_warn,
                "Label_Hemorrhage": "HEMORRHAGE" in full_warn or "BLEEDING" in full_warn,
                "Label_QTc_Prolongation": "QT" in full_warn and "PROLONG" in full_warn,
                "Label_MACE_Thrombosis": "MAJOR ADVERSE CARDIOVASCULAR" in full_warn or "THROMBOSIS" in full_warn,
                "Label_Hepatotoxicity": "HEPATOTOXICITY" in full_warn or "HEPATIC" in full_warn,
                "Label_CYP3A4_Fluconazole_DDI": "CYP3A4" in full_warn or "FLUCONAZOLE" in full_warn,
                "Label_Withdrawal_Rebound": "DISCONTINU" in full_warn and ("SPLENOMEGALY" in full_warn or "EXACERBATION" in full_warn or "SHOCK" in full_warn),
                "Label_Section5_Neuropathy": has_sec5_neuro,
                "Label_Section6_Neuropathy": has_sec6_neuro,
                "Label_ACVR1_Mechanism": has_acvr1,
                "DDI_Excerpt": ddi[:350],
                "Indications_Excerpt": ind[:300],
            }
        )
    ldf = pd.DataFrame(rows)
    ldf.to_csv(BASE_DIR / "faers_jak2_label_audit.csv", index=False)
    return ldf


def main() -> None:
    zips = ensure_qde_zips()
    print(f"=== Pillar 3: Scanning {len(zips)} Official FDA FAERS ASCII QDE ZIPs ({QUARTERS[0]}..{QUARTERS[-1]}) ===")

    # PASS 1: Global caseid deduplication by latest (caseversion, fda_dt, primaryid) + exact DELET purge
    deleted_cases: set[str] = set()
    latest_case: dict[str, tuple[int, int, int, int, int, float | None, str, str]] = {}

    for qi, zp in enumerate(zips):
        with zipfile.ZipFile(zp) as zf:
            for n in zf.namelist():
                if "DELET" in n.upper() and n.lower().endswith(".txt"):
                    with zf.open(n) as fh:
                        for raw in fh:
                            cid = raw.decode("utf-8", errors="replace").strip()
                            if cid and cid.isdigit():
                                deleted_cases.add(cid)

            demo_m = find_member(zf, "DEMO")
            assert demo_m is not None, f"Missing DEMO in {zp}"
            with zf.open(demo_m) as fh:
                hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                idx_pid = hdr.index("primaryid")
                idx_cid = hdr.index("caseid")
                idx_ver = hdr.index("caseversion")
                idx_fdt = hdr.index("fda_dt")
                idx_age = hdr.index("age") if "age" in hdr else -1
                idx_acod = hdr.index("age_cod") if "age_cod" in hdr else -1
                idx_sex = hdr.index("sex") if "sex" in hdr else -1
                idx_ctry = hdr.index("occr_country") if "occr_country" in hdr else (hdr.index("reporter_country") if "reporter_country" in hdr else -1)
                q_yr = int(QUARTERS[qi][:4])

                for raw in fh:
                    parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= max(idx_pid, idx_cid, idx_ver, idx_fdt):
                        continue
                    cid = parts[idx_cid].strip()
                    pid_s = parts[idx_pid].strip()
                    if not cid or not pid_s.isdigit():
                        continue
                    pid = int(pid_s)
                    ver = int(parts[idx_ver]) if parts[idx_ver].isdigit() else 0
                    fdt_s = parts[idx_fdt].strip()
                    fdt = int(fdt_s) if fdt_s.isdigit() else 0
                    fyr = int(fdt_s[:4]) if len(fdt_s) >= 4 and fdt_s[:4].isdigit() else q_yr

                    prev = latest_case.get(cid)
                    if prev is None or (ver, fdt, pid) > (prev[0], prev[1], prev[2]):
                        age_yr = parse_age_years(
                            parts[idx_age].strip() if idx_age >= 0 and idx_age < len(parts) else "",
                            parts[idx_acod].strip() if idx_acod >= 0 and idx_acod < len(parts) else "",
                        )
                        sex = parts[idx_sex].strip().upper() if idx_sex >= 0 and idx_sex < len(parts) else ""
                        ctry = parts[idx_ctry].strip().upper() if idx_ctry >= 0 and idx_ctry < len(parts) else ""
                        latest_case[cid] = (ver, fdt, pid, qi, fyr, age_yr, sex, ctry)

    n_before_del = len(latest_case)
    for cid in deleted_cases:
        latest_case.pop(cid, None)
    n_deleted_applied = n_before_del - len(latest_case)

    active_by_q: dict[int, set[int]] = defaultdict(set)
    pid_meta: dict[int, tuple[int, float | None, str, str]] = {}
    for _, (_, _, pid, qi, fyr, age_yr, sex, ctry) in latest_case.items():
        active_by_q[qi].add(pid)
        pid_meta[pid] = (fyr, age_yr, sex, ctry)
    total_global_cases = len(pid_meta)
    del latest_case

    print(
        f"Pass 1 complete: {n_before_del:,} pre-deletion DEMO cases - {n_deleted_applied:,} FDA-deleted "
        f"= {total_global_cases:,} canonical unique surviving cases."
    )
    assert n_deleted_applied == 60429, f"Expected 60,429 purged deletions, got {n_deleted_applied}"
    assert total_global_cases == 9779939, f"Expected 9,779,939 unique surviving cases, got {total_global_cases}"

    # PASS 2: Stream DRUG, INDI, REAC, OUTC, THER over surviving primaryids
    global_ae_counts: Counter[str] = Counter()
    mpn_bg_pids: set[int] = set()
    mpn_bg_ae_counts: Counter[str] = Counter()
    gvhd_bg_pids: set[int] = set()
    gvhd_bg_ae_counts: Counter[str] = Counter()

    # Track all JAK2 drug PS cases (oral ruxolitinib, topical opzelura, fedratinib, pacritinib, momelotinib)
    # Per case: sets of drugs, PS-linked indication class, AE clusters, outcomes, concomitant drugs, and THER dates
    jak2_cases: dict[int, dict[str, Any]] = {}
    topical_opzelura_pids: set[int] = set()

    # Invert AE_CLUSTERS for O(1) PT lookup
    pt_to_clusters: dict[str, list[str]] = defaultdict(list)
    for cname, pts in AE_CLUSTERS.items():
        for pt in pts:
            pt_to_clusters[pt].append(cname)

    for qi, zp in enumerate(zips):
        act_pids = active_by_q[qi]
        if not act_pids:
            continue

        # Quarter-local maps
        # ps_seqs_by_pid[pid] = set of PS drug_seq for ANY drug (to enforce PS-linked MPN/GVHD background!)
        ps_seqs_by_pid: dict[int, set[str]] = defaultdict(set)
        # jak2_ps_seqs[pid] = list of (drug_key, drug_seq, is_pos_topical, is_pos_oral, is_jakafi_top_conflict)
        jak2_ps_seqs: dict[int, list[tuple[str, str, bool, bool, bool]]] = defaultdict(list)
        q_jak2_pids: set[int] = set()
        q_pos_topical_pids: set[int] = set()

        with zipfile.ZipFile(zp) as zf:
            # 1. DRUG table (strictly excluding ROLE_COD == 'DN')
            drug_m = find_member(zf, "DRUG")
            assert drug_m is not None
            with zf.open(drug_m) as fh:
                hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                i_pid = hdr.index("primaryid")
                i_seq = hdr.index("drug_seq")
                i_role = hdr.index("role_cod")
                i_dname = hdr.index("drugname")
                i_ai = hdr.index("prod_ai") if "prod_ai" in hdr else -1
                i_route = hdr.index("route") if "route" in hdr else -1
                i_form = hdr.index("dose_form") if "dose_form" in hdr else -1
                i_vbm = hdr.index("dose_vbm") if "dose_vbm" in hdr else -1

                # First pass over quarter DRUG: identify PS seqs + JAK2 PS hits + store drug lines for JAK2 cases
                q_comed_candidates: dict[int, list[tuple[str, str]]] = defaultdict(list)
                for raw in fh:
                    parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                    if len(parts) <= max(i_pid, i_seq, i_role, i_dname):
                        continue
                    pid_s = parts[i_pid].strip()
                    if not pid_s.isdigit():
                        continue
                    pid = int(pid_s)
                    if pid not in act_pids:
                        continue
                    role = parts[i_role].strip().upper()
                    if role == "DN":
                        continue  # Explicitly exclude Drug Not Administered!
                    seq = parts[i_seq].strip()
                    dname = parts[i_dname].strip().upper()
                    ai = parts[i_ai].strip().upper() if (i_ai >= 0 and i_ai < len(parts)) else ""
                    route = parts[i_route].strip().upper() if (i_route >= 0 and i_route < len(parts)) else ""
                    form = parts[i_form].strip().upper() if (i_form >= 0 and i_form < len(parts)) else ""
                    vbm = parts[i_vbm].strip().upper() if (i_vbm >= 0 and i_vbm < len(parts)) else ""
                    txt = f"{dname} {ai}"
                    form_txt = f"{txt} {form} {vbm}"

                    if role == "PS":
                        ps_seqs_by_pid[pid].add(seq)
                        if RUX_ANY_RE.search(txt):
                            has_opz = bool(OPZELURA_BRAND_RE.search(txt))
                            has_oral_brand = bool(ORAL_BRAND_RE.search(txt))
                            has_top_form = bool(TOPICAL_FORM_TEXT_RE.search(form_txt))
                            has_oral_form = bool(ORAL_FORM_TEXT_RE.search(form_txt))
                            has_top_route = bool(TOPICAL_ROUTE_RE.search(route))
                            has_oral_route = bool(ORAL_ROUTE_RE.search(route))

                            # Detect 2025-2026 FAERS coding artifact: oral tablet brand JAKAFI/JAKAVI coded route='TOPICAL'
                            # without OPZELURA brand or cream/ointment/1.5% dosage form
                            is_jakafi_top_conflict = has_oral_brand and has_top_route and (not has_opz) and (not has_top_form)
                            is_pos_topical = has_opz or has_top_form or (has_top_route and (not has_oral_brand) and (not has_oral_form))
                            is_pos_oral = has_oral_brand or has_oral_form or (has_oral_route and (not has_opz) and (not has_top_form))

                            dkey = "ruxolitinib_topical" if is_pos_topical else "ruxolitinib_oral"
                            if is_pos_topical:
                                q_pos_topical_pids.add(pid)
                            jak2_ps_seqs[pid].append((dkey, seq, is_pos_topical, is_pos_oral, is_jakafi_top_conflict))
                            q_jak2_pids.add(pid)
                        else:
                            for dkey, pat in JAK2_OTHER_PATTERNS.items():
                                if pat.search(txt):
                                    jak2_ps_seqs[pid].append((dkey, seq, False, True, False))
                                    q_jak2_pids.add(pid)

                    # Check concomitant patterns for any active non-DN drug (will keep only for q_jak2_pids)
                    for ckey, cpat in CONCOMITANT_PATTERNS.items():
                        if cpat.search(txt):
                            q_comed_candidates[pid].append((ckey, seq))

            # Filter concomitant candidates strictly to q_jak2_pids
            q_jak2_comeds: dict[int, dict[str, set[str]]] = {}
            for pid in q_jak2_pids:
                if pid in q_comed_candidates:
                    cm: dict[str, set[str]] = defaultdict(set)
                    for ckey, seq in q_comed_candidates[pid]:
                        cm[ckey].add(seq)
                    q_jak2_comeds[pid] = cm
            del q_comed_candidates

            # 2. INDI table (enforce explicit INDI_DRUG_SEQ -> PS DRUG_SEQ linkage!)
            indi_m = find_member(zf, "INDI")
            q_mpn_pids: set[int] = set()
            q_gvhd_pids: set[int] = set()
            q_derm_pids: set[int] = set()
            q_jak2_indi_flags: dict[int, dict[str, bool]] = {
                pid: {"mpn": False, "gvhd": False, "derm": False} for pid in q_jak2_pids
            }
            if indi_m:
                with zf.open(indi_m) as fh:
                    hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_iseq = hdr.index("indi_drug_seq")
                    i_pt = hdr.index("indi_pt")
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_iseq, i_pt):
                            continue
                        pid_s = parts[i_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid not in act_pids:
                            continue
                        iseq = parts[i_iseq].strip()
                        if iseq not in ps_seqs_by_pid.get(pid, ()):
                            continue  # STRICT PS-linked indication enforcement!
                        ipt = parts[i_pt].strip().upper()
                        if MPN_INDI_RE.search(ipt):
                            q_mpn_pids.add(pid)
                            if pid in q_jak2_indi_flags:
                                q_jak2_indi_flags[pid]["mpn"] = True
                        if GVHD_INDI_RE.search(ipt):
                            q_gvhd_pids.add(pid)
                            if pid in q_jak2_indi_flags:
                                q_jak2_indi_flags[pid]["gvhd"] = True
                        if DERM_INDI_RE.search(ipt):
                            q_derm_pids.add(pid)
                            if pid in q_jak2_indi_flags:
                                q_jak2_indi_flags[pid]["derm"] = True

            # Enforce strict mutual disjointness on background MPN & GVHD cohorts
            # Exclude positive topical/OPZELURA cases BEFORE constructing active oncology backgrounds!
            q_mpn_pure = q_mpn_pids - q_gvhd_pids - q_derm_pids - q_pos_topical_pids
            q_gvhd_pure = q_gvhd_pids - q_mpn_pids - q_derm_pids - q_pos_topical_pids
            mpn_bg_pids.update(q_mpn_pure)
            gvhd_bg_pids.update(q_gvhd_pure)

            # 3. REAC table (count AE clusters globally, in MPN/GVHD background, and for JAK2 cases)
            reac_m = find_member(zf, "REAC")
            q_case_clusters: dict[int, set[str]] = defaultdict(set)
            if reac_m:
                with zf.open(reac_m) as fh:
                    hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_pt = hdr.index("pt")
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_pt):
                            continue
                        pid_s = parts[i_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid not in act_pids:
                            continue
                        pt = parts[i_pt].strip().upper()
                        cl_list = pt_to_clusters.get(pt)
                        if cl_list:
                            q_case_clusters[pid].update(cl_list)

            for pid, cl_set in q_case_clusters.items():
                for c in cl_set:
                    global_ae_counts[c] += 1
                if pid in q_mpn_pure:
                    for c in cl_set:
                        mpn_bg_ae_counts[c] += 1
                if pid in q_gvhd_pure:
                    for c in cl_set:
                        gvhd_bg_ae_counts[c] += 1

            # 4. OUTC table (outcomes for JAK2 cases: DE death, HO hospitalization, LT life-threatening)
            outc_m = find_member(zf, "OUTC")
            q_jak2_outc: dict[int, set[str]] = defaultdict(set)
            if outc_m and q_jak2_pids:
                with zf.open(outc_m) as fh:
                    hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_oc = hdr.index("outc_cod")
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_oc):
                            continue
                        pid_s = parts[i_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid in q_jak2_pids:
                            q_jak2_outc[pid].add(parts[i_oc].strip().upper())

            # 5. THER table (exact start/end dates for JAK2 PS seqs & concomitant seqs)
            ther_m = find_member(zf, "THER")
            q_ther: dict[tuple[int, str], list[tuple[str, str]]] = defaultdict(list)
            if ther_m and q_jak2_pids:
                with zf.open(ther_m) as fh:
                    hdr = fh.readline().decode("utf-8", errors="replace").strip().lower().split("$")
                    i_pid = hdr.index("primaryid")
                    i_seq = hdr.index("dsg_drug_seq")
                    i_sdt = hdr.index("start_dt")
                    i_edt = hdr.index("end_dt")
                    for raw in fh:
                        parts = raw.decode("utf-8", errors="replace").rstrip("\r\n").split("$")
                        if len(parts) <= max(i_pid, i_seq, i_sdt, i_edt):
                            continue
                        pid_s = parts[i_pid].strip()
                        if not pid_s.isdigit():
                            continue
                        pid = int(pid_s)
                        if pid in q_jak2_pids:
                            seq = parts[i_seq].strip()
                            q_ther[(pid, seq)].append((parts[i_sdt].strip(), parts[i_edt].strip()))

            # Finalize quarter JAK2 case records
            for pid in q_jak2_pids:
                flags = q_jak2_indi_flags[pid]
                # Reclassify generic ruxolitinib (lacking oral brand/route/tablet evidence) as topical
                # ONLY when PS indication is strictly Dermatology (vitiligo/atopic derm) and not MPN/GVHD.
                # Oral JAKAFI/JAKAVI tablets used off-label in alopecia/dermatology stay ruxolitinib_oral!
                drugs_set: set[str] = set()
                drug_ther: dict[str, list[tuple[str, str]]] = defaultdict(list)
                has_jakafi_top_conflict = False
                for dkey, seq, is_pos_top, is_pos_oral, is_conflict in jak2_ps_seqs[pid]:
                    if is_conflict:
                        has_jakafi_top_conflict = True
                    if dkey == "ruxolitinib_oral" and (not is_pos_oral) and flags["derm"] and not flags["mpn"] and not flags["gvhd"]:
                        dkey = "ruxolitinib_topical"
                    drugs_set.add(dkey)
                    if (pid, seq) in q_ther:
                        drug_ther[dkey].extend(q_ther[(pid, seq)])
                if "ruxolitinib_topical" in drugs_set:
                    topical_opzelura_pids.add(pid)

                # Mutually disjoint indication assignment
                if flags["mpn"] and not flags["gvhd"] and not flags["derm"] and "ruxolitinib_topical" not in drugs_set:
                    indi_stratum = "MPN_Myelofibrosis_PV_Only"
                elif flags["gvhd"] and not flags["mpn"] and not flags["derm"] and "ruxolitinib_topical" not in drugs_set:
                    indi_stratum = "GVHD_Only"
                elif "ruxolitinib_topical" in drugs_set:
                    indi_stratum = "Topical_Opzelura_Excluded"
                elif flags["derm"]:
                    indi_stratum = "Dermatology_Oral_OffLabel_Excluded"
                else:
                    indi_stratum = "Other_or_Unspecified"

                comed_ther: dict[str, list[tuple[str, str]]] = defaultdict(list)
                comed_set: set[str] = set()
                for ckey, seqs in q_jak2_comeds.get(pid, {}).items():
                    comed_set.add(ckey)
                    for sq in seqs:
                        if (pid, sq) in q_ther:
                            comed_ther[ckey].extend(q_ther[(pid, sq)])

                fyr, age_yr, sex, ctry = pid_meta[pid]
                jak2_cases[pid] = {
                    "pid": pid,
                    "year": fyr,
                    "age": age_yr,
                    "sex": sex,
                    "country": ctry,
                    "drugs": drugs_set,
                    "indi_stratum": indi_stratum,
                    "route_conflict_jakafi_topical": has_jakafi_top_conflict,
                    "aes": set(q_case_clusters.get(pid, set())),
                    "outcomes": set(q_jak2_outc.get(pid, set())),
                    "comeds": comed_set,
                    "drug_ther": dict(drug_ther),
                    "comed_ther": dict(comed_ther),
                }

    print(
        f"Pass 2 complete: MPN_Myelofibrosis_PV_Only background N={len(mpn_bg_pids):,}; "
        f"GVHD_Only background N={len(gvhd_bg_pids):,}; "
        f"Total JAK2 PS cases={len(jak2_cases):,} (of which Topical/Opzelura={len(topical_opzelura_pids):,})."
    )

    # ------------------------------------------------------------------
    # 1. COHORT DEMOGRAPHICS & SEGREGATION AUDIT
    # ------------------------------------------------------------------
    demo_rows: list[dict[str, Any]] = []
    cohort_defs = [
        ("ruxolitinib_oral", "Global_PS", lambda r: "ruxolitinib_oral" in r["drugs"]),
        ("ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only", lambda r: "ruxolitinib_oral" in r["drugs"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only"),
        ("ruxolitinib_oral", "MPN_Strict_Route_Concordant", lambda r: "ruxolitinib_oral" in r["drugs"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only" and not r["route_conflict_jakafi_topical"]),
        ("ruxolitinib_oral", "JAKAFI_TopicalRoute_Artifact_All", lambda r: "ruxolitinib_oral" in r["drugs"] and r["route_conflict_jakafi_topical"]),
        ("ruxolitinib_oral", "JAKAFI_TopicalRoute_Artifact_MPN", lambda r: "ruxolitinib_oral" in r["drugs"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only" and r["route_conflict_jakafi_topical"]),
        ("ruxolitinib_oral", "GVHD_Only", lambda r: "ruxolitinib_oral" in r["drugs"] and r["indi_stratum"] == "GVHD_Only"),
        ("ruxolitinib_topical", "Topical_Opzelura_Excluded", lambda r: "ruxolitinib_topical" in r["drugs"]),
        ("fedratinib", "Global_PS", lambda r: "fedratinib" in r["drugs"]),
        ("fedratinib", "MPN_Myelofibrosis_PV_Only", lambda r: "fedratinib" in r["drugs"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only"),
        ("pacritinib", "Global_PS", lambda r: "pacritinib" in r["drugs"]),
        ("pacritinib", "MPN_Myelofibrosis_PV_Only", lambda r: "pacritinib" in r["drugs"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only"),
        ("momelotinib", "Global_PS", lambda r: "momelotinib" in r["drugs"]),
        ("momelotinib", "MPN_Myelofibrosis_PV_Only", lambda r: "momelotinib" in r["drugs"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only"),
    ]
    for dname, strat, pred in cohort_defs:
        sub = [r for r in jak2_cases.values() if pred(r)]
        n = len(sub)
        ages = [r["age"] for r in sub if r["age"] is not None]
        n_m = sum(1 for r in sub if r["sex"] == "M")
        n_f = sum(1 for r in sub if r["sex"] == "F")
        n_us = sum(1 for r in sub if r["country"] == "US")
        n_de = sum(1 for r in sub if "DE" in r["outcomes"])
        n_ho = sum(1 for r in sub if "HO" in r["outcomes"])
        n_lt = sum(1 for r in sub if "LT" in r["outcomes"])
        demo_rows.append(
            {
                "Drug": dname,
                "Stratum": strat,
                "N_Cases": n,
                "Median_Age_Yr": clean_round(float(np.median(ages)), 1) if ages else np.nan,
                "IQR_Age_Yr": clean_round(float(np.percentile(ages, 75) - np.percentile(ages, 25)), 1) if ages else np.nan,
                "Pct_Male_KnownSex": clean_round(100.0 * n_m / max(1, n_m + n_f), 1) if (n_m + n_f) else np.nan,
                "Pct_US_Origin": clean_round(100.0 * n_us / max(1, n), 1) if n else np.nan,
                "Death_N": n_de,
                "Death_Pct": clean_round(100.0 * n_de / max(1, n), 2) if n else np.nan,
                "Hospitalization_N": n_ho,
                "Hospitalization_Pct": clean_round(100.0 * n_ho / max(1, n), 2) if n else np.nan,
                "LifeThreatening_N": n_lt,
                "LifeThreatening_Pct": clean_round(100.0 * n_lt / max(1, n), 2) if n else np.nan,
            }
        )
    demo_df = pd.DataFrame(demo_rows)
    demo_df.to_csv(BASE_DIR / "faers_jak2_cohort_demographics.csv", index=False)

    # ------------------------------------------------------------------
    # 2. DISPROPORTIONALITY (Global PS + MPN_Myelofibrosis_PV_Only + GVHD_Only)
    # ------------------------------------------------------------------
    disp_rows: list[dict[str, Any]] = []
    ae_names = list(AE_CLUSTERS.keys())
    oncology_drugs = ["ruxolitinib_oral", "fedratinib", "pacritinib", "momelotinib"]

    # (a) Global PS vs rest of N = 9,779,939
    for dname in oncology_drugs:
        sub = [r for r in jak2_cases.values() if dname in r["drugs"]]
        n_d = len(sub)
        for ae in ae_names:
            a = sum(1 for r in sub if ae in r["aes"])
            b = n_d - a
            c = max(0, global_ae_counts[ae] - a)
            d = max(0, (total_global_cases - n_d) - c)
            st = calc_disprop(a, b, c, d)
            st.update({"Drug": dname, "Stratum": "Global_PS", "AE_Cluster": ae, "Cohort_N": n_d, "Background_N": total_global_cases})
            disp_rows.append(st)

    # (b) MPN_Myelofibrosis_PV_Only vs rest of MPN background (active oncology comparator!)
    for dname in oncology_drugs:
        sub = [r for r in jak2_cases.values() if dname in r["drugs"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only"]
        n_d = len(sub)
        for ae in ae_names:
            a = sum(1 for r in sub if ae in r["aes"])
            b = n_d - a
            c = max(0, mpn_bg_ae_counts[ae] - a)
            d = max(0, (len(mpn_bg_pids) - n_d) - c)
            st = calc_disprop(a, b, c, d)
            st.update({"Drug": dname, "Stratum": "MPN_Myelofibrosis_PV_Only", "AE_Cluster": ae, "Cohort_N": n_d, "Background_N": len(mpn_bg_pids)})
            disp_rows.append(st)

    # (c) GVHD_Only for oral ruxolitinib vs GVHD background
    sub_gvhd = [r for r in jak2_cases.values() if "ruxolitinib_oral" in r["drugs"] and r["indi_stratum"] == "GVHD_Only"]
    n_gvhd = len(sub_gvhd)
    for ae in ae_names:
        a = sum(1 for r in sub_gvhd if ae in r["aes"])
        b = n_gvhd - a
        c = max(0, gvhd_bg_ae_counts[ae] - a)
        d = max(0, (len(gvhd_bg_pids) - n_gvhd) - c)
        st = calc_disprop(a, b, c, d)
        st.update({"Drug": "ruxolitinib_oral", "Stratum": "GVHD_Only", "AE_Cluster": ae, "Cohort_N": n_gvhd, "Background_N": len(gvhd_bg_pids)})
        disp_rows.append(st)

    disp_df = pd.DataFrame(disp_rows)
    disp_df["BH_FDR_q"] = np.nan
    for strat in disp_df["Stratum"].unique():
        mask = disp_df["Stratum"] == strat
        disp_df.loc[mask, "BH_FDR_q"] = multipletests(disp_df.loc[mask, "Fisher_p"].values, method="fdr_bh")[1]
    disp_df.to_csv(BASE_DIR / "faers_jak2_disproportionality.csv", index=False)

    # ------------------------------------------------------------------
    # 3. STRICTLY DISJOINT (0-OVERLAP) HEAD-TO-HEAD COMPARISONS
    # ------------------------------------------------------------------
    h2h_rows: list[dict[str, Any]] = []
    h2h_pairs = [
        ("fedratinib", "ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only"),
        ("pacritinib", "ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only"),
        ("momelotinib", "ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only"),
        ("momelotinib", "fedratinib", "MPN_Myelofibrosis_PV_Only"),
        ("momelotinib", "pacritinib", "MPN_Myelofibrosis_PV_Only"),
        ("pacritinib", "fedratinib", "MPN_Myelofibrosis_PV_Only"),
    ]
    h2h_aes = [
        "Wernicke_Encephalopathy_Thiamine",
        "Wernicke_Thiamine_Composite",
        "Wernicke_Encephalopathy_Exact",
        "Herpes_Zoster_Opportunistic_Infection",
        "Herpes_Zoster_Strict",
        "NMSC_Skin_Cancer",
        "NMSC_Strict_cSCC_BCC_Merkel",
        "Secondary_Lymphoma_Only",
        "AML_Leukemic_Transformation",
        "Anemia_Transfusion",
        "Thrombocytopenia",
        "Hemorrhage_Major_Bleeding",
        "QTc_Prolongation_Arrhythmia",
        "GI_Diarrhea_Nausea_Vomiting",
        "GI_Diarrhea_Strict",
        "MACE_Thrombosis_VTE",
        "Withdrawal_Named_PT_Strict",
        "Withdrawal_Rebound_Broad_Incl_Splenomegaly",
        "Hepatotoxicity_DILI",
        "Peripheral_Neuropathy",
    ]

    for d1, d2, strat in h2h_pairs:
        # Strictly disjoint: cases where ONLY d1 is PS (not d2) vs ONLY d2 is PS (not d1)
        c1 = [r for r in jak2_cases.values() if r["indi_stratum"] == strat and (d1 in r["drugs"]) and (d2 not in r["drugs"])]
        c2 = [r for r in jak2_cases.values() if r["indi_stratum"] == strat and (d2 in r["drugs"]) and (d1 not in r["drugs"])]
        n_overlap = sum(1 for r in jak2_cases.values() if r["indi_stratum"] == strat and (d1 in r["drugs"]) and (d2 in r["drugs"]))
        for ae in h2h_aes:
            a = sum(1 for r in c1 if ae in r["aes"])
            b = len(c1) - a
            c = sum(1 for r in c2 if ae in r["aes"])
            d = len(c2) - c
            st = calc_disprop(a, b, c, d)
            h2h_rows.append(
                {
                    "Comparison": f"{d1}_vs_{d2}",
                    "Stratum": strat,
                    "AE_Cluster": ae,
                    "N_Drug1_Disjoint": len(c1),
                    "N_Drug2_Disjoint": len(c2),
                    "N_Overlap_Excluded": n_overlap,
                    "Drug1_AE_N": a,
                    "Drug1_AE_Pct": st["Drug_AE_Pct"],
                    "Drug2_AE_N": c,
                    "Drug2_AE_Pct": st["Comp_AE_Pct"],
                    "OR": st["ROR"],
                    "OR_CI95_Low": st["ROR_CI95_Low"],
                    "OR_CI95_High": st["ROR_CI95_High"],
                    "Fisher_p": st["Fisher_p"],
                    "Haldane_Corrected": st["Haldane_Corrected"],
                }
            )

    # Strict route-concordant sensitivity analysis: exclude JAKAFI/JAKAVI route='TOPICAL' coding-conflict cases from oral ruxolitinib
    for d1 in ["fedratinib", "pacritinib", "momelotinib"]:
        c1 = [r for r in jak2_cases.values() if r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only" and (d1 in r["drugs"]) and ("ruxolitinib_oral" not in r["drugs"])]
        c2 = [
            r for r in jak2_cases.values()
            if r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only"
            and ("ruxolitinib_oral" in r["drugs"])
            and (d1 not in r["drugs"])
            and (not r["route_conflict_jakafi_topical"])
        ]
        n_overlap = sum(
            1 for r in jak2_cases.values()
            if r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only" and (d1 in r["drugs"]) and ("ruxolitinib_oral" in r["drugs"])
        )
        for ae in [
            "Wernicke_Thiamine_Composite", "Wernicke_Encephalopathy_Exact",
            "Herpes_Zoster_Opportunistic_Infection", "Herpes_Zoster_Strict",
            "GI_Diarrhea_Nausea_Vomiting", "GI_Diarrhea_Strict",
            "Anemia_Transfusion", "Peripheral_Neuropathy",
            "Withdrawal_Named_PT_Strict", "Withdrawal_Rebound_Broad_Incl_Splenomegaly",
        ]:
            a = sum(1 for r in c1 if ae in r["aes"])
            b = len(c1) - a
            c = sum(1 for r in c2 if ae in r["aes"])
            d = len(c2) - c
            st = calc_disprop(a, b, c, d)
            h2h_rows.append(
                {
                    "Comparison": f"{d1}_vs_ruxolitinib_oral",
                    "Stratum": "MPN_Strict_Route_Concordant_Sensitivity",
                    "AE_Cluster": ae,
                    "N_Drug1_Disjoint": len(c1),
                    "N_Drug2_Disjoint": len(c2),
                    "N_Overlap_Excluded": n_overlap,
                    "Drug1_AE_N": a,
                    "Drug1_AE_Pct": st["Drug_AE_Pct"],
                    "Drug2_AE_N": c,
                    "Drug2_AE_Pct": st["Comp_AE_Pct"],
                    "OR": st["ROR"],
                    "OR_CI95_Low": st["ROR_CI95_Low"],
                    "OR_CI95_High": st["ROR_CI95_High"],
                    "Fisher_p": st["Fisher_p"],
                    "Haldane_Corrected": st["Haldane_Corrected"],
                }
            )

    # Also compare ruxolitinib_oral GVHD_Only vs MPN_Myelofibrosis_PV_Only (indication-stratification proof!)
    rux_gvhd = [r for r in jak2_cases.values() if "ruxolitinib_oral" in r["drugs"] and r["indi_stratum"] == "GVHD_Only"]
    rux_mpn = [r for r in jak2_cases.values() if "ruxolitinib_oral" in r["drugs"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only"]
    for ae in [
        "Herpes_Zoster_Opportunistic_Infection", "Herpes_Zoster_Strict",
        "NMSC_Skin_Cancer", "Anemia_Transfusion", "Thrombocytopenia",
        "Withdrawal_Named_PT_Strict", "Withdrawal_Rebound_Broad_Incl_Splenomegaly",
        "MACE_Thrombosis_VTE",
    ]:
        a = sum(1 for r in rux_gvhd if ae in r["aes"])
        b = len(rux_gvhd) - a
        c = sum(1 for r in rux_mpn if ae in r["aes"])
        d = len(rux_mpn) - c
        st = calc_disprop(a, b, c, d)
        h2h_rows.append(
            {
                "Comparison": "ruxolitinib_GVHD_vs_MPN",
                "Stratum": "Indication_Segregation_Audit",
                "AE_Cluster": ae,
                "N_Drug1_Disjoint": len(rux_gvhd),
                "N_Drug2_Disjoint": len(rux_mpn),
                "N_Overlap_Excluded": 0,
                "Drug1_AE_N": a,
                "Drug1_AE_Pct": st["Drug_AE_Pct"],
                "Drug2_AE_N": c,
                "Drug2_AE_Pct": st["Comp_AE_Pct"],
                "OR": st["ROR"],
                "OR_CI95_Low": st["ROR_CI95_Low"],
                "OR_CI95_High": st["ROR_CI95_High"],
                "Fisher_p": st["Fisher_p"],
                "Haldane_Corrected": st["Haldane_Corrected"],
            }
        )

    h2h_df = pd.DataFrame(h2h_rows)
    h2h_df["BH_FDR_q"] = np.nan
    for strat in h2h_df["Stratum"].unique():
        mask = h2h_df["Stratum"] == strat
        h2h_df.loc[mask, "BH_FDR_q"] = multipletests(h2h_df.loc[mask, "Fisher_p"].values, method="fdr_bh")[1]
    h2h_df.to_csv(BASE_DIR / "faers_jak2_head_to_head.csv", index=False)

    # ------------------------------------------------------------------
    # 4. REAL-WORLD CONCOMITANT DDIs + SIGNED THER START-DATE DELTAS + NEGATIVE CONTROLS
    # ------------------------------------------------------------------
    ddi_specs = [
        ("ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only", "broad_cyp3a4_inhib", ["Anemia_Transfusion", "Thrombocytopenia", "Herpes_Zoster_Opportunistic_Infection", "Hemorrhage_Major_Bleeding", "Hospitalization", "Death"]),
        ("ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only", "pure_azole_inhib", ["Anemia_Transfusion", "Thrombocytopenia", "Herpes_Zoster_Opportunistic_Infection", "Hemorrhage_Major_Bleeding", "Hospitalization", "Death"]),
        ("ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only", "fluconazole", ["Anemia_Transfusion", "Thrombocytopenia", "Herpes_Zoster_Opportunistic_Infection", "Hemorrhage_Major_Bleeding", "Hospitalization", "Death"]),
        ("ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only", "anticoag_antiplatelet", ["Hemorrhage_Major_Bleeding", "Hospitalization", "Death"]),
        ("ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only", "anticoag_only", ["Hemorrhage_Major_Bleeding", "Hospitalization", "Death"]),
        ("ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only", "statin_negctrl", ["Anemia_Transfusion", "Thrombocytopenia", "Hemorrhage_Major_Bleeding", "Herpes_Zoster_Opportunistic_Infection", "Hospitalization"]),
        ("ruxolitinib_oral", "MPN_Myelofibrosis_PV_Only", "levothyroxine_negctrl", ["Anemia_Transfusion", "Thrombocytopenia", "Hemorrhage_Major_Bleeding", "Herpes_Zoster_Opportunistic_Infection", "Hospitalization"]),
        ("pacritinib", "MPN_Myelofibrosis_PV_Only", "anticoag_antiplatelet", ["Hemorrhage_Major_Bleeding", "Hospitalization"]),
        ("fedratinib", "MPN_Myelofibrosis_PV_Only", "broad_cyp3a4_inhib", ["Wernicke_Encephalopathy_Thiamine", "GI_Diarrhea_Nausea_Vomiting", "Hospitalization"]),
    ]

    ddi_rows: list[dict[str, Any]] = []
    for dname, strat, ckey, endpoints in ddi_specs:
        base_cases = [r for r in jak2_cases.values() if dname in r["drugs"] and r["indi_stratum"] == strat]
        exp_cases = [r for r in base_cases if ckey in r["comeds"]]
        unexp_cases = [r for r in base_cases if ckey not in r["comeds"]]

        # Compute SIGNED THER start-date deltas (comed_start - jak2i_start) & interval overlap on exposed cases
        overlap_c = Counter()
        strict_complete_overlap_n = 0
        signed_deltas: list[int] = []
        for r in exp_cases:
            d_iv = [(parse_faers_date_int(s), parse_faers_date_int(e)) for s, e in r["drug_ther"].get(dname, [])]
            c_iv = [(parse_faers_date_int(s), parse_faers_date_int(e)) for s, e in r["comed_ther"].get(ckey, [])]
            overlap_c[intervals_overlap(d_iv, c_iv)] += 1
            d_ex_iv = [(parse_exact_date(s), parse_exact_date(e)) for s, e in r["drug_ther"].get(dname, [])]
            c_ex_iv = [(parse_exact_date(s), parse_exact_date(e)) for s, e in r["comed_ther"].get(ckey, [])]
            if intervals_overlap_strict_complete(d_ex_iv, c_ex_iv):
                strict_complete_overlap_n += 1
            d_starts = [s for s, _ in d_ex_iv if s is not None]
            c_starts = [s for s, _ in c_ex_iv if s is not None]
            if d_starts and c_starts:
                signed_deltas.append((min(c_starts) - min(d_starts)).days)

        med_delta = clean_round(float(np.median(signed_deltas)), 1) if signed_deltas else np.nan
        iqr_delta = clean_round(float(np.percentile(signed_deltas, 75) - np.percentile(signed_deltas, 25)), 1) if signed_deltas else np.nan
        pct_pre_or_same = clean_round(100.0 * sum(1 for x in signed_deltas if x <= 0) / len(signed_deltas), 1) if signed_deltas else np.nan
        n_dated = overlap_c["overlap_confirmed"] + overlap_c["non_overlapping"]
        pct_dated_nonoverlap = clean_round(100.0 * overlap_c["non_overlapping"] / n_dated, 1) if n_dated > 0 else np.nan

        for ep in endpoints:
            if ep == "Hospitalization":
                has_ep = lambda rec: "HO" in rec["outcomes"]
            elif ep == "Death":
                has_ep = lambda rec: "DE" in rec["outcomes"]
            else:
                has_ep = lambda rec, e=ep: e in rec["aes"]

            a = sum(1 for r in exp_cases if has_ep(r))
            b = len(exp_cases) - a
            c = sum(1 for r in unexp_cases if has_ep(r))
            d = len(unexp_cases) - c
            st = calc_disprop(a, b, c, d)
            ddi_rows.append(
                {
                    "Drug": dname,
                    "Stratum": strat,
                    "Concomitant_Class": ckey,
                    "Endpoint": ep,
                    "N_Exposed": len(exp_cases),
                    "N_Unexposed": len(unexp_cases),
                    "Exposed_AE_N": a,
                    "Exposed_AE_Pct": st["Drug_AE_Pct"],
                    "Unexposed_AE_N": c,
                    "Unexposed_AE_Pct": st["Comp_AE_Pct"],
                    "OR": st["ROR"],
                    "OR_CI95_Low": st["ROR_CI95_Low"],
                    "OR_CI95_High": st["ROR_CI95_High"],
                    "Fisher_p": st["Fisher_p"],
                    "THER_Overlap_Confirmed_N": overlap_c["overlap_confirmed"],
                    "THER_Strict_Complete_Overlap_N": strict_complete_overlap_n,
                    "THER_NonOverlapping_N": overlap_c["non_overlapping"],
                    "THER_Dated_NonOverlap_Pct": pct_dated_nonoverlap,
                    "THER_Dates_Missing_N": overlap_c["dates_missing"],
                    "THER_BothExactStarts_N": len(signed_deltas),
                    "THER_Median_Signed_Delta_Days": med_delta,
                    "THER_IQR_Delta_Days": iqr_delta,
                    "THER_Pct_Comed_PreOrSameDay": pct_pre_or_same,
                }
            )
    ddi_df = pd.DataFrame(ddi_rows)
    ddi_df["BH_FDR_q"] = multipletests(ddi_df["Fisher_p"].values, method="fdr_bh")[1]
    ddi_df.to_csv(BASE_DIR / "faers_jak2_ddi_summary.csv", index=False)

    # ------------------------------------------------------------------
    # 5. ANNUAL TEMPORAL REPORTING TRENDS (2020-2026Q3 Weber/launch & route-artifact audit)
    # ------------------------------------------------------------------
    temp_rows = []
    for yr in range(2020, 2027):
        row = {"Year": yr, "Note": "Q1-Q3 (9 months)" if yr == 2026 else "Full year"}
        for dname in ["ruxolitinib_oral", "ruxolitinib_topical", "fedratinib", "pacritinib", "momelotinib"]:
            row[f"{dname}_Global_PS"] = sum(1 for r in jak2_cases.values() if r["year"] == yr and dname in r["drugs"])
            if dname != "ruxolitinib_topical":
                row[f"{dname}_MPN_Only"] = sum(
                    1 for r in jak2_cases.values()
                    if r["year"] == yr and dname in r["drugs"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only"
                )
        row["jakafi_route_conflict_All"] = sum(
            1 for r in jak2_cases.values() if r["year"] == yr and r["route_conflict_jakafi_topical"]
        )
        row["jakafi_route_conflict_MPN"] = sum(
            1 for r in jak2_cases.values()
            if r["year"] == yr and r["route_conflict_jakafi_topical"] and r["indi_stratum"] == "MPN_Myelofibrosis_PV_Only"
        )
        temp_rows.append(row)
    temp_df = pd.DataFrame(temp_rows)
    temp_df.to_csv(BASE_DIR / "faers_jak2_temporal_trends.csv", index=False)

    # ------------------------------------------------------------------
    # 6. VERBATIM 2026 NIH DAILYMED SPL XML LABEL AUDIT
    # ------------------------------------------------------------------
    label_df = fetch_and_parse_dailymed_labels()

    # Save audit provenance metadata into .cache/
    meta = {
        "quarters": f"{QUARTERS[0]}-{QUARTERS[-1]}",
        "n_quarters": len(QUARTERS),
        "pre_deletion_unique_cases": n_before_del,
        "fda_delet_purged_cases": n_deleted_applied,
        "canonical_surviving_cases": total_global_cases,
        "mpn_background_cases": len(mpn_bg_pids),
        "gvhd_background_cases": len(gvhd_bg_pids),
        "topical_opzelura_excluded_cases": len(topical_opzelura_pids),
    }
    (BASE_DIR / ".cache" / "faers_jak2_audit_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    print("\n=== COHORT DEMOGRAPHICS & TOPICAL/GVHD SEGREGATION ===")
    print(demo_df[["Drug", "Stratum", "N_Cases", "Median_Age_Yr", "Pct_Male_KnownSex", "Death_Pct", "Hospitalization_Pct"]].to_string(index=False))

    print("\n=== KEY MPN_Myelofibrosis_PV_Only DISPROPORTIONALITY SIGNALS ===")
    mpn_d = disp_df[(disp_df["Stratum"] == "MPN_Myelofibrosis_PV_Only") & (disp_df["a_drug_ae"] >= 3)]
    print(mpn_d[["Drug", "AE_Cluster", "a_drug_ae", "Drug_AE_Pct", "ROR", "ROR_CI95_Low", "ROR_CI95_High", "IC025", "BH_FDR_q"]].sort_values(["AE_Cluster", "ROR"], ascending=[True, False]).head(40).to_string(index=False))

    print("\n=== KEY HEAD-TO-HEAD DISJOINT COMPARISONS (q < 0.05) ===")
    sig_h2h = h2h_df[h2h_df["BH_FDR_q"] < 0.05].sort_values("Fisher_p")
    print(sig_h2h[["Comparison", "AE_Cluster", "Drug1_AE_N", "Drug1_AE_Pct", "Drug2_AE_N", "Drug2_AE_Pct", "OR", "OR_CI95_Low", "OR_CI95_High", "BH_FDR_q"]].head(35).to_string(index=False))

    print("\n=== CONCOMITANT DDIs & SIGNED THER TIMING ===")
    print(ddi_df[["Drug", "Concomitant_Class", "Endpoint", "N_Exposed", "Exposed_AE_N", "Exposed_AE_Pct", "Unexposed_AE_Pct", "OR", "Fisher_p", "BH_FDR_q", "THER_BothExactStarts_N", "THER_Median_Signed_Delta_Days", "THER_Pct_Comed_PreOrSameDay"]].to_string(index=False))

    print("\n=== TEMPORAL TRENDS (2020-2026Q3) ===")
    print(temp_df.to_string(index=False))

    print("\n=== VERBATIM JUNE-JULY 2026 DAILYMED SPL LABELS ===")
    print(label_df[["Brand_Name", "DailyMed_SetID", "SPL_Version", "Effective_Time", "Has_Boxed_Warning", "Label_Wernicke_Encephalopathy", "Label_Section5_Neuropathy", "Label_Section6_Neuropathy", "Label_ACVR1_Mechanism", "Label_Withdrawal_Rebound"]].to_string(index=False))


if __name__ == "__main__":
    main()

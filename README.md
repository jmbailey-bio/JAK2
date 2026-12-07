# Receptor-Scaffold Genetics, Indication-Stratified Pharmacovigilance, and Structure-Guided JH1/JH2 PROTAC Design for Oncogenic JAK2

[![Verified Reproducible](https://github.com/jmbailey-bio/JAK2/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/JAK2/actions/workflows/verify.yml)

**Author:** Jacob M. Bailey (Independent Researcher; [ORCID 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint:** [`JAK2_Translational_Pharmacology_Preprint.pdf`](JAK2_Translational_Pharmacology_Preprint.pdf) | [`JAK2_Translational_Pharmacology_Preprint.md`](JAK2_Translational_Pharmacology_Preprint.md)  
**Preprint DOI:** `[ZENODO_DOI_PLACEHOLDER]`

---

## Summary of Findings

This repository archives all code, empirical summary tables, 300-DPI figures, and PDF build pipelines for a five-pillar translational pharmacology audit of human **JAK2** (`ENSG00000096968`, UniProt `O60674`):

1. **Broad DepMap 24Q4 & Open Targets 26.12 Genetics (`depmap_jak2_analysis.py`):** Across `1,178` DepMap 24Q4 and `1,361` Open Targets 26.12 CRISPR screens (`1,160` documented Broad 24Q4 `PatientID` donors + `150` post-24Q4 model-ID fallbacks = `1,310` clusters), *JAK2* essentiality bifurcates across *MPL* (*JAK2* V617F erythroleukemia; HEL/HEL 92.1.7 collapsed to duplicate donor `PT-q4K2cp`) and *CSF2RB* (non-circular wild-type myeloid stratification: `5/6` essential, `83.3%`, donor median `−0.8991`, `q = 1.08 × 10⁻¹¹`) alongside universal *BCL2L1* co-addiction (`r = +0.5111`, `q = 3.66 × 10⁻³`). Physical mapping of all `13` DepMap *JAK2* sgRNAs (Avana, KY, Humagne) to `ENST00000381652` reveals `12/13` cut N-terminal FERM/SH2 exons `3–11`, `0/13` cut the JH1 kinase domain (`Exons 19–25`), and `0/9` Avana/KY guides reach retained 3′-kinase exons of *PCM1–JAK2*.
2. **Six-Cohort Human NCBI GEO Bulk RNA-seq & CellGemma Audit (`geo_jak2_rnaseq_audit.py`):** Across `6` human cohorts (`GSE229712`, `GSE69827`, `GSE190517`, `GSE102534`, `GSE145802`, `GSE351196`; `16` contrasts, `82` unique profiles), primary PV CD34+ HSCs activate *CISH* (`+3.14`), *PIM1* (`+1.98`), *MYC* (`+1.76`), and *CD274* (`+1.10`), acute ruxolitinib and Type II CHZ868 collapse this axis (while JAK1-only itacitinib yields `0` DEGs), and persisters reactivate *DUSP6*, *CCND2*, and *BCL2L1*. Auditing five archived zero-shot CellGemma runs (`cellgemma_jak2_predictions.json`) exposes `28.5%–31.6%` ribosomal (`+RPL/+RPS`) upregulation attractors driving empirical anti-concordance (`21.7%–34.7%` in SET-2 NoRibo, `p ≤ 6.83 × 10⁻⁵`).
3. **27-Quarter FDA FAERS & 2026 DailyMed Audit (`faers_jak2_analysis.py`):** Deduplicating all `27` official FDA FAERS ASCII QDE archives (`2020Q1–2026Q3`; `60,429` FDA-deleted cases purged → canonical `N = 9,779,939` unique surviving cases; `ROLE_COD == 'DN'` excluded; strict `INDI_DRUG_SEQ`-to-PS linkage) segregates `7,405` topical OPZELURA cream reports (`4,272` in `2026Q1–Q3` alone, `10.1×` oral MPN JAKAFI) and `3,272` GVHD reports from `20,623` oral MPN ruxolitinib reports. Strictly disjoint MPN contrasts isolate fedratinib Wernicke encephalopathy (`OR 688.88`, `q = 5.59 × 10⁻⁴⁰`), momelotinib neuropathy (`OR 3.39`, `q = 2.66 × 10⁻¹¹`) with anemia sparing (`OR 0.79`, `q = 0.039`), pacritinib diarrhea (`OR 5.26`) with `10.9×` lower opportunistic infection, and post-initiation fluconazole DDIs (thrombocytopenia `OR 2.66`, `q = 0.0032`, median `+200.0` days) versus null pre-existing statin (`−170.0` days) and levothyroxine (`−261.0` days) controls.
4. **18-Crystal 3D Structure & gemmi Lattice SASA Atlas (`pdb_jak2_structure_sasa.py`):** Direct coordinate and 160-point Fibonacci Shrake–Rupley SASA analysis across `18` human JAK2 crystals (`1.30–2.65 Å`) spanning JH1 Type I (`8BXH`, `9T1U`, `6WTN`, `8BPV`, `6VNE`, `6WTO`, `6WTQ`, `6WTP`), JH1 Type II DFG-out (`3UGC`, `7TEU`), JH2 WT/V617F (`4FVQ`, `4FVR`, `4FVP`, `6G3C`, `8B9E`, `8B9H`, `7F7W`), and FERM–SH2 (`6E2Q`) quantifies crystal-packing burial via `gemmi` (up to `−76.49 Å²` on `7F7W` and `−43.14 Å²` on `6VNE`) and maps resolved-`NZ` surface lysines (`occupancy > 0.0`).
5. **Offline RDKit Dual-Domain PROTAC Validation (`validate_jak2_protacs_rdkit.py`):** Validates `6` crystal-anchored JH1 Type I/II and JH2 V617F PROTAC blueprints (`JAK2-DEG-1`..`JAK2-DEG-6`) against `6` clinical/literature benchmarks (`0` PAINS, `0` unassigned stereocenters, authentic `C4-(S)`-lenalidomide and unmethylated `(2S,4R)`-VH032 `CID 89702519`, `14/14` unit tests including `7` negative controls).

---

## Reproducibility

```bash
python3 depmap_jak2_analysis.py
python3 geo_jak2_rnaseq_audit.py
python3 faers_jak2_analysis.py
python3 pdb_jak2_structure_sasa.py
python3 validate_jak2_protacs_rdkit.py
python3 make_jak2_figures.py
python3 build_pdf.py
```

All tracked scripts resolve paths relative to `Path(__file__).resolve().parent` and cache raw public downloads in `.cache/` (gitignored) for 100% offline deterministic replay.

## License

Code is released under the MIT License; manuscript, figures, and summary tables are released under CC-BY-4.0.

# Receptor-Scaffold Genetics, Indication-Stratified Pharmacovigilance, and Structure-Guided JH1/JH2 PROTAC Design for Oncogenic JAK2

Not yet passed internal AI review.

[![Source and artifact checks](https://github.com/jmbailey-bio/JAK2/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/JAK2/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24939746.svg)](https://doi.org/10.5281/zenodo.24939746)

**Author:** Jacob M. Bailey (Independent Researcher; [ORCID 0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint:** [`JAK2_Translational_Pharmacology_Preprint.pdf`](JAK2_Translational_Pharmacology_Preprint.pdf) | [`JAK2_Translational_Pharmacology_Preprint.md`](JAK2_Translational_Pharmacology_Preprint.md)  
**Preprint DOI:** [10.5281/zenodo.24939746](https://doi.org/10.5281/zenodo.24939746)

---

## Summary of Findings

This repository archives all code, empirical summary tables, 300-DPI figures, and PDF build pipelines for a five-pillar translational pharmacology audit of human **JAK2** (`ENSG00000096968`, UniProt `O60674`):

1. **Broad DepMap 24Q4 & Open Targets 26.12 Genetics (`depmap_jak2_analysis.py`):** Across `1,178` DepMap 24Q4 and `1,361` Open Targets 26.12 CRISPR screens (`1,160` documented Broad 24Q4 `PatientID` donors + `150` post-24Q4 model-ID fallbacks = `1,310` clusters), *JAK2* essentiality bifurcates across *MPL* (*JAK2* V617F erythroleukemia; HEL/HEL 92.1.7 collapsed to duplicate donor `PT-q4K2cp`, `CN_MPL = 4.0`) and exogenous-cytokine-gated *CSF2RB* (non-circular wild-type myeloid stratification: `5/6` essential, `83.3%`, donor median `−0.8991`, `q = 1.99 × 10⁻¹⁰` vs. strictly measured WT diploid solid reference `355 models / 350 donors`; `4/5` cultured in recombinant GM-CSF/G-CSF media) with universal *BCL2L1* co-dependency (`r = +0.5111`, `q = 3.66 × 10⁻³`, median `−1.5110` vs. *BCL2* `−0.1582`). Mapping all `13` DepMap *JAK2* sgRNAs to `ENST00000381652` and exact UniProt `O60674` intervals shows `12/13` cut exons `3–11` upstream of V617F (`8` FERM, `2` FERM–SH2 linker, `0` SH2, `2` SH2–JH2 linker), `0/13` cut JH1 (`Exons 19–25`), and `0/9` Avana/KY guides reach either `PCM1–JAK2` junction in Avana-screened `Mac-2A` (`+0.1997`, Exon 17 and dominant Exon 18; `1/4` Humagne cuts Exon 17 only).
2. **Six-Cohort Human NCBI GEO Bulk RNA-seq & CellGemma Audit (`geo_jak2_rnaseq_audit.py`):** Across `6` human cohorts (`GSE229712`, `GSE69827`, `GSE190517`, `GSE102534`, `GSE145802`, `GSE351196`; `17` contrasts, `84` unique profiles), donor-deduplicated primary PV CD34+ HSCs (`14` unique patients vs. `7` control libraries after reassigning `PID94_HSC` and removing repeat `PID115star_HSC`) elevate *CISH* (`+2.89`), *PIM1* (`+1.72`), *MYC* (`+1.34`), and *CD274* (`+1.07`); time-matched SET-2 `4 h` ruxolitinib (`78` FDR DEGs; DESeq v1.10.1) collapses *DUSP6* (`−3.26`), *CISH* (`−2.46`), *PIM1* (`−2.30`), and *BCL2L1* (`−1.24`); HEL `48 h` itacitinib yields `0` nominal DEGs vs. `156` nominal DEGs under ruxolitinib (`0` FDR at `n = 2`); and persisters diverge by line. Auditing all `5` archived CellGemma runs (`cellgemma_jak2_predictions.json`) exposes `28.5%–31.3%` upregulated structural ribosomal subunits (`70–74` cytosolic `RPL/RPS` + `2–8` mitochondrial `MRPL/MRPS`), yielding null concordance on time-matched SET-2 `4 h` ruxolitinib (`47.25%`, `p = 0.675`) and anti-concordance on fedratinib/momelotinib/KO/PROTAC (`22.9%–37.0%`, `p ≤ 0.034`) as well as `4/5` runs on SET-2 `48 h*` (`21.7%–34.7%`, `p ≤ 6.83 × 10⁻⁵`; momelotinib `42.7%`, `p = 0.072`) and MHH-CALL4 CHZ868 (`15.8%–29.6%`, `p ≤ 3.11 × 10⁻⁵`; momelotinib `41.3%`, `p = 0.084`).
3. **27-Quarter FDA FAERS & June–July 2026 DailyMed Audit (`faers_jak2_analysis.py`):** Deduplicating all `27` official FDA FAERS ASCII QDE archives (`2020Q1–2026Q3`; `60,429` FDA-deleted cases purged → `N = 9,779,939` surviving cases; `ROLE_COD == 'DN'` excluded; strict `INDI_DRUG_SEQ`-to-PS linkage) resolves `3,531` oral JAKAFI/JAKAVI reports miscoded `route='TOPICAL'` (`3,362` in `2026Q1–Q3`; `1,912` MPN), cleanly separating `3,833` topical ruxolitinib reports (`3,504` explicit OPZELURA) and `3,619` GVHD reports from `22,535` primary oral MPN ruxolitinib reports (`20,623` in strict route-concordant sensitivity; `N = 30,885` MPN background). Purified disjoint contrasts isolate fedratinib exact Wernicke encephalopathy (`OR 141.87`; Wernicke/thiamine composite `OR 752.75`), pacritinib strict diarrhea (`21.82%`, `OR 6.55`) with lower strict herpes zoster (`OR 0.16`), momelotinib peripheral neuropathy (`5.09%`, `OR 3.39`; Section 6.1) with route-sensitive anemia (`OR 0.815, p = 0.0515` primary; `OR 0.785, q = 0.0366` sensitivity) and disaggregated AML transformation (`OR 4.51`; secondary lymphoma null), strict named withdrawal PTs (`0.34%` excluding splenomegaly), and non-causal fluconazole (`+200 d`, hemorrhage `OR 3.59`, thrombocytopenia `OR 2.58`), pure azole (`+190 d`, hemorrhage `OR 3.27`), and broad CYP3A4 inhibitor (`+193 d`, hemorrhage `OR 3.06`) associations calibrated against non-null statin/levothyroxine anemia (`OR 1.45–1.62`) and bleeding (`OR 1.36–1.41`) controls.
4. **18-Crystal Biological Assembly 1 & gemmi Lattice SASA Atlas (`pdb_jak2_structure_sasa.py`):** Direct Biological Assembly 1 coordinate analysis, Modi–Dunbrack `D1`/`D2` DFG classification, and 160-point Fibonacci Shrake–Rupley SASA across `18` human JAK2 crystals (`1.30–2.65 Å`) with dynamic fractional-box `gemmi` symmetry-mate lattices quantifies crystal-packing burial (`7F7W −76.49 Å²`, `8BPV −36.98 Å²`, `8BXH −20.63 Å²`, `7TEU −15.10 Å²`, `6WTQ −13.58 Å²`, `6VNE Assembly 1 chain B −9.82 Å²`) and maps resolved-`NZ` surface lysines (`7TEU` led by `K1030` `110.7 Å²`).
5. **Offline RDKit Benchmarking of Untested Dual-Domain PROTAC Blueprints (`validate_jak2_protacs_rdkit.py`):** Benchmarks `6` untested computational JH1 Type I/II and pan-JH2 (`6G3C`/`8B9E` tool warhead) PROTAC blueprints (`JAK2-DEG-1`..`JAK2-DEG-6`) against `6` references (`0` PAINS, `0` unassigned stereocenters, authentic `C4-(S)`-lenalidomide and unmethylated `(2S,4R)`-VH032 `CID 89702519`, exact crystallized CCD warhead connectivity including authentic 42-atom `7TEU I6C` core, full AbbVie `MPS`, `hERG` proxy, and `Brenk` alert disclosure, `16/16` automated unit tests including `8` negative controls).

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

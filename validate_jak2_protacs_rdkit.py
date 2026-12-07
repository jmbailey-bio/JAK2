#!/usr/bin/env python3
"""Standalone 100% Offline RDKit Physicochemical, Stereochemical, Regioisomeric,
bRo5, hERG/QTc Risk, and Negative-Control Validation Suite for Crystal-Anchored
JH1 (Type I & Type II DFG-Out) and JH2 (V617F Pseudokinase) JAK2 PROTAC Blueprints.

Validates:
  - 6 Clinical & Literature Benchmarks:
      * REF-Ruxolitinib  (JAKAFI, 9T1U/6WTN CCD RXT, Type I JAK1/2)
      * REF-Fedratinib   (INREBIC, 6VNE CCD 2TA, Type I JAK2 > JAK1)
      * REF-Pacritinib   (VONJO, 8BPV CCD 6T3, Type I Macrocycle JAK2/IRAK1)
      * REF-Momelotinib  (OJJAARA, 8BXH CCD C87, Type I JAK1/2/ACVR1)
      * REF-CHZ868       (PubChem CID 91885989, Type II DFG-out, PMID: 26175413)
      * REF-SJ988497     (PubChem CID 155599193, St. Jude 6WTQ-CRBN PROTAC benchmark,
                          PMID: 34110416, assigned active (S)-glutarimide)
  - 6 Untested Computational Crystal-Anchored JAK2 PROTAC Blueprints (JAK2-DEG-1..6):
      * JAK2-DEG-1: JH1 Type I Ruxolitinib-2-anilino-benzamide (9T1U/6WTQ exit) -> C4-(S)-Lenalidomide
      * JAK2-DEG-2: JH1 Type I Fedratinib (6VNE BioAsm1 CAT=27.17 A^2; phenoxy-O attachment, JAK1-sparing) -> PEG2 -> C4-(S)-Lenalidomide
      * JAK2-DEG-3: JH1 Type II DFG-Out YLIU-04-105-1 (7TEU C01=60.38 A^2; piperazine-N attachment, exact I6C 3-heteroaryl-4-methylbenzamide core) -> PEG1 -> C4-(S)-Lenalidomide
      * JAK2-DEG-4: JH1 Type II DFG-Out YLIU-04-105-1 (7TEU C01=60.38 A^2; piperazine-N attachment, exact I6C core) -> PEG2 -> Unmethylated (2S,4R)-VH032
      * JAK2-DEG-5: JH2 Pan-WT/V617F Tool Compound 2 (6G3C O24=36.16 A^2; BI-D1870/RSK analog) -> PEG2 -> C4-(S)-Lenalidomide
      * JAK2-DEG-6: JH2 Pan-WT/V617F Tool Z902-A3 (8B9E C21=30.19 A^2; low-affinity micromolar hit) -> PEG2 -> Unmethylated (2S,4R)-VH032
  - 16 Automated RDKit Unit Tests (including 8 Negative Controls strictly rejecting
    C5-lenalidomide, C7-lenalidomide, (R)-lenalidomide, cis-(2S,4S)-VH032,
    benzylic-methylated (S)-Me-VH032 [PubChem CID 122422951], unassigned chiral
    centers, invalid pentavalent carbon, AND rearranged 7TEU I6C positional isomers,
    plus positive crystallized warhead-core substructure verification across all 6 PROTACs).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, FilterCatalog, Lipinski, QED, rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey

RDLogger.DisableLog("rdApp.*")

BASE_DIR = Path(__file__).resolve().parent

# Authentic C4-(S)-lenalidomide SMARTS (substituent strictly at C4 adjacent to isoindolinone CH2)
C4_LEN_SMARTS = Chem.MolFromSmarts("[#6;H2]1-[#7](-[#6;H1]2-[#6;H2]-[#6;H2]-[#6](=O)-[#7]-[#6]2=O)-[#6](=O)-c2cccc([!#1])c21")
GLUTARIMIDE_CHIRAL_SMARTS = Chem.MolFromSmarts("[#6;H1]1(-[#7]2-[#6;H2]-c3ccccc3-[#6]2=O)-[#6;H2]-[#6;H2]-[#6](=O)-[#7]-[#6]1=O")

# Authentic UNMETHYLATED (2S,4R)-VH032 SMARTS (PubChem CID 89702519; strictly requires benzylic CH2 [#6;H2], rejecting methylated CID 122422951!)
VH032_UNMETH_SMARTS = Chem.MolFromSmarts("CC(C)(C)[#6;H1]([#7;H1]C=O)C(=O)N1C[#6;H1](O)C[#6;H1]1C(=O)[#7;H1][#6;H2]c2ccc(-c3scnc3C)cc2")

# Basic aliphatic amine at pH 7.4 (protonatable non-amide, non-sulfonamide, non-aniline N -> key hERG pharmacophore)
BASIC_ALIPH_AMINE_SMARTS = Chem.MolFromSmarts("[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(N-a);!$(N=C);!$(N#C)]")

# Exact crystallized CCD warhead heavy-atom cores (retaining 100% of crystallized ring connectivity;
# removing ONLY the replaced terminal solvent-exposed exit substituent)
CRYSTAL_WARHEAD_CORES: dict[str, tuple[str, str]] = {
    "JAK2-DEG-1": ("RXT/U8J (9T1U/6WTQ)", "N#CC[C@H](C1CCCC1)n1cc(-c2nc(Nc3ccc(C=O)cc3)nc3[nH]ccc23)cn1"),
    "JAK2-DEG-2": ("2TA des-ethylpyrrolidine (6VNE)", "Cc1cnc(Nc2ccc(O)cc2)nc1Nc1cccc(S(=O)(=O)NC(C)(C)C)c1"),
    "JAK2-DEG-3": ("I6C des-ethyl 42-atom core (7TEU)", "O=C(Nc1cc(CN2CCNCC2)cc(C(F)(F)F)c1)c1ccc(C)c(-c2ccc3nc(NC(=O)C4CC4)cn3n2)c1"),
    "JAK2-DEG-4": ("I6C des-ethyl 42-atom core (7TEU)", "O=C(Nc1cc(CN2CCNCC2)cc(C(F)(F)F)c1)c1ccc(C)c(-c2ccc3nc(NC(=O)C4CC4)cn3n2)c1"),
    "JAK2-DEG-5": ("EKT full 29-atom core (6G3C)", "CC(C)CCN1c2nc(Nc3cc(F)c(O)c(F)c3)ncc2N(C)C(=O)C1(C)C"),
    "JAK2-DEG-6": ("Q7F full 24-atom core (8B9E)", "Cc1ccsc1CN(C)Cc1nc(N)nc(Nc2ccccc2)n1"),
}

COMPOUNDS: list[dict[str, Any]] = [
    # --- 6 Clinical & Literature Benchmarks ---
    {
        "ID": "REF-Ruxolitinib",
        "Name": "Ruxolitinib (JAKAFI, Type I JAK1/2)",
        "Class": "Clinical_Ref_TypeI",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "9T1U/6WTN (RXT)",
        "E3_Ligase": "None",
        "Selectivity_Profile": "Dual JAK1/JAK2 Type I (MPN & GVHD SOC)",
        "SMILES": "N#CC[C@H](C1CCCC1)n2cc(cn2)c3ncnc4[nH]ccc34",
    },
    {
        "ID": "REF-Fedratinib",
        "Name": "Fedratinib (INREBIC, Type I JAK2/FLT3)",
        "Class": "Clinical_Ref_TypeI",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "6VNE (2TA)",
        "E3_Ligase": "None",
        "Selectivity_Profile": "JAK2 > JAK1 Type I (thiamine/Wernicke Boxed Warning)",
        "SMILES": "Cc1cnc(Nc2ccc(OCCN3CCCC3)cc2)nc1Nc4cccc(c4)S(=O)(=O)NC(C)(C)C",
    },
    {
        "ID": "REF-Pacritinib",
        "Name": "Pacritinib (VONJO, Type I Macrocycle)",
        "Class": "Clinical_Ref_TypeI",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "8BPV (6T3)",
        "E3_Ligase": "None",
        "Selectivity_Profile": "JAK2/IRAK1/FLT3/ACVR1 JAK1-sparing macrocycle (severe TCP)",
        "SMILES": "C1CCN(C1)CCOc2ccc3Nc4nccc(n4)c5cccc(COC/C=C/COCc2c3)c5",
    },
    {
        "ID": "REF-Momelotinib",
        "Name": "Momelotinib (OJJAARA, Type I JAK1/2/ACVR1)",
        "Class": "Clinical_Ref_TypeI",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "8BXH (C87)",
        "E3_Ligase": "None",
        "Selectivity_Profile": "JAK1/2 + ACVR1/ALK2 hepcidin-sparing (anemic MF)",
        "SMILES": "O=C(NCC#N)c1ccc(cc1)c2ccnc(Nc3ccc(cc3)N4CCOCC4)n2",
    },
    {
        "ID": "REF-CHZ868",
        "Name": "NVP-CHZ868 (Type II DFG-out Ref, PMID:26175413)",
        "Class": "Preclinical_Ref_TypeII",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "3UGC/7TEU class",
        "E3_Ligase": "None",
        "Selectivity_Profile": "Type II DFG-out (reverses Type I persistence)",
        "SMILES": "CC1=C(C=CC2=C1N=C(N2C)NC3=C(C=C(C=C3)F)F)OC4=CC(=NC=C4)NC(=O)C",
    },
    {
        "ID": "REF-SJ988497",
        "Name": "SJ988497 (St. Jude CRBN PROTAC Ref, PMID:34110416)",
        "Class": "Literature_PROTAC_Ref",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "6WTQ (U8J)",
        "E3_Ligase": "CRBN_Pomalidomide",
        "Selectivity_Profile": "Published JH1 CRBN degrader (assigned (S)-glutarimide)",
        "SMILES": "CCCn1cc(-c2nc(Nc3ccc(C(=O)NCCCCNc4cccc5c4C(=O)N([C@H]4CCC(=O)NC4=O)C5=O)cc3)nc3[nH]ccc23)cn1",
    },
    # --- 6 Untested Computational Crystal-Anchored JAK2 PROTAC Blueprints ---
    {
        "ID": "JAK2-DEG-1",
        "Name": "Rux-2Anil-PipRigid-C4Len (JH1 Type I CRBN Blueprint)",
        "Class": "Novel_PROTAC_JH1_TypeI_CRBN",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "9T1U/6WTQ (C04=69.4A^2; benzamide-C)",
        "E3_Ligase": "CRBN",
        "Selectivity_Profile": "Untested JH1 Type I blueprint (rigid piperazine linker; High hERG proxy)",
        "SMILES": "N#CC[C@H](C1CCCC1)n1cc(-c2nc(Nc3ccc(C(=O)N4CCN(CC(=O)Nc5cccc6c5CN([C@H]5CCC(=O)NC5=O)C6=O)CC4)cc3)nc3[nH]ccc23)cn1",
    },
    {
        "ID": "JAK2-DEG-2",
        "Name": "Fed-PEG2-C4Len (JH1 JAK1-Sparing CRBN Blueprint)",
        "Class": "Novel_PROTAC_JH1_JAK1Sparing_CRBN",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "6VNE Asm1 (CAT=27.2A^2; phenoxy-O)",
        "E3_Ligase": "CRBN",
        "Selectivity_Profile": "Untested JAK1-sparing JH1 blueprint (BasN neutralized 1->0, Low hERG proxy)",
        "SMILES": "Cc1cnc(Nc2ccc(OCCOCC(=O)Nc3cccc4c3CN([C@H]3CCC(=O)NC3=O)C4=O)cc2)nc1Nc1cccc(S(=O)(=O)NC(C)(C)C)c1",
    },
    {
        "ID": "JAK2-DEG-3",
        "Name": "YLIU-TypeII-PEG1-C4Len (JH1 DFG-Out CRBN Blueprint)",
        "Class": "Novel_PROTAC_JH1_TypeII_CRBN",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "7TEU (C01=60.4A^2; piperazine-N)",
        "E3_Ligase": "CRBN",
        "Selectivity_Profile": "Untested Type II DFG-out CRBN blueprint (exact I6C core; High hERG proxy)",
        "SMILES": "Cc1ccc(C(=O)Nc2cc(CN3CCN(C(=O)COCC(=O)Nc4cccc5c4CN([C@H]4CCC(=O)NC4=O)C5=O)CC3)cc(C(F)(F)F)c2)cc1-c1ccc2nc(NC(=O)C3CC3)cn2n1",
    },
    {
        "ID": "JAK2-DEG-4",
        "Name": "YLIU-TypeII-PEG2-VH032 (JH1 DFG-Out VHL Blueprint)",
        "Class": "Novel_PROTAC_JH1_TypeII_VHL",
        "Domain_Target": "JH1_Kinase",
        "PDB_Anchor": "7TEU (C01=60.4A^2; piperazine-N)",
        "E3_Ligase": "VHL",
        "Selectivity_Profile": "Untested Type II DFG-out VHL pair (exact I6C core; MW>1000, High hERG proxy)",
        "SMILES": "Cc1ccc(C(=O)Nc2cc(CN3CCN(C(=O)COCCOCC(=O)N[C@H](C(=O)N4C[C@H](O)C[C@H]4C(=O)NCc4ccc(-c5scnc5C)cc4)C(C)(C)C)CC3)cc(C(F)(F)F)c2)cc1-c1ccc2nc(NC(=O)C3CC3)cn2n1",
    },
    {
        "ID": "JAK2-DEG-5",
        "Name": "JH2-6G3C-PEG2-C4Len (Pan-JH2 Tool CRBN Blueprint)",
        "Class": "Novel_PROTAC_JH2_PanWT_V617F_CRBN",
        "Domain_Target": "JH2_Pseudokinase",
        "PDB_Anchor": "6G3C (O24=36.2A^2; phenol-O)",
        "E3_Ligase": "CRBN",
        "Selectivity_Profile": "Untested pan-JH2 (WT+V617F BI-D1870/RSK analog) CRBN blueprint (BasN=0)",
        "SMILES": "CC(C)CCN1c2nc(Nc3cc(F)c(OCCOCC(=O)Nc4cccc5c4CN([C@H]4CCC(=O)NC4=O)C5=O)c(F)c3)ncc2N(C)C(=O)C1(C)C",
    },
    {
        "ID": "JAK2-DEG-6",
        "Name": "JH2-8B9E-PEG2-VH032 (Pan-JH2 Tool VHL Blueprint)",
        "Class": "Novel_PROTAC_JH2_PanWT_V617F_VHL",
        "Domain_Target": "JH2_Pseudokinase",
        "PDB_Anchor": "8B9E (C21=30.2A^2; para-aryl)",
        "E3_Ligase": "VHL",
        "Selectivity_Profile": "Untested pan-JH2 (WT+V617F low-affinity Z902-A3) VHL blueprint (High hERG proxy)",
        "SMILES": "Cc1ccsc1CN(C)Cc1nc(N)nc(Nc2ccc(OCCOCC(=O)N[C@H](C(=O)N3C[C@H](O)C[C@H]3C(=O)NCc3ccc(-c4scnc4C)cc3)C(C)(C)C)cc2)n1",
    },
]


def verify_c4_s_lenalidomide(mol: Chem.Mol) -> tuple[bool, str]:
    if not mol.HasSubstructMatch(C4_LEN_SMARTS):
        return False, "Missing C4-substituted isoindolinone (CH2-adjacent) motif"
    matches = mol.GetSubstructMatches(GLUTARIMIDE_CHIRAL_SMARTS)
    if not matches:
        return False, "Missing glutarimide-isoindolinone core"
    chiral_dict = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    cfg = chiral_dict.get(matches[0][0], "MISSING")
    if cfg != "S":
        return False, f"Glutarimide stereocenter is ({cfg}), expected (S)"
    return True, "Authentic C4-(S)-lenalidomide"


def verify_unmethylated_vh032(mol: Chem.Mol) -> tuple[bool, str]:
    """Strictly verify authentic UNMETHYLATED (2S,4R)-VH032 (PubChem CID 89702519):
    requires benzylic -CH2- (rejects benzylic-methylated CID 122422951) AND exact
    tLeu(S) / Hyp(2S,4R) CIP stereochemistry.
    """
    matches = mol.GetSubstructMatches(VH032_UNMETH_SMARTS)
    if not matches:
        return False, "Missing unmethylated benzylic-CH2 VH032 core (rejects methylated analogues)"
    chiral_dict = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    m = matches[0]
    # Atom indices in VH032_UNMETH_SMARTS:
    # 4 = tLeu alpha-C (S), 12 = Hyp C4-OH (4R), 15 = Hyp C2-C=O (2S)
    tLeu_cfg = chiral_dict.get(m[4], "MISSING")
    hyp4_cfg = chiral_dict.get(m[12], "MISSING")
    hyp2_cfg = chiral_dict.get(m[15], "MISSING")
    if (tLeu_cfg, hyp4_cfg, hyp2_cfg) != ("S", "R", "S"):
        return False, f"VH032 stereocenters are tLeu({tLeu_cfg})/Hyp4({hyp4_cfg})/Hyp2({hyp2_cfg}), expected (S, R, S)"
    return True, "Authentic unmethylated (2S,4R)-VH032 (CID 89702519)"


def herg_qtc_risk_tier(clogp: float, basic_n: int, tpsa: float) -> tuple[str, float]:
    score = (
        1.5 * basic_n
        + max(0.0, clogp - 2.5) * 0.8
        + (1.0 if tpsa < 110.0 else 0.0)
        - (0.8 if tpsa >= 180.0 else 0.0)
    )
    score = round(max(0.0, score), 2)
    if basic_n >= 1 and (clogp >= 4.0 or (basic_n >= 2 and tpsa < 130.0)):
        tier = "High"
    elif basic_n >= 1 or clogp >= 5.0:
        tier = "Moderate"
    else:
        tier = "Low"
    return tier, score


def run_unit_tests(df: pd.DataFrame) -> list[dict[str, Any]]:
    tests: list[dict[str, Any]] = []

    def rec(tid: str, desc: str, passed: bool, detail: str) -> None:
        tests.append({"Test_ID": tid, "Description": desc, "Passed": passed, "Detail": detail})
        assert passed, f"RDKit Unit Test FAILED [{tid}]: {desc} -> {detail}"

    # T1: All 12 compounds sanitize cleanly
    rec("T1_Sanitization", "All 12 compounds parse, sanitize, and yield canonical SMILES & InChIKeys", len(df) == 12 and df["Canonical_SMILES"].notna().all(), f"n={len(df)}")

    # T2: Zero unassigned stereocenters across all 12 compounds
    unass = int(df["Unassigned_Stereocenters"].sum())
    rec("T2_Zero_Unassigned_Stereo", "Zero unassigned stereocenters across all 12 compounds", unass == 0, f"unassigned_total={unass}")

    # T3: Authentic C4-(S)-lenalidomide on all 4 CRBN PROTACs
    crbn_df = df[df["E3_Ligase"] == "CRBN"]
    crbn_ok = all(crbn_df["E3_Stereo_Check"].str.startswith("Authentic C4-(S)"))
    rec("T3_Authentic_C4_S_Lenalidomide", "All 4 CRBN PROTACs carry authentic C4-(S)-lenalidomide (CH2-adjacent)", crbn_ok and len(crbn_df) == 4, f"n_crbn={len(crbn_df)}")

    # T4: Authentic unmethylated (2S,4R)-VH032 on both VHL PROTACs
    vhl_df = df[df["E3_Ligase"] == "VHL"]
    vhl_ok = all(vhl_df["E3_Stereo_Check"].str.startswith("Authentic unmethylated (2S,4R)-VH032"))
    rec("T4_Authentic_Unmethylated_VH032", "Both VHL PROTACs carry authentic unmethylated (2S,4R)-VH032 (CID 89702519)", vhl_ok and len(vhl_df) == 2, f"n_vhl={len(vhl_df)}")

    # T5: Zero PAINS alerts across all 6 novel JAK2 PROTAC hypotheses
    nov = df[df["ID"].str.startswith("JAK2-DEG")]
    nov_pains = int(nov["PAINS_Alerts"].sum())
    rec("T5_Zero_PAINS_Novel_PROTACs", "Strictly 0 PAINS alerts across all 6 crystal-anchored JAK2 PROTACs", nov_pains == 0 and len(nov) == 6, f"novel_pains={nov_pains}")

    # T6: Dual-domain coverage (both JH1 kinase Type I/II and JH2 V617F pseudokinase)
    jh1_n = int((nov["Domain_Target"] == "JH1_Kinase").sum())
    jh2_n = int((nov["Domain_Target"] == "JH2_Pseudokinase").sum())
    rec("T6_Dual_Domain_JH1_JH2", "Novel PROTAC panel spans both JH1 kinase (n=4) and JH2 V617F pseudokinase (n=2)", jh1_n == 4 and jh2_n == 2, f"JH1={jh1_n}, JH2={jh2_n}")

    # T7: Fedratinib exit-vector basic amine neutralization (BasN 1 -> 0 in JAK2-DEG-2)
    fed_bn = int(df.loc[df["ID"] == "REF-Fedratinib", "Basic_Aliphatic_N"].iloc[0])
    deg2_bn = int(df.loc[df["ID"] == "JAK2-DEG-2", "Basic_Aliphatic_N"].iloc[0])
    deg5_bn = int(df.loc[df["ID"] == "JAK2-DEG-5", "Basic_Aliphatic_N"].iloc[0])
    rec("T7_Basic_Amine_Neutralization", "Exit-vector linker design eliminates basic aliphatic N in JAK2-DEG-2 vs parent fedratinib and in JH2 JAK2-DEG-5", fed_bn == 1 and deg2_bn == 0 and deg5_bn == 0, f"Fed={fed_bn}, DEG2={deg2_bn}, DEG5={deg5_bn}")

    # T8 (NC1): Reject C5-lenalidomide regioisomer
    m_c5 = Chem.MolFromSmiles("O=C1CC[C@H](N2Cc3cc(NC(=O)C)ccc3C2=O)C(=O)N1")
    ok_c5, msg_c5 = verify_c4_s_lenalidomide(m_c5)
    rec("T8_NC1_Reject_C5_Lenalidomide", "Negative control: C5-lenalidomide regioisomer MUST be rejected", not ok_c5, msg_c5)

    # T9 (NC2): Reject C7-lenalidomide regioisomer (adjacent to C=O)
    m_c7 = Chem.MolFromSmiles("O=C1CC[C@H](N2Cc3cccc(NC(=O)C)c3C2=O)C(=O)N1")
    ok_c7, msg_c7 = verify_c4_s_lenalidomide(m_c7)
    rec("T9_NC2_Reject_C7_Lenalidomide", "Negative control: C7-lenalidomide regioisomer MUST be rejected", not ok_c7, msg_c7)

    # T10 (NC3): Reject wrong (R)-glutarimide lenalidomide epimer
    m_r = Chem.MolFromSmiles("O=C1CC[C@@H](N2Cc3c(NC(=O)C)cccc3C2=O)C(=O)N1")
    ok_r, msg_r = verify_c4_s_lenalidomide(m_r)
    rec("T10_NC3_Reject_R_Lenalidomide", "Negative control: (R)-glutarimide lenalidomide epimer MUST be rejected", not ok_r, msg_r)

    # T11 (NC4): Reject inactive cis-Hyp(2S,4S)-VH032 diastereomer
    m_cis = Chem.MolFromSmiles("CC(=O)N[C@H](C(=O)N1C[C@@H](O)C[C@H]1C(=O)NCc1ccc(-c2scnc2C)cc1)C(C)(C)C")
    ok_cis, msg_cis = verify_unmethylated_vh032(m_cis)
    rec("T11_NC4_Reject_cis_2S4S_VH032", "Negative control: inactive cis-(2S,4S)-VH032 diastereomer MUST be rejected", not ok_cis, msg_cis)

    # T12 (NC5): Reject benzylic-methylated (S)-Me-VH032 analogue (PubChem CID 122422951)
    m_mevhl = Chem.MolFromSmiles("CC(=O)N[C@H](C(=O)N1C[C@H](O)C[C@H]1C(=O)N[C@@H](C)c1ccc(-c2scnc2C)cc1)C(C)(C)C")
    ok_me, msg_me = verify_unmethylated_vh032(m_mevhl)
    rec("T12_NC5_Reject_Methylated_VH032", "Negative control: benzylic-methylated (S)-Me-VH032 analogue MUST be rejected", not ok_me, msg_me)

    # T13 (NC6): Reject racemic / unassigned stereocenter
    m_rac = Chem.MolFromSmiles("O=C1CCC(N2Cc3c(N)cccc3C2=O)C(=O)N1")
    cc_rac = Chem.FindMolChiralCenters(m_rac, includeUnassigned=True)
    rec("T13_NC6_Reject_Unassigned_Stereo", "Negative control: racemic unassigned stereocenter MUST be flagged", any(cfg == "?" for _, cfg in cc_rac), f"chiral={cc_rac}")

    # T14 (NC7): Reject invalid pentavalent carbon SMILES
    m_inv = Chem.MolFromSmiles("C(C)(C)(C)(C)C")
    rec("T14_NC7_Reject_Invalid_Valence", "Negative control: invalid pentavalent carbon SMILES MUST return None", m_inv is None, f"mol={m_inv}")

    # T15: Exact crystallized CCD warhead-core connectivity across ALL 6 novel PROTAC blueprints
    wh_ok_list: list[str] = []
    wh_fail_list: list[str] = []
    for pid, (core_lbl, core_smi) in CRYSTAL_WARHEAD_CORES.items():
        p_smi = str(df.loc[df["ID"] == pid, "Canonical_SMILES"].iloc[0])
        p_mol = Chem.MolFromSmiles(p_smi)
        c_mol = Chem.MolFromSmiles(core_smi)
        if p_mol is not None and c_mol is not None and p_mol.HasSubstructMatch(c_mol, useChirality=True):
            wh_ok_list.append(f"{pid}:{core_lbl.split()[0]}")
        else:
            wh_fail_list.append(pid)
    rec(
        "T15_Exact_Crystallized_Warhead_Connectivity",
        "All 6 PROTAC blueprints preserve exact crystallized CCD warhead connectivity (RXT/U8J, 2TA, I6C 42-atom core, EKT, Q7F)",
        len(wh_fail_list) == 0 and len(wh_ok_list) == 6,
        f"matched={len(wh_ok_list)}/6 ({','.join(wh_ok_list)})",
    )

    # T16 (NC8): Reject rearranged positional isomer of 7TEU I6C warhead (2-methyl-5-heteroaryl vs authentic 4-methyl-3-heteroaryl)
    m_i6c_bad = Chem.MolFromSmiles(
        "Cc1ccc(-c2ccc3nc(NC(=O)C4CC4)cn3n2)cc1C(=O)Nc1cc(CN2CCN(C(=O)COCC(=O)Nc3cccc4c3CN([C@H]3CCC(=O)NC3=O)C4=O)CC2)cc(C(F)(F)F)c1"
    )
    i6c_true_core = Chem.MolFromSmiles(CRYSTAL_WARHEAD_CORES["JAK2-DEG-3"][1])
    bad_matched = m_i6c_bad.HasSubstructMatch(i6c_true_core, useChirality=True)
    rec(
        "T16_NC8_Reject_I6C_Positional_Isomer",
        "Negative control: rearranged 2-methyl-5-heteroaryl 7TEU I6C positional isomer MUST be rejected",
        not bad_matched,
        f"matches_authentic_42atom_I6C_core={bad_matched}",
    )

    return tests


def main() -> None:
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    rows: list[dict[str, Any]] = []
    for c in COMPOUNDS:
        mol = Chem.MolFromSmiles(c["SMILES"])
        assert mol is not None, f"Invalid SMILES for {c['ID']}"
        Chem.SanitizeMol(mol)
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        inchikey = MolToInchiKey(mol)

        chiral = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        n_defined = sum(1 for _, cfg in chiral if cfg in ("R", "S"))
        n_unassigned = sum(1 for _, cfg in chiral if cfg == "?")

        if c["E3_Ligase"] == "CRBN":
            ok_e3, msg_e3 = verify_c4_s_lenalidomide(mol)
            assert ok_e3, f"{c['ID']} failed CRBN check: {msg_e3}"
        elif c["E3_Ligase"] == "VHL":
            ok_e3, msg_e3 = verify_unmethylated_vh032(mol)
            assert ok_e3, f"{c['ID']} failed VHL check: {msg_e3}"
        elif c["E3_Ligase"] == "CRBN_Pomalidomide":
            msg_e3 = "Published C4-(S)-pomalidomide ref"
        else:
            msg_e3 = "N/A (Monovalent Inhibitor)"

        mw = round(float(Descriptors.MolWt(mol)), 2)
        clogp = round(float(Crippen.MolLogP(mol)), 2)
        tpsa = round(float(rdMolDescriptors.CalcTPSA(mol)), 2)
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rotb = int(Lipinski.NumRotatableBonds(mol))
        arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
        fsp3 = round(float(rdMolDescriptors.CalcFractionCSP3(mol)), 3)
        qed_val = round(float(QED.qed(mol)), 3)
        basic_n = len(mol.GetSubstructMatches(BASIC_ALIPH_AMINE_SMARTS))
        abbvie_mps = round(abs(clogp - 3.0) + arom_rings + rotb, 2)
        bro5_viol = sum([mw > 1000, clogp > 7.5, hbd > 6, tpsa > 250, rotb > 20])
        herg_tier, herg_score = herg_qtc_risk_tier(clogp, basic_n, tpsa)

        pains_hits = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
        brenk_hits = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]

        rows.append(
            {
                "ID": c["ID"],
                "Name": c["Name"],
                "Class": c["Class"],
                "Domain_Target": c["Domain_Target"],
                "PDB_Anchor": c["PDB_Anchor"],
                "E3_Ligase": c["E3_Ligase"],
                "Selectivity_Profile": c["Selectivity_Profile"],
                "MW": mw,
                "cLogP": clogp,
                "TPSA": tpsa,
                "HBD": hbd,
                "HBA": hba,
                "RotBonds": rotb,
                "AromRings": arom_rings,
                "Fsp3": fsp3,
                "QED": qed_val,
                "Basic_Aliphatic_N": basic_n,
                "hERG_QTc_Risk_Score": herg_score,
                "hERG_QTc_Risk_Tier": herg_tier,
                "AbbVie_MPS": abbvie_mps,
                "bRo5_Violations": bro5_viol,
                "PAINS_Alerts": len(pains_hits),
                "PAINS_Details": ";".join(sorted(set(pains_hits))),
                "Brenk_Alerts": len(brenk_hits),
                "Brenk_Details": ";".join(sorted(set(brenk_hits))),
                "Defined_Stereocenters": n_defined,
                "Unassigned_Stereocenters": n_unassigned,
                "E3_Stereo_Check": msg_e3,
                "InChIKey": inchikey,
                "Canonical_SMILES": can_smi,
            }
        )

    df = pd.DataFrame(rows)
    tests = run_unit_tests(df)
    df.to_csv(BASE_DIR / "jak2_protac_candidates.csv", index=False)
    pd.DataFrame(tests).to_csv(BASE_DIR / "jak2_protac_unit_tests.csv", index=False)

    print(f"=== PILLAR 5: STANDALONE OFFLINE RDKIT JAK2 PROTAC VALIDATION COMPLETE ({len(tests)}/{len(tests)} TESTS PASSED) ===")
    print(
        df[
            [
                "ID", "Domain_Target", "E3_Ligase", "MW", "cLogP", "TPSA", "HBD", "RotBonds",
                "Basic_Aliphatic_N", "hERG_QTc_Risk_Tier", "AbbVie_MPS", "bRo5_Violations",
                "PAINS_Alerts", "Brenk_Alerts", "Defined_Stereocenters", "InChIKey",
            ]
        ].to_string(index=False)
    )
    print(f"\n--- Automated RDKit Unit Test & Negative-Control Suite ({len(tests)}/{len(tests)}) ---")
    print(pd.DataFrame(tests)[["Test_ID", "Passed", "Detail"]].to_string(index=False))


if __name__ == "__main__":
    main()

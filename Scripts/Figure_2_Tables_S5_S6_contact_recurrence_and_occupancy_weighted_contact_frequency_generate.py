#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figure 2. Combined panels A and B and formal Tables S5–S6.

Exports:
    * Figure_2.{png,jpg,pdf}
    * Temporary detailed audit CSVs; one consolidated source CSV.
    * Main_Figures/Figure_2_occupancy_weighted_barplot_data.xlsx (one submission workbook for both panels and all supporting data).
    * Formal S5–S6 with captions and notes; complete source data retained.
"""

from __future__ import annotations

import sys
import re
import warnings
import hashlib
import tempfile
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.transforms import ScaledTranslation

from Bio.PDB import PDBParser, NeighborSearch
from Bio.PDB.Polypeptide import is_aa
from scipy.spatial.distance import cdist

warnings.filterwarnings("ignore")

# =============================================================================
# Project configuration
# =============================================================================

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
sys.path.insert(0, str(PROJECT_ROOT))

import config as CONFIG
from config import OUT_DIR, DPI, MPL_RCPARAMS, PDB_DIR, PDB_INFO

OUT_DIR = CONFIG.OUT_DIR
PDB_DIR = CONFIG.PDB_DIR
PDB_INFO = CONFIG.PDB_INFO

FONT_FAMILY = getattr(CONFIG, "FONT_FAMILY", MPL_RCPARAMS.get("font.family", "Arial"))
FONT_SIZE = getattr(CONFIG, "FONT_SIZE", MPL_RCPARAMS.get("font.size", 9))
# Publication palette: Okabe–Ito categorical colors, with a light-to-dark blue
# scale for the ordered contact-frequency tiers in Panel A.
PANEL_A_TIER_COLORS = {
    "all_structures": "#0072B2",
    "five_or_six_structures": "#56B4E9",
    "four_or_fewer_structures": "#BFDFF2",
}
# Panel B: uniform bar colour
PANEL_B_ASSIGNED_COLOR = "#0072B2"
PANEL_B_ALL_CHAINS_COLOR = "#E69F00"
PANEL_B_ZERO_COLOR = "#000000"
plt.rcParams.update(MPL_RCPARAMS)
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["font.family"] = FONT_FAMILY
plt.rcParams["font.size"] = FONT_SIZE

SHARED_API_VERSION = "S5-S9-deduplicated-v1.5"
OUTPUT_DIR = Path(OUT_DIR) / "fig2_output"
FIG2_SOURCE_DATA_DIR = OUTPUT_DIR / "Main_Figures"
FIG2_SUPPLEMENTARY_DIR = OUTPUT_DIR / "Submission_Tables"
REVISION_DIR = Path(OUT_DIR) / "Table_S7_to_S9_output"
SOURCE_DATA_DIR = REVISION_DIR
SUPPLEMENTARY_DIR = REVISION_DIR / "Submission_Tables"


def out(name: str) -> Path:
    return OUTPUT_DIR / name


# =============================================================================
# Constants
# =============================================================================

DIST_CUT = 4.5
BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}
WATER_NAMES = {"HOH", "WAT", "DOD"}
FCUR_UNIPROT_RANGE = (18, 124)

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
    "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
    "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
    "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

STRUCTURE_SET_A = list(PDB_INFO.keys())
PDB_ID_B = "8BPE"
PDB_FILE_B = Path(PDB_DIR) / f"{PDB_ID_B}.pdb"

IGM_REGIONS = {
    "Cmu3": (345, 448),
    "Cmu4": (449, 558),
    "Tailpiece": (559, 576),
}

REFERENCE_FASTA = Path(PDB_DIR) / "O60667.fasta"
EXPECTED_REFERENCE_ACCESSION = "O60667"
EXPECTED_REFERENCE_LENGTH = 390
REFERENCE_FASTA_PROVENANCE = "uniprot_download"
REFERENCE_FASTA_SOURCE_URL = "https://rest.uniprot.org/uniprotkb/O60667.fasta"

# Binding-site labels and marginal occupancies follow the deposited 8BPE model.
# These are site-wise marginal values; their sum is a normalization denominator,
# not the number of receptors demonstrated to bind simultaneously.
SITE_ORDER = ["1f", "2f", "2b", "3f", "3b", "4f", "4b", "5b"]
SITE_OCCUPANCY = {
    "1f": 0.879, "2f": 0.092, "2b": 0.400, "3f": 0.790,
    "3b": 0.577, "4f": 0.412, "4b": 0.476, "5b": 0.079,
}
EXPECTED_OCCUPANCY_SUM = 3.705

SITE_TO_FC_CHAIN = {
    "1f": "S", "2f": "Q", "2b": "N", "3f": "P",
    "3b": "M", "4f": "O", "4b": "R", "5b": "I",
}

SITE_TO_PRIMARY_IG_CHAIN = {
    "1f": "K", "2f": "G", "2b": "H", "3f": "E",
    "3b": "F", "4f": "C", "4b": "D", "5b": "B",
}

CARBOHYDRATE_RESIDUE_NAMES = {
    "NAG", "NDG", "BMA", "MAN", "GLC", "GAL", "FUC", "FUL",
    "SIA", "NAN", "NEU", "XYS", "XYP", "ARA", "RIB", "BGC",
    "GLA", "GCU", "IDS", "G6D", "A2G", "MAL", "TRE", "SUC",
}

MUTATION_REFERENCE = {
    45: ("R", "R45A", 0.92, 1.79),
    58: ("C", "C58A", 3.87, 2.31),
    60: ("T", "T60A", -2.15, 1.10),
    63: ("S", "S63A", -0.26, 1.01),
    65: ("T", "T65A", -2.10, 0.71),
    66: ("N", "N66A", 0.04, 0.02),
    67: ("F", "F67A", 2.27, 1.17),
    69: ("K", "K69A", -1.64, 0.25),
    107: ("G", "G107A", 3.15, 1.52),
    109: ("N", "N109A", -1.26, 0.75),
    110: ("T", "T110A", 1.36, 0.87),
    111: ("D", "D111A", -2.77, 0.77),
    112: ("R", "R112A", -0.52, 0.39),
}

EXPERIMENTAL_MUTATION_POSITIONS = {60, 63, 110, 111}
ALTLOC_TIE_TOLERANCE = 1e-6
ALTLOC_OCCUPANCY_SPREAD_TOLERANCE = 0.02
CONTACT_CUTOFF_A_PANEL_B = 4.5

# =============================================================================
# Output file names
# =============================================================================

FILES = {
    "structure_audit": out("Figure_2B_Structure_Audit.csv"),
    "stalk_audit": out("Figure_2B_Stalk_Domain_Audit.csv"),
    "stalk_all_structures": out("Figure_2B_All_Structures_FcµR_Stalk_Coverage_Audit.csv"),
    "chain_geometry": out("Figure_2B_Fc_chain_geometry.csv"),
    "residue_mapping": out("Figure_2B_FcµR_Residue_Number_Mapping.csv"),
    "fcur_full_mapping": out("Figure_2B_FcµR_Full_UniProt_Mapping_Audit.csv"),
    "fcur_missing_positions": out("Figure_2B_FcµR_Missing_UniProt_Positions.csv"),
    "fcur_reference_sequence": out("Figure_2B_FcµR_Reference_Sequence_Audit.csv"),
    "fcur_seqres_vs_uniprot": out("Figure_2B_FcµR_SEQRES_vs_UniProt_Audit.csv"),
    "dbref_audit": out("Figure_2B_DBREF_Audit.csv"),
    "hetero_audit": out("Figure_2B_Hetero_Classification_Audit.csv"),
    "altloc_audit": out("Figure_2B_Altloc_Audit.csv"),
    "occupancy_audit": out("Figure_2B_Occupancy_Audit.csv"),
    "chain_contacts": out("Figure_2B_Chain_Contact_Summary.csv"),
    "contact_details": out("Figure_2B_Residue_Contact_Details.csv"),
    "contact_pairs": out("Figure_2B_Atom_Contact_Pairs.csv"),
    "chain_matrix": out("Figure_2B_Fc_chain_AnyCmu4_Contact_Matrix.csv"),
    "mutation_site_contacts": out("Figure_2B_Mutation_Site_Contact_Audit.csv"),
    "mapping_template": out("Figure_2B_Site_Chain_Mapping_Audit.csv"),
    "site_contacts": out("Figure_2B_Site_Specific_Primary_NonPrimary_Contacts.csv"),
    "igm_homology_audit": out("Figure_2B_IgM_Cmu4_Homology_Audit.csv"),
    "igm_mapping_audit": out("Figure_2B_IgM_DBREF_Numbering_Audit.csv"),
    "site_matrix_all": out("Figure_2B_Site_Primary_Cmu4_AllAtom_Contact_Matrix.csv"),
    "site_matrix_side": out("Figure_2B_Site_Primary_Cmu4_FcSidechain_Contact_Matrix.csv"),
    "site_matrix_any": out("Figure_2B_Site_AnyCmu4_AllAtom_Contact_Matrix.csv"),
    "site_matrix_any_side": out("Figure_2B_Site_AnyCmu4_FcSidechain_Contact_Matrix.csv"),
    "weighted_all": out("Figure_2B_PrimaryCmu4_AllAtom_Occupancy_Weighted.csv"),
    "weighted_side": out("Figure_2B_PrimaryCmu4_FcSidechain_Occupancy_Weighted.csv"),
    "weighted_any": out("Figure_2B_AnyCmu4_AllAtom_Occupancy_Weighted.csv"),
    "weighted_any_side": out("Figure_2B_AnyCmu4_FcSidechain_Occupancy_Weighted.csv"),
    "pair_homology_primary": out("Figure_2B_PrimaryCmu4_Homologous_ResiduePair_Weighted.csv"),
    "pair_homology_aux": out("Figure_2B_NonPrimaryCmu4_Homologous_ResiduePair_Weighted.csv"),
    "pair_homology_aux_side": out("Figure_2B_NonPrimaryCmu4_FcSidechain_Homologous_ResiduePair_Weighted.csv"),
    "pair_weighted_side": out("Figure_2B_PrimaryCmu4_FcSidechain_Homologous_ResiduePair_Occupancy_Weighted.csv"),
    "extra_contacts": out("Figure_2B_NonCmu4_Protein_Contacts.csv"),
    "workbook": out("Figure_2B_Complete_Results.xlsx"),
}


# =============================================================================
# Helper Functions
# =============================================================================

def fmt(res) -> str:
    return res.resname.capitalize() + str(res.id[1])


def _as_list(v):
    if isinstance(v, str): return [v]
    return list(v)


def compute_panel_A_occurrence():
    """Count structures containing each FcµR-D1/IgM-Fc residue-pair contact.

    Residue contacts are counted once per structure using resolved heavy atoms;
    FcµR author positions 18–124 are used; target chains include all resolved protein residues.
    """
    parser = PDBParser(QUIET=True)
    occurrence = defaultdict(int)
    total = 0
    expected = {"7YTE", "7YTC", "7YTD", "7YSG", "8BPE", "8BPF", "8BPG"}
    if set(STRUCTURE_SET_A) != expected or len(STRUCTURE_SET_A) != 7:
        raise ValueError("Panel A requires all seven specified PDB entries")
    ref_seq, _, _ = read_single_fasta(REFERENCE_FASTA)
    igm_identity = defaultdict(set)
    for pdb in STRUCTURE_SET_A:
        fname = Path(PDB_DIR) / f"{pdb}.pdb"
        if not fname.is_file(): raise FileNotFoundError(fname)
        struct = parser.get_structure(pdb, str(fname))
        if len(list(struct.get_models())) != 1: raise ValueError(f"{pdb}: expected one model")
        fc_chains = _as_list(PDB_INFO[pdb]["Fc"])
        ig_chains = _as_list(PDB_INFO[pdb]["Ig"])
        if not fc_chains or not ig_chains or set(fc_chains) & set(ig_chains):
            raise ValueError(f"{pdb}: invalid chain lists")
        if len(set(fc_chains)) != len(fc_chains) or len(set(ig_chains)) != len(ig_chains):
            raise ValueError(f"{pdb}: duplicate chain IDs")
        if any(c not in struct[0] for c in fc_chains + ig_chains):
            raise ValueError(f"{pdb}: configured chain absent")
        ig_atoms = []
        for c in ig_chains:
            before = len(ig_atoms)
            for res in struct[0][c]:
                if not is_protein_residue(res):
                    continue
                if str(res.id[2]).strip(): raise ValueError(f"{pdb}:{c}: IgM insertion code requires mapping")
                igm_identity[int(res.id[1])].add(res.resname)
                ig_atoms.extend(get_residue_atoms(res))
            if len(ig_atoms) == before: raise ValueError(f"{pdb}:{c}: no IgM protein atoms")
        if not ig_atoms: raise ValueError(f"{pdb}: no IgM atoms")
        ns = NeighborSearch(ig_atoms)
        seen = set()
        for fc in fc_chains:
            n_receptor_res = 0
            for res in struct[0][fc]:
                if not is_protein_residue(res) or not (18 <= res.id[1] <= 124): continue
                if str(res.id[2]).strip() or AA3_TO_1.get(res.resname) != ref_seq[res.id[1]-1]:
                    raise ValueError(f"{pdb}:{fc}:{res.id}: FcµR author numbering/sequence mismatch")
                fc_atoms = get_residue_atoms(res)
                if not fc_atoms: continue
                n_receptor_res += 1
                fc_key = fmt(res)
                for a in fc_atoms:
                    for nb in ns.search(a.coord, DIST_CUT):
                        nb_res = nb.get_parent()
                        if not is_protein_residue(nb_res): continue
                        seen.add((fc_key, fmt(nb_res)))
            if not n_receptor_res: raise ValueError(f"{pdb}:{fc}: no D1 coordinates")
        for pair in seen: occurrence[pair] += 1
        total += 1
    if any(len(names) != 1 for names in igm_identity.values()):
        raise ValueError("IgM author-number residue identity differs across chains/PDBs; validate mapping before pooling")
    return occurrence, total


def prepare_panel_A_plot(occurrence, total):
    if not occurrence: return [], [], []

    def tier(cnt):
        if cnt == total: return 0
        if cnt >= 5: return 1
        return 2

    pairs_sorted = sorted(occurrence.items(),
                          key=lambda kv: (tier(kv[1]), -kv[1], int(re.search(r"\d+", kv[0][0]).group()),
                                          int(re.search(r"\d+", kv[0][1]).group())))

    def _short(s):
        m = re.match(r"([A-Z]{3})(\d+)", s)
        if not m: return s
        return AA3_TO_1.get(m.groups()[0], "X") + m.groups()[1]

    labels = [f"{_short(p[0])}-{_short(p[1])}" for p, _ in pairs_sorted]
    counts = [c for _, c in pairs_sorted]
    colors = [
        PANEL_A_TIER_COLORS["all_structures"] if c == total else
        PANEL_A_TIER_COLORS["five_or_six_structures"] if c >= 5 else
        PANEL_A_TIER_COLORS["four_or_fewer_structures"]
        for c in counts
    ]
    return labels, counts, colors


def validate_config():
    if REFERENCE_FASTA_PROVENANCE not in {"unverified", "uniprot_download"}: raise ValueError(
        "REFERENCE_FASTA_PROVENANCE invalid.")
    if REFERENCE_FASTA_PROVENANCE == "uniprot_download" and not REFERENCE_FASTA_SOURCE_URL: raise ValueError(
        "Official UniProt provenance requires source URL.")
    if not PDB_FILE_B.is_file(): raise FileNotFoundError(f"Cannot find PDB file: {PDB_FILE_B}")
    if PDB_ID_B not in PDB_INFO: raise KeyError(f"{PDB_ID_B} not in config.PDB_INFO")
    info = PDB_INFO[PDB_ID_B]
    for key in ("Fc", "Ig", "J"):
        if key not in info: raise KeyError(f'PDB_INFO["{PDB_ID_B}"] missing "{key}"')
    if len(SITE_OCCUPANCY) != 8 or set(SITE_OCCUPANCY) != set(SITE_ORDER): raise ValueError(
        "SITE_OCCUPANCY must contain exactly the eight sites.")
    for site, occ in SITE_OCCUPANCY.items():
        if not np.isfinite(occ) or not (0 < occ <= 1): raise ValueError(f"Invalid occupancy for {site}: {occ}")
    if not np.isclose(sum(SITE_OCCUPANCY.values()), EXPECTED_OCCUPANCY_SUM, rtol=0, atol=1e-9): raise ValueError(
        f"SITE_OCCUPANCY must sum to {EXPECTED_OCCUPANCY_SUM}")


def _occupancy_as_float(atom):
    occ = atom.get_occupancy()
    if occ is None: return None
    try:
        v = float(occ)
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) else None


def atom_is_heavy(atom):
    element = (atom.element or "").strip().upper()
    if not element: element = re.sub(r"^\d+", "", atom.get_name().strip()).upper()[:1]
    return element not in {"H", "D"}


def resolve_residue_altloc(residue):
    raw = list(residue.get_unpacked_list())
    if not raw: return [], {"ok": False, "reason": "no_atoms"}
    by_alt = defaultdict(list)
    for atom in raw:
        altloc = (atom.get_altloc() or "").strip() or " "
        by_alt[altloc].append(atom)
    non_blank = {k: v for k, v in by_alt.items() if k != " "}
    if not non_blank: return raw, {"ok": True, "chosen": None, "labels": [], "occupancy_median": {},
                                   "blank_atom_count": len(by_alt.get(" ", []))}
    for alt, atoms in non_blank.items():
        for atom in atoms:
            occ = _occupancy_as_float(atom)
            if occ is None or not (0.0 <= occ <= 1.0): return [], {"ok": False, "reason": "invalid_occupancy",
                                                                   "labels": sorted(non_blank)}
    atom_name_sets = {k: {a.name for a in v} for k, v in non_blank.items()}
    first = next(iter(atom_name_sets.values()))
    if len(non_blank) > 2 or not all(s == first for s in atom_name_sets.values()): return [], {"ok": False,
                                                                                               "reason": "inconsistent_altloc_groups_or_>2_altlocs",
                                                                                               "labels": sorted(
                                                                                                   non_blank)}
    blank_names = {a.name for a in by_alt.get(" ", [])}
    if any(blank_names & names for names in atom_name_sets.values()): return [], {"ok": False,
                                                                                  "reason": "blank_altloc_overlaps_with_altloc_atoms",
                                                                                  "labels": sorted(non_blank)}
    medians, ranges = {}, {}
    for alt, atoms in non_blank.items():
        occs = np.asarray([_occupancy_as_float(a) for a in atoms], float)
        medians[alt] = float(np.median(occs))
        ranges[alt] = float(np.max(occs) - np.min(occs))
    if any(v > ALTLOC_OCCUPANCY_SPREAD_TOLERANCE for v in ranges.values()): return [], {"ok": False,
                                                                                        "reason": "within_altloc_occupancy_inconsistent",
                                                                                        "labels": sorted(non_blank)}
    ranked = sorted(medians.items(), key=lambda kv: kv[1], reverse=True)
    if len(ranked) > 1 and (ranked[0][1] - ranked[1][1]) <= ALTLOC_TIE_TOLERANCE: return [], {"ok": False,
                                                                                              "reason": "tied_altloc_occupancy",
                                                                                              "labels": sorted(
                                                                                                  non_blank)}
    chosen = ranked[0][0]
    selected = list(by_alt.get(" ", [])) + list(non_blank[chosen])
    return selected, {"ok": True, "chosen": chosen, "labels": sorted(non_blank), "occupancy_median": medians,
                      "blank_atom_count": len(by_alt.get(" ", []))}


def get_residue_atoms(residue, heavy_only=True):
    selected, info = resolve_residue_altloc(residue)
    if not info["ok"]: raise ValueError(f"Unresolvable altloc in {residue.resname}{residue.id[1]}: {info}")
    return [a for a in selected if not (heavy_only and not atom_is_heavy(a))]


def is_protein_residue(residue):
    return residue.id[0] == " " and is_aa(residue, standard=False)


def load_model():
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(PDB_ID_B, str(PDB_FILE_B))
    models = list(structure.get_models())
    if len(models) != 1: raise ValueError(f"Expected one model, got {len(models)}.")
    return models[0]


def parse_dbref_records():
    records = defaultdict(list)
    with open(PDB_FILE_B, "r", errors="replace") as fh:
        for line in fh:
            if not line.startswith("DBREF "): continue
            try:
                db_begin, db_end = int(line[55:60]), int(line[62:67])
            except ValueError:
                db_begin = db_end = None
            records[line[12].strip()].append({
                "pdb_begin": int(line[14:18]), "pdb_begin_ins": line[18:19].strip() or "",
                "pdb_end": int(line[20:24]), "pdb_end_ins": line[24:25].strip() or "",
                "database": line[26:32].strip(), "accession": line[33:41].strip(),
                "db_begin": db_begin, "db_begin_ins": line[60:61].strip() or "",
                "db_end": db_end, "db_end_ins": line[67:68].strip() or "",
            })
    return dict(records)


def parse_seqres():
    seqres = defaultdict(list)
    with open(PDB_FILE_B, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("SEQRES"): seqres[line[11].strip()].extend(line[19:].split())
    return dict(seqres)


def read_single_fasta(path):
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    with open(path, "r", errors="replace") as fh:
        lines = fh.read().splitlines()
    headers = [l for l in lines if l.startswith(">")]
    if len(headers) != 1: raise ValueError(f"FASTA must contain one sequence; found {len(headers)} in {path}.")
    header = headers[0][1:].strip()
    m = re.match(r"^(sp|tr)\|([A-Za-z0-9]+)\|(\S+)", header)
    if not m: raise ValueError(f"FASTA header not UNIPROT format: {header!r}")
    _, accession, entry_name = m.groups()
    if accession.upper() != EXPECTED_REFERENCE_ACCESSION: raise ValueError(
        f"FASTA accession {accession} != {EXPECTED_REFERENCE_ACCESSION}")
    seq = "".join(l.strip() for l in lines if not l.startswith(">")).upper()
    bad = sorted(set(seq) - set("ACDEFGHIKLMNPQRSTVWY"))
    if bad: raise ValueError(f"Non-standard residues in FASTA: {bad}")
    if len(seq) != EXPECTED_REFERENCE_LENGTH: raise ValueError(
        f"Expected {EXPECTED_REFERENCE_LENGTH} aa, got {len(seq)}")
    return seq, header, {"sequence_length": len(seq), "accession": accession, "entry_name": entry_name, "sha256": sha}


def _validate_seqres_against_reference(seqres_names, ref_seq, db_begin, db_end):
    """Validate a PDB SEQRES sequence against its DBREF UniProt interval."""
    if (db_begin is None or db_end is None or db_begin < 1 or db_end < db_begin):
        return "Invalid_DBREF_interval", None

    expected = ref_seq[db_begin - 1:db_end]
    expected_len = db_end - db_begin + 1
    if len(expected) != expected_len:
        return "Reference_interval_out_of_range", None
    if len(seqres_names) != expected_len:
        return "Length_mismatch", None

    seqres_sequence = "".join(AA3_TO_1.get(name.upper(), "X") for name in seqres_names)
    if seqres_sequence != expected:
        return "Sequence_mismatch", None

    return "Validated", list(range(db_begin, db_end + 1))


def select_fcur_dbref(dbrefs_by_chain, chain_id):
    cand = [r for r in dbrefs_by_chain.get(chain_id, []) if
            r["database"] == "UNP" and r["accession"] == EXPECTED_REFERENCE_ACCESSION]
    if len(cand) != 1: raise ValueError(f"FcµR chain {chain_id}: expected 1 UNP/DBREF, got {len(cand)}")
    return cand[0]


def require_no_dbref_insertion_codes(db, chain_id):
    bad = {k: db[k] for k in ("pdb_begin_ins", "pdb_end_ins", "db_begin_ins", "db_end_ins") if db[k]}
    if bad: raise ValueError(f"FcµR chain {chain_id}: DBREF insertion codes {bad}.")


def make_dbref_audit(dbrefs_by_chain):
    rows = []
    for chain, records in dbrefs_by_chain.items():
        for r in records:
            rows.append({"Chain": chain, "PDB_begin": r["pdb_begin"], "PDB_begin_ins": r["pdb_begin_ins"],
                         "PDB_end": r["pdb_end"], "PDB_end_ins": r["pdb_end_ins"], "Database": r["database"],
                         "Accession": r["accession"], "DB_begin": r["db_begin"], "DB_end": r["db_end"],
                         "Used_for_FcµR_mapping": (
                                     r["database"] == "UNP" and r["accession"] == EXPECTED_REFERENCE_ACCESSION)})
    df = pd.DataFrame(rows)
    df.to_csv(FILES["dbref_audit"], index=False, encoding="utf-8-sig")
    return df


def make_altloc_audit(model, protein_chain_ids):
    rows, problems = [], []
    for chain in model:
        for residue in chain:
            is_prot = is_protein_residue(residue)
            is_het = residue.id[0] != " " and residue.resname not in WATER_NAMES
            if is_prot:
                if chain.id not in protein_chain_ids: continue
                cls = "protein"
            elif is_het:
                cls = "hetero"
            else:
                continue
            raw = list(residue.get_unpacked_list())
            by_alt = defaultdict(list)
            for atom in raw:
                altloc = (atom.get_altloc() or "").strip() or " "
                by_alt[altloc].append(atom)
            non_blank = {k: v for k, v in by_alt.items() if k != " "}
            if not non_blank:
                rows.append(
                    {"Chain": chain.id, "Residue_number": residue.id[1], "Insertion_code": str(residue.id[2]).strip(),
                     "Residue_name": residue.resname, "Residue_class": cls, "Non_blank_altlocs": "",
                     "Resolution_ok": True, "Chosen_altloc": "", "Reason": "No_altloc"})
                continue
            _, info = resolve_residue_altloc(residue)
            rows.append(
                {"Chain": chain.id, "Residue_number": residue.id[1], "Insertion_code": str(residue.id[2]).strip(),
                 "Residue_name": residue.resname, "Residue_class": cls,
                 "Non_blank_altlocs": ",".join(info.get("labels", [])), "Resolution_ok": info["ok"],
                 "Chosen_altloc": info.get("chosen", "") or "", "Reason": info.get("reason", "")})
            if not info["ok"]: problems.append(
                {"Chain": chain.id, "Residue_class": cls, "Residue": f"{residue.resname}{residue.id[1]}", "Info": info})
    df = pd.DataFrame(rows)
    df.to_csv(FILES["altloc_audit"], index=False, encoding="utf-8-sig")
    if problems: raise ValueError("Complex altloc patterns. See altloc audit CSV.")
    return df


def make_hetero_classification_audit(model):
    rows = []
    for chain in model:
        for residue in chain:
            if residue.id[0] == " ": continue
            if residue.resname in WATER_NAMES:
                cat = "Water"
            elif residue.resname in CARBOHYDRATE_RESIDUE_NAMES:
                cat = "Carbohydrate"
            else:
                cat = "Other_hetero"
            rows.append({"Chain": chain.id, "Residue_name": residue.resname, "Residue_number": residue.id[1],
                         "Insertion_code": str(residue.id[2]).strip(), "Category": cat})
    df = pd.DataFrame(rows).drop_duplicates()
    df.to_csv(FILES["hetero_audit"], index=False, encoding="utf-8-sig")
    return df


def make_occupancy_audit():
    rows = [{"Binding_site": s, "Marginal_occupancy": SITE_OCCUPANCY[s]} for s in SITE_ORDER]
    df = pd.DataFrame(rows)
    df.to_csv(FILES["occupancy_audit"], index=False, encoding="utf-8-sig")
    return df


def validate_fcur_mapping(model, fc_chain_ids, dbrefs_by_chain):
    records, mapping_by_chain, fcur_db = [], {}, {}
    expected_aa = {pos: info[0] for pos, info in MUTATION_REFERENCE.items()}
    for chain_id in fc_chain_ids:
        if chain_id not in model: raise ValueError(f"FcµR chain {chain_id} missing from PDB.")
        db = select_fcur_dbref(dbrefs_by_chain, chain_id)
        require_no_dbref_insertion_codes(db, chain_id)
        offset = db["db_begin"] - db["pdb_begin"]
        if offset != db["db_end"] - db["pdb_end"]: raise ValueError(
            f"FcµR chain {chain_id}: DBREF offset non-constant.")
        mapping_by_chain[chain_id] = offset
        fcur_db[chain_id] = db
        observed, analysis_residues = {}, []
        for residue in model[chain_id]:
            if not is_protein_residue(residue): continue
            pdb_num, ins = int(residue.id[1]), str(residue.id[2]).strip()
            up = pdb_num + offset
            if FCUR_UNIPROT_RANGE[0] <= up <= FCUR_UNIPROT_RANGE[1]:
                if ins: raise ValueError(f"Insertion code in analysed range: {residue.id}")
                analysis_residues.append((pdb_num, up, residue.resname))
            observed[up] = AA3_TO_1.get(residue.resname, "X")
        if not analysis_residues: raise ValueError(f"FcµR chain {chain_id}: no residues in range.")
        for pos, wt in expected_aa.items():
            actual = observed.get(pos)
            if actual is not None and actual != wt: raise ValueError(
                f"Seq mismatch chain {chain_id} pos {pos}: expected {wt}, got {actual}")
        for pos, (wt, mut, foldx, premps) in MUTATION_REFERENCE.items():
            actual = observed.get(pos)
            records.append({"FcµR_chain": chain_id, "UniProt_position": pos, "Expected_WT": wt, "Observed_WT": actual,
                            "Mutation": mut, "FoldX_DDG_kcal_mol": foldx, "PremPS_DDG_kcal_mol": premps,
                            "Residue_present_in_model": actual is not None, "Sequence_verified": actual == wt,
                            "PDB_to_UniProt_offset": offset})
    df = pd.DataFrame(records)
    df.to_csv(FILES["residue_mapping"], index=False, encoding="utf-8-sig")
    if not df["Sequence_verified"].all():
        bad = df[~df["Sequence_verified"]]
        raise ValueError("Table 3 residues failed sequence verification:\n" + bad.to_string(index=False))
    return mapping_by_chain, df, fcur_db


def audit_fcur_full_mapping(model, fc_chain_ids, fcur_db):
    rows, missing_rows = [], []
    full_range = set(range(FCUR_UNIPROT_RANGE[0], FCUR_UNIPROT_RANGE[1] + 1))
    for chain_id in fc_chain_ids:
        db = fcur_db[chain_id]
        offset = db["db_begin"] - db["pdb_begin"]
        seen = {}
        for residue in model[chain_id]:
            if not is_protein_residue(residue): continue
            pdb_num, ins = int(residue.id[1]), str(residue.id[2]).strip()
            up = pdb_num + offset
            in_range = FCUR_UNIPROT_RANGE[0] <= up <= FCUR_UNIPROT_RANGE[1]
            status = "Outside_range"
            if in_range:
                if ins:
                    status = "Mapping_failure_insertion_code"
                elif not (db["pdb_begin"] <= pdb_num <= db["pdb_end"]):
                    status = "Mapping_failure_outside_DBREF_PDB_range"
                elif up in seen:
                    status = "Mapping_failure_duplicate_UniProt_position"
                else:
                    status = "Mapped_in_range"
                    seen[up] = (pdb_num, ins, residue.resname)
            rows.append(
                {"FcµR_chain": chain_id, "PDB_residue": pdb_num, "Insertion_code": ins, "UniProt_O60667_residue": up,
                 "Residue_name": residue.resname, "In_analysis_range_18_124": in_range, "Mapping_status": status,
                 "PDB_to_UniProt_offset": offset})
        for pos in sorted(full_range - set(seen)):
            missing_rows.append({"FcµR_chain": chain_id, "Missing_UniProt_O60667_position": pos,
                                 "Classification": "Not_modelled_or_unresolved"})
    df, mdf = pd.DataFrame(rows), pd.DataFrame(missing_rows)
    df.to_csv(FILES["fcur_full_mapping"], index=False, encoding="utf-8-sig")
    mdf.to_csv(FILES["fcur_missing_positions"], index=False, encoding="utf-8-sig")
    failures = df[df["Mapping_status"].str.startswith("Mapping_failure", na=False)]
    if not failures.empty: raise ValueError("FcµR full mapping failures:\n" + failures.to_string(index=False))
    return df, mdf


def audit_fcur_reference_sequence(model, fc_chain_ids, fcur_db):
    if not REFERENCE_FASTA.is_file(): raise FileNotFoundError(f"Missing FASTA: {REFERENCE_FASTA}")
    ref_seq, header, fasta_info = read_single_fasta(REFERENCE_FASTA)
    if REFERENCE_FASTA_PROVENANCE != "uniprot_download": warnings.warn(
        "FASTA provenance not declared as uniprot_download.")
    seqres = parse_seqres()
    atom_rows, seqres_rows = [], []
    for chain_id in fc_chain_ids:
        db = fcur_db[chain_id]
        db_begin, db_end = int(db["db_begin"]), int(db["db_end"])
        expected_len = db_end - db_begin + 1
        names = seqres.get(chain_id, [])
        if len(names) != expected_len: raise ValueError(
            f"FcµR chain {chain_id}: SEQRES len {len(names)} != DBREF span {expected_len}")
        offset = db_begin - int(db["pdb_begin"])
        atom_by_up = {}
        for residue in model[chain_id]:
            if not is_protein_residue(residue): continue
            up = int(residue.id[1]) + offset
            if db_begin <= up <= db_end:
                if up in atom_by_up: raise ValueError(f"Duplicate ATOM for UniProt {up}")
                atom_by_up[up] = AA3_TO_1.get(residue.resname, "X")
        for up in range(db_begin, db_end + 1):
            fasta_aa = ref_seq[up - 1] if 1 <= up <= len(ref_seq) else None
            seqres_aa = AA3_TO_1.get(names[up - db_begin], "X")
            atom_aa = atom_by_up.get(up)
            atom_status = "Not_modelled" if atom_aa is None else "No_reference_residue" if fasta_aa is None else "Match" if atom_aa == fasta_aa else "Mismatch"
            seqres_status = "No_reference_residue" if fasta_aa is None else "Match" if seqres_aa == fasta_aa else "Mismatch"
            atom_rows.append(
                {"FcµR_chain": chain_id, "UniProt_position": up, "ATOM_1letter": atom_aa, "UniProt_1letter": fasta_aa,
                 "SEQRES_1letter": seqres_aa, "Match_status": atom_status, "SEQRES_vs_UniProt_status": seqres_status})
            seqres_rows.append({"FcµR_chain": chain_id, "UniProt_position": up, "SEQRES_1letter": seqres_aa,
                                "UniProt_1letter": fasta_aa, "SEQRES_vs_UniProt_status": seqres_status})
    adf, sdf = pd.DataFrame(atom_rows), pd.DataFrame(seqres_rows)
    adf.to_csv(FILES["fcur_reference_sequence"], index=False, encoding="utf-8-sig")
    sdf.to_csv(FILES["fcur_seqres_vs_uniprot"], index=False, encoding="utf-8-sig")
    for col, frame, label in (("Match_status", adf, "ATOM vs UniProt"),
                              ("SEQRES_vs_UniProt_status", sdf, "SEQRES vs UniProt")):
        mm = frame[frame[col] == "Mismatch"]
        if not mm.empty: raise ValueError(f"{label} mismatches: see CSVs")
    return adf, sdf


def audit_stalk_across_structures():
    parser = PDBParser(QUIET=True)
    ref_seq, _, _ = read_single_fasta(REFERENCE_FASTA)
    rows = []
    for pdb_id in STRUCTURE_SET_A:
        pdb_path = Path(PDB_DIR) / f"{pdb_id}.pdb"
        if not pdb_path.is_file():
            rows.append({"PDB_ID": pdb_id, "Audit_status": "PDB_file_missing"})
            continue
        with open(pdb_path, "r", errors="replace") as fh:
            dbref_by_chain = defaultdict(list)
            seqres_by_chain = defaultdict(list)
            for line in fh:
                if line.startswith("DBREF "):
                    chain_id = line[12].strip()
                    if line[26:32].strip() == "UNP" and line[33:41].strip() == EXPECTED_REFERENCE_ACCESSION:
                        try:
                            dbref_by_chain[chain_id].append({"pdb_begin": int(line[14:18]), "pdb_end": int(line[20:24]),
                                                             "db_begin": int(line[55:60]), "db_end": int(line[62:67])})
                        except ValueError:
                            pass
                elif line.startswith("SEQRES"):
                    seqres_by_chain[line[11].strip()].extend(line[19:].split())
        structure = parser.get_structure(pdb_id, str(pdb_path))
        model_list = list(structure.get_models())
        if len(model_list) != 1:
            rows.append({"PDB_ID": pdb_id, "Audit_status": f"Expected_one_model_found_{len(model_list)}"})
            continue
        model = model_list[0]
        for chain_id, records in dbref_by_chain.items():
            if len(records) != 1: continue
            db = records[0]
            if chain_id not in model: continue
            atom_positions = set()
            for residue in model[chain_id]:
                if is_protein_residue(residue):
                    if str(residue.id[2]).strip(): continue
                    up = int(residue.id[1]) + (db["db_begin"] - db["pdb_begin"])
                    if db["db_begin"] <= up <= db["db_end"]: atom_positions.add(up)
            post = sorted(p for p in atom_positions if p >= 125)

            seqres_names = seqres_by_chain.get(chain_id, [])
            seqres_status, seqres_positions = _validate_seqres_against_reference(
                seqres_names, ref_seq, db["db_begin"], db["db_end"]
            )
            if seqres_status == "Validated":
                seqres_post_d1_count = sum(1 for position in seqres_positions if position >= 125)
                seqres_min = min(seqres_positions) if seqres_positions else None
                seqres_max = max(seqres_positions) if seqres_positions else None
            else:
                seqres_post_d1_count = None
                seqres_min = None
                seqres_max = None

            rows.append({"PDB_ID": pdb_id, "FcµR_chain": chain_id, "Audit_status": "Audited",
                         "ATOM_post_D1_residue_count_ge125": len(post),
                         "ATOM_post_D1_min_position": min(post) if post else None,
                         "ATOM_post_D1_max_position": max(post) if post else None,
                         "SEQRES_length": len(seqres_names),
                         "SEQRES_UniProt_min": seqres_min,
                         "SEQRES_UniProt_max": seqres_max,
                         "SEQRES_post_D1_residue_count_ge125": seqres_post_d1_count,
                         "SEQRES_vs_DBREF_status": seqres_status})
    df = pd.DataFrame(rows)
    df.to_csv(FILES["stalk_all_structures"], index=False, encoding="utf-8-sig")
    return df


def audit_stalk(model, fc_chain_ids, fcur_db):
    records = []
    for chain_id in fc_chain_ids:
        chain, db = model[chain_id], fcur_db[chain_id]
        offset = db["db_begin"] - db["pdb_begin"]
        pdb_positions = [int(r.id[1]) for r in chain if is_protein_residue(r)]
        if not pdb_positions: raise ValueError(f"No protein residues in chain {chain_id}")
        up_positions = [p + offset for p in pdb_positions]
        beyond = [p for p in up_positions if p >= 125]
        records.append(
            {"FcµR_chain": chain_id, "Observed_PDB_start": min(pdb_positions), "Observed_PDB_end": max(pdb_positions),
             "Observed_UniProt_start": min(up_positions), "Observed_UniProt_end": max(up_positions),
             "Coordinates_beyond_UniProt_124_present": bool(beyond)})
    df = pd.DataFrame(records)
    df.to_csv(FILES["stalk_audit"], index=False, encoding="utf-8-sig")
    return df


def collect_protein_atoms(chain, residue_range=None, sidechain_only=False):
    atoms, atom_residue = [], []
    for residue in chain:
        if not is_protein_residue(residue): continue
        if residue_range is not None:
            lo, hi = residue_range
            if not (lo <= residue.id[1] <= hi): continue
        if sidechain_only and residue.resname == "GLY": continue
        for atom in get_residue_atoms(residue):
            if sidechain_only and atom.name in BACKBONE_ATOMS: continue
            atoms.append(atom)
            atom_residue.append(residue)
    return atoms, atom_residue


def collect_fcur_atoms(chain, offset, uniprot_range, sidechain_only=False):
    lo, hi = uniprot_range
    atoms, atom_residue = [], []
    for residue in chain:
        if not is_protein_residue(residue): continue
        up = int(residue.id[1]) + int(offset)
        if not (lo <= up <= hi): continue
        if str(residue.id[2]).strip(): raise ValueError(f"Insertion code in analysed range: {residue.id}")
        if sidechain_only and residue.resname == "GLY": continue
        for atom in get_residue_atoms(residue):
            if sidechain_only and atom.name in BACKBONE_ATOMS: continue
            atoms.append(atom)
            atom_residue.append(residue)
    return atoms, atom_residue


def centroid_from_atoms(atoms):
    if not atoms: raise ValueError("Cannot compute centroid of empty atom list.")
    return np.mean(np.array([a.coord for a in atoms], float), axis=0)


def calculate_chain_geometry(model, fc_chain_ids, ig_chain_ids, offsets):
    igm_cmu4_atoms = []
    for cid in ig_chain_ids:
        atoms, _ = collect_protein_atoms(model[cid], residue_range=IGM_REGIONS["Cmu4"])
        igm_cmu4_atoms.extend(atoms)
    igm_center = centroid_from_atoms(igm_cmu4_atoms)
    records = []
    for chain_id in fc_chain_ids:
        atoms, _ = collect_fcur_atoms(model[chain_id], offsets[chain_id], FCUR_UNIPROT_RANGE)
        center = centroid_from_atoms(atoms)
        vector = center - igm_center
        xy = float(np.linalg.norm(vector[:2]))
        records.append({"FcµR_chain": chain_id, "Distance_to_IgM_Cmu4_centroid_A": float(np.linalg.norm(vector)),
                        "Azimuth_degree": float(np.degrees(np.arctan2(vector[1], vector[0]))),
                        "Elevation_degree": float(np.degrees(np.arctan2(vector[2], xy)))})
    df = pd.DataFrame(records)
    df.to_csv(FILES["chain_geometry"], index=False, encoding="utf-8-sig")
    return df


def analyze_atom_sets(fc_atoms, fc_residues, target_atoms, target_residues, fc_chain_id, target_chain_id, target_region,
                      atom_mode):
    if not fc_atoms or not target_atoms: return [], []
    fc_xyz = np.asarray([a.coord for a in fc_atoms], float)
    tg_xyz = np.asarray([a.coord for a in target_atoms], float)
    distances = cdist(fc_xyz, tg_xyz)
    fi, ti = np.where(distances <= CONTACT_CUTOFF_A_PANEL_B)
    pair_records, residue_stats = [], {}
    for i, j in zip(fi, ti):
        fr, tr = fc_residues[i], target_residues[j]
        fa, ta = fc_atoms[i], target_atoms[j]
        d = float(distances[i, j])
        pair_records.append({"FcµR_chain": fc_chain_id, "FcµR_PDB_residue": fr.id[1], "FcµR_residue_name": fr.resname,
                             "FcµR_atom": fa.name, "Target_chain": target_chain_id, "Target_region": target_region,
                             "Target_residue": tr.id[1], "Target_residue_name": tr.resname, "Target_atom": ta.name,
                             "Distance_A": d, "Atom_mode": atom_mode})
        key = ((fr.id[1], str(fr.id[2]).strip(), fr.resname), (tr.id[1], str(tr.id[2]).strip(), tr.resname))
        st = residue_stats.setdefault(key, {"min_distance": d, "atom_pair_count": 0, "fc_atoms": set(),
                                            "target_atoms": set()})
        st["min_distance"] = min(st["min_distance"], d)
        st["atom_pair_count"] += 1
        st["fc_atoms"].add(fa.name)
        st["target_atoms"].add(ta.name)
    residue_records = []
    for (fck, igk), st in residue_stats.items():
        residue_records.append({"FcµR_chain": fc_chain_id, "FcµR_PDB_residue": fck[0], "FcµR_residue_name": fck[2],
                                "Target_chain": target_chain_id, "Target_region": target_region,
                                "Target_residue": igk[0], "Target_residue_name": igk[2],
                                "Minimum_distance_A": st["min_distance"], "Atom_pair_count": st["atom_pair_count"],
                                "Atom_mode": atom_mode})
    return pair_records, residue_records


def run_contact_analysis(model, fc_chain_ids, ig_chain_ids, j_chain_id, offsets):
    all_pairs, all_res, extra = [], [], []
    for fc_id in fc_chain_ids:
        print(f"  [Panel B] Analysing FcµR chain {fc_id} ...")
        fc_chain = model[fc_id]
        for mode in ("all_heavy", "sidechain"):
            fc_atoms, fc_res = collect_fcur_atoms(fc_chain, offsets[fc_id], FCUR_UNIPROT_RANGE,
                                                  sidechain_only=(mode == "sidechain"))
            for ig_id in ig_chain_ids:
                tg_atoms, tg_res = collect_protein_atoms(model[ig_id], residue_range=IGM_REGIONS["Cmu4"])
                p, r = analyze_atom_sets(fc_atoms, fc_res, tg_atoms, tg_res, fc_id, ig_id, "Cmu4", mode)
                all_pairs.extend(p)
                all_res.extend(r)
            for region in ("Cmu3", "Tailpiece"):
                for ig_id in ig_chain_ids:
                    tg_atoms, tg_res = collect_protein_atoms(model[ig_id], residue_range=IGM_REGIONS[region])
                    _, r = analyze_atom_sets(fc_atoms, fc_res, tg_atoms, tg_res, fc_id, ig_id, region, mode)
                    extra.extend(r)
            if j_chain_id and j_chain_id in model:
                ja, jr = collect_protein_atoms(model[j_chain_id])
                _, r = analyze_atom_sets(fc_atoms, fc_res, ja, jr, fc_id, j_chain_id, "J_chain", mode)
                extra.extend(r)
    pair_df, residue_df = pd.DataFrame(all_pairs), pd.DataFrame(all_res)
    if residue_df.empty: raise ValueError("No Cµ4 contacts detected in 8BPE")
    extra_df = pd.DataFrame(extra, columns=residue_df.columns)
    pair_df.to_csv(FILES["contact_pairs"], index=False, encoding="utf-8-sig")
    residue_df.to_csv(FILES["contact_details"], index=False, encoding="utf-8-sig")
    extra_df.to_csv(FILES["extra_contacts"], index=False, encoding="utf-8-sig")
    return pair_df, residue_df, extra_df


def add_uniprot_positions(pair_df, residue_df, extra_df, mapping_by_chain):
    for df in (pair_df, residue_df, extra_df):
        if df.empty: continue
        df["FcµR_PDB_to_UniProt_offset"] = df["FcµR_chain"].map(mapping_by_chain)
        df["FcµR_UniProt_residue"] = df["FcµR_PDB_residue"].astype(int) + df["FcµR_PDB_to_UniProt_offset"].astype(int)
        if (~df["FcµR_UniProt_residue"].between(*FCUR_UNIPROT_RANGE)).any(): raise ValueError(
            "FcµR contact rows outside declared UniProt range.")
    return pair_df, residue_df, extra_df


def validate_igm_author_numbering(ig_chain_ids, dbrefs_by_chain):
    rows = []
    for chain_id in ig_chain_ids:
        refs = dbrefs_by_chain.get(chain_id, [])
        unp = [r for r in refs if r["database"] == "UNP"]
        pdb_ref = [r for r in refs if r["database"] == "PDB"]
        if len(unp) == 1:
            db = unp[0]
            status = "PASS_UNP_DBREF"
        elif len(unp) == 0 and len(pdb_ref) == 1:
            db = pdb_ref[0]
            status = "PASS_PDB_INTERNAL_AUTHOR_NUMBERING_ONLY"
        else:
            raise ValueError(f"IgM chain {chain_id}: DBREF ambiguity.")
        if not (db["pdb_begin"] <= IGM_REGIONS["Cmu4"][0] and db["pdb_end"] >= IGM_REGIONS["Cmu4"][
            1]): raise ValueError(f"IgM chain {chain_id}: Cmu4 range not covered.")
        rows.append({"IgM_chain": chain_id, "DBREF_PDB_start": db["pdb_begin"], "DBREF_PDB_end": db["pdb_end"],
                     "Validation_status": status})
    df = pd.DataFrame(rows)
    df.to_csv(FILES["igm_mapping_audit"], index=False, encoding="utf-8-sig")
    return df


def audit_igm_cmu4_homology(model, ig_chain_ids):
    chain_maps = {}
    for chain_id in ig_chain_ids:
        mapping = {}
        for residue in model[chain_id]:
            if not is_protein_residue(residue): continue
            pos, ins = int(residue.id[1]), str(residue.id[2]).strip()
            if IGM_REGIONS["Cmu4"][0] <= pos <= IGM_REGIONS["Cmu4"][1]: mapping[(pos, ins)] = AA3_TO_1.get(
                residue.resname, "X")
        chain_maps[chain_id] = mapping
    ref_chain = ig_chain_ids[0]
    ref = chain_maps[ref_chain]
    rows = []
    for chain_id, mapping in chain_maps.items():
        mismatches = [(p, i, ref.get((p, i)), mapping.get((p, i))) for p, i in sorted(set(ref) | set(mapping)) if
                      ref.get((p, i)) != mapping.get((p, i))]
        rows.append({"IgM_chain": chain_id, "Reference_chain": ref_chain, "Cmu4_coordinate_count": len(mapping),
                     "Same_author_residue_positions": set(mapping) == set(ref),
                     "Sequence_identical": len(mismatches) == 0, "Mismatch_count": len(mismatches)})
    df = pd.DataFrame(rows)
    df.to_csv(FILES["igm_homology_audit"], index=False, encoding="utf-8-sig")
    if not (df["Same_author_residue_positions"].all() and df["Sequence_identical"].all()): raise ValueError(
        "IgM Cmu4 chains not identical at author numbering.")
    return df


def build_chain_matrix(residue_df, fc_chain_ids, atom_mode="all_heavy"):
    data = residue_df[(residue_df["Target_region"] == "Cmu4") & (residue_df["Atom_mode"] == atom_mode)].copy()
    observed = {f'{r["FcµR_residue_name"]}{int(r["FcµR_UniProt_residue"])}' for _, r in data.iterrows()}
    labels = sorted(observed, key=lambda x: int(re.search(r"(\d+)", x).group(1)))
    matrix = pd.DataFrame(0, index=labels, columns=fc_chain_ids, dtype=np.int8)
    matrix.index.name = "FcµR_residue_O60667"
    for _, row in data.iterrows():
        label = f'{row["FcµR_residue_name"]}{int(row["FcµR_UniProt_residue"])}'
        matrix.loc[label, row["FcµR_chain"]] = 1
    return matrix


def make_chain_summary(residue_df, fc_chain_ids):
    records = []
    for chain_id in fc_chain_ids:
        rec = residue_df[(residue_df["FcµR_chain"] == chain_id) & (residue_df["Target_region"] == "Cmu4")]
        all_rec = rec[rec["Atom_mode"] == "all_heavy"]
        side_rec = rec[rec["Atom_mode"] == "sidechain"]
        records.append(
            {"FcµR_chain": chain_id, "Cmu4_contacting_FcµR_residues_all_heavy": all_rec["FcµR_PDB_residue"].nunique(),
             "Cmu4_contacting_IgM_residues_all_heavy":
                 all_rec[["Target_chain", "Target_residue"]].drop_duplicates().shape[0],
             "Cmu4_residue_pairs_all_heavy": len(all_rec),
             "Cmu4_contacting_FcµR_residues_sidechain": side_rec["FcµR_PDB_residue"].nunique()})
    return pd.DataFrame(records)


def validate_site_mapping(model, fc_chain_ids, ig_chain_ids, offsets):
    hub_range = (465, 468)
    hub_by_chain = {}
    for ig_id in ig_chain_ids:
        a, _ = collect_protein_atoms(model[ig_id], hub_range)
        hub_by_chain[ig_id] = np.asarray([x.coord for x in a], float) if a else np.empty((0, 3), float)
    audit = []
    for site in SITE_ORDER:
        fc_id = SITE_TO_FC_CHAIN[site]
        assigned = SITE_TO_PRIMARY_IG_CHAIN[site]
        fc_atoms, _ = collect_fcur_atoms(model[fc_id], offsets[fc_id], FCUR_UNIPROT_RANGE)
        fc_coords = np.asarray([a.coord for a in fc_atoms], float)
        distances = {ig_id: (float(cdist(fc_coords, coords).min()) if len(coords) else np.nan) for ig_id, coords in
                     hub_by_chain.items()}
        audit.append({"Binding_site": site, "Marginal_occupancy": SITE_OCCUPANCY[site], "FcµR_chain": fc_id,
                      "Assigned_primary_IgM_chain": assigned, "Assigned_chain_hub_min_distance_A": distances[assigned]})
    return pd.DataFrame(audit)


def build_site_specific_contacts(residue_df):
    rows = []
    for site in SITE_ORDER:
        fc_id = SITE_TO_FC_CHAIN[site]
        primary = SITE_TO_PRIMARY_IG_CHAIN[site]
        sub = residue_df[(residue_df["FcµR_chain"] == fc_id) & (residue_df["Target_region"] == "Cmu4")].copy()
        if sub.empty: continue
        sub["Binding_site"] = site
        sub["Marginal_occupancy"] = SITE_OCCUPANCY[site]
        sub["Primary_IgM_Cmu4_chain"] = primary
        sub["Contact_class"] = np.where(sub["Target_chain"] == primary, "Primary_corresponding_Cmu4_subunit",
                                        "Non_primary_Cmu4_contact")
        rows.extend(sub.to_dict("records"))
    df = pd.DataFrame(rows)
    if not df.empty: df.to_csv(FILES["site_contacts"], index=False, encoding="utf-8-sig")
    return df


def make_site_contact_matrix(chain_matrix, site_contacts, atom_mode="all_heavy",
                             contact_class="Primary_corresponding_Cmu4_subunit"):
    matrix = pd.DataFrame(0, index=chain_matrix.index, columns=SITE_ORDER, dtype=np.int8)
    if site_contacts.empty: return matrix
    data = site_contacts[site_contacts["Atom_mode"] == atom_mode]
    if contact_class != "Any_Cmu4_subunit": data = data[data["Contact_class"] == contact_class]
    for _, row in data.iterrows():
        label = f'{row["FcµR_residue_name"]}{int(row["FcµR_UniProt_residue"])}'
        if label in matrix.index: matrix.loc[label, row["Binding_site"]] = 1
    matrix.index.name = "FcµR_residue_O60667"
    return matrix


def weighted_frequency(site_matrix):
    """Calculate a marginal-occupancy-weighted contact frequency per residue.

    For residue r, F_r = sum_i(o_i * I_ir) / sum_i(o_i), where o_i is the
    deposited marginal occupancy of site i and I_ir is its binary contact
    indicator. This normalization does not imply simultaneous occupancy of
    the sites or establish a stoichiometry for the complete assembly.
    """
    if list(site_matrix.columns) != SITE_ORDER: raise ValueError("Site matrix columns order mismatch.")
    values = site_matrix.to_numpy()
    if not np.isin(values, [0, 1]).all(): raise ValueError("Site matrix must contain binary 0/1 values.")
    denom = float(sum(SITE_OCCUPANCY.values()))
    if not np.isclose(denom, EXPECTED_OCCUPANCY_SUM, rtol=0, atol=1e-9): raise ValueError(
        f"Occupancy denominator must be {EXPECTED_OCCUPANCY_SUM}")
    rows = []
    for residue in site_matrix.index:
        contacts = {s: int(site_matrix.loc[residue, s]) for s in SITE_ORDER}
        n_sites = sum(contacts.values())
        numerator = sum(SITE_OCCUPANCY[s] * contacts[s] for s in SITE_ORDER)
        rows.append({"FcµR_residue": residue, "FcµR_residue_O60667": residue, "Number_of_sites_with_contact": n_sites,
                     "Occupancy_weighted_contact_frequency": numerator / denom,
                     "Occupancy_weighted_numerator": numerator, "Occupancy_sum_denominator": denom,
                     **{f"Contact_{s}": contacts[s] for s in SITE_ORDER}})
    df = pd.DataFrame(rows)
    df["_pos"] = df["FcµR_residue_O60667"].str.extract(r"(\d+)").astype(int)
    return df.sort_values(["_pos", "FcµR_residue_O60667"]).drop(columns="_pos").reset_index(drop=True)


def verify_weighted_frequency(site_matrix, weighted_df, label):
    denom = float(sum(SITE_OCCUPANCY.values()))
    if weighted_df["FcµR_residue"].duplicated().any(): raise ValueError(f"{label}: duplicate residues.")
    if set(weighted_df["FcµR_residue"]) != set(site_matrix.index): raise ValueError(f"{label}: residue sets differ.")
    for _, row in weighted_df.iterrows():
        residue = row["FcµR_residue"]
        contacts = {s: int(site_matrix.loc[residue, s]) for s in SITE_ORDER}
        expected = sum(SITE_OCCUPANCY[s] * contacts[s] for s in SITE_ORDER) / denom
        if not np.isclose(row["Occupancy_weighted_contact_frequency"], expected, rtol=0, atol=1e-12): raise ValueError(
            f"{label}: weighted frequency mismatch for {residue}")


def extract_mutation_site_contacts(
    weighted_df, side_weighted_df, site_matrix_all, site_matrix_side,
    weighted_any=None, weighted_any_side=None,
):
    records = []
    for pos, (wt, mutation, foldx, premps) in MUTATION_REFERENCE.items():
        matching = [idx for idx in site_matrix_all.index if int(re.search(r"(\d+)", idx).group(1)) == pos]
        if len(matching) != 1: raise ValueError(f"Table 3 position {pos} maps to {len(matching)} labels.")
        label = matching[0]
        observed_3 = label[:3].upper()
        observed_1 = AA3_TO_1.get(observed_3, "X")
        if observed_1 != wt: raise ValueError(f"Table 3 pos {pos}: expected {wt}, got {observed_1}")

        all_matches = weighted_df.loc[weighted_df["FcµR_residue"] == label]
        if all_matches.empty:
            raise ValueError(f"Table 3 pos {pos}: label {label} not found in primary all-atom weighted table.")
        if len(all_matches) > 1:
            raise ValueError(f"Table 3 pos {pos}: duplicate primary all-atom rows for {label}.")
        all_row = all_matches.iloc[0]

        side_matches = side_weighted_df.loc[side_weighted_df["FcµR_residue"] == label]
        if len(side_matches) > 1:
            raise ValueError(f"Table 3 pos {pos}: duplicate primary side-chain rows for {label}.")
        side_row = side_matches.iloc[0] if not side_matches.empty else None

        any_matches = (weighted_any.loc[weighted_any["FcµR_residue"] == label]
                       if weighted_any is not None else pd.DataFrame())
        if len(any_matches) > 1:
            raise ValueError(f"Table 3 pos {pos}: duplicate Any-Cµ4 all-atom rows for {label}.")
        any_row = any_matches.iloc[0] if not any_matches.empty else None

        any_side_matches = (weighted_any_side.loc[weighted_any_side["FcµR_residue"] == label]
                            if weighted_any_side is not None else pd.DataFrame())
        if len(any_side_matches) > 1:
            raise ValueError(f"Table 3 pos {pos}: duplicate Any-Cµ4 side-chain rows for {label}.")
        any_side_row = any_side_matches.iloc[0] if not any_side_matches.empty else None

        site_all = {s: int(site_matrix_all.loc[label, s]) for s in SITE_ORDER}
        records.append({
            "FcµR_residue": label, "Observed_WT_3letter": observed_3, "Observed_WT_1letter": observed_1,
            "Mutation": mutation, "Expected_WT": wt, "FoldX_DDG_kcal_mol": foldx,
            "PremPS_DDG_kcal_mol": premps,
            "Experimental_mutation_site": pos in EXPERIMENTAL_MUTATION_POSITIONS,
            "PrimaryCmu4_AllAtom_OccupancyWeighted_frequency": float(all_row["Occupancy_weighted_contact_frequency"]),
            "PrimaryCmu4_FcSidechain_OccupancyWeighted_frequency": (
                float(side_row["Occupancy_weighted_contact_frequency"]) if side_row is not None else None
            ),
            "AnyCmu4_AllAtom_OccupancyWeighted_frequency": (
                float(any_row["Occupancy_weighted_contact_frequency"]) if any_row is not None else None
            ),
            "AnyCmu4_FcSidechain_OccupancyWeighted_frequency": (
                float(any_side_row["Occupancy_weighted_contact_frequency"]) if any_side_row is not None else None
            ),
            **{f"AllAtom_Contact_{s}": site_all[s] for s in SITE_ORDER},
        })
    return pd.DataFrame(records)


def run_fig2b_pipeline():
    validate_config()
    dbrefs = parse_dbref_records()
    make_dbref_audit(dbrefs)
    model = load_model()
    info = PDB_INFO[PDB_ID_B]
    fc_ids = _as_list(info["Fc"])
    ig_ids = _as_list(info["Ig"])
    if len(fc_ids) != 8 or set(fc_ids) != set(SITE_TO_FC_CHAIN.values()):
        raise ValueError("8BPE receptor chain list must match the eight site assignments")
    if not set(SITE_TO_PRIMARY_IG_CHAIN.values()) <= set(ig_ids):
        raise ValueError("8BPE primary IgM chain not in configured IgM list")
    if len(set(ig_ids)) != len(ig_ids): raise ValueError("Duplicate 8BPE IgM chain IDs")
    j = info.get("J")
    j_chain = j[0] if isinstance(j, (list, tuple)) and j else (None if isinstance(j, (list, tuple)) else j)
    make_altloc_audit(model, set(fc_ids) | set(ig_ids))
    make_hetero_classification_audit(model)
    offsets, mapping_df, fcur_db = validate_fcur_mapping(model, fc_ids, dbrefs)
    audit_fcur_full_mapping(model, fc_ids, fcur_db)
    audit_fcur_reference_sequence(model, fc_ids, fcur_db)
    make_occupancy_audit()
    audit_stalk_across_structures()
    audit_stalk(model, fc_ids, fcur_db)
    validate_igm_author_numbering(ig_ids, dbrefs)
    audit_igm_cmu4_homology(model, ig_ids)
    calculate_chain_geometry(model, fc_ids, ig_ids, offsets)
    pair_df, residue_df, extra_df = run_contact_analysis(model, fc_ids, ig_ids, j_chain, offsets)
    pair_df, residue_df, extra_df = add_uniprot_positions(pair_df, residue_df, extra_df, offsets)
    site_mapping = validate_site_mapping(model, fc_ids, ig_ids, offsets)
    site_mapping.to_csv(FILES["mapping_template"], index=False, encoding="utf-8-sig")
    chain_matrix = build_chain_matrix(residue_df, fc_ids, "all_heavy")
    chain_matrix.to_csv(FILES["chain_matrix"], encoding="utf-8-sig")
    chain_summary = make_chain_summary(residue_df, fc_ids)
    chain_summary.to_csv(FILES["chain_contacts"], index=False, encoding="utf-8-sig")
    site_contacts = build_site_specific_contacts(residue_df)
    matrices = {}
    for name, mode, cls in [("site_matrix_all", "all_heavy", "Primary_corresponding_Cmu4_subunit"),
                            ("site_matrix_side", "sidechain", "Primary_corresponding_Cmu4_subunit"),
                            ("site_matrix_any", "all_heavy", "Any_Cmu4_subunit"),
                            ("site_matrix_any_side", "sidechain", "Any_Cmu4_subunit")]:
        m = make_site_contact_matrix(chain_matrix, site_contacts, mode, cls)
        m.to_csv(FILES[name], encoding="utf-8-sig")
        matrices[name] = m
    weighted = {}
    for name, key in [("weighted_all", "site_matrix_all"), ("weighted_side", "site_matrix_side"),
                      ("weighted_any", "site_matrix_any"), ("weighted_any_side", "site_matrix_any_side")]:
        w = weighted_frequency(matrices[key])
        verify_weighted_frequency(matrices[key], w, name)
        w.to_csv(FILES[name], index=False, encoding="utf-8-sig")
        weighted[name] = w
    mutation_site_contacts = extract_mutation_site_contacts(
        weighted["weighted_all"], weighted["weighted_side"],
        matrices["site_matrix_all"], matrices["site_matrix_side"],
        weighted_any=weighted["weighted_any"],
        weighted_any_side=weighted["weighted_any_side"],
    )
    mutation_site_contacts.to_csv(FILES["mutation_site_contacts"], index=False, encoding="utf-8-sig")
    # Inclusion checks: these are nested selections, not independent samples.
    for smaller, larger in [("site_matrix_side", "site_matrix_all"),
                            ("site_matrix_any_side", "site_matrix_any"),
                            ("site_matrix_all", "site_matrix_any"),
                            ("site_matrix_side", "site_matrix_any_side")]:
        if not (matrices[smaller] <= matrices[larger]).all().all():
            raise ValueError(f"Contact-selection inclusion failed: {smaller} vs {larger}")
    # All plotted receptor positions must be represented in each of the eight chains.
    for fc_id in fc_ids:
        observed = {f"{r.resname}{int(r.id[1])+offsets[fc_id]}" for r in model[fc_id]
                    if is_protein_residue(r) and FCUR_UNIPROT_RANGE[0] <= int(r.id[1])+offsets[fc_id] <= FCUR_UNIPROT_RANGE[1] and get_residue_atoms(r)}
        missing = set(chain_matrix.index) - observed
        if missing:
            raise ValueError(f"{fc_id}: unresolved receptor positions in contact matrix: {sorted(missing)}")
    return weighted, mutation_site_contacts


def _short_label(x: str) -> str:
    m = re.match(r"([A-Z]{3})(\d+)", x)
    if not m: return x
    aa3, num = m.groups()
    return AA3_TO_1.get(aa3, "X") + num


def _style_axes(ax, tick_size=8):
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.7)
    ax.tick_params(width=0.7, labelsize=tick_size)
    ax.grid(False)

def _prepare_panel_B_data(weighted):
    """Two plotted series, both all-heavy-atom; retain all four tables."""
    key = "FcµR_residue_O60667"
    freq = "Occupancy_weighted_contact_frequency"
    a = weighted["weighted_all"].set_index(key)[freq]
    b = weighted["weighted_any"].set_index(key)[freq]
    if not a.index.is_unique or not b.index.is_unique or set(a.index) != set(b.index):
        raise ValueError("Panel B residue labels differ between chain selections")
    order = sorted(a.index, key=lambda x: int(re.search(r"\d+", x).group()))
    a, b = a.reindex(order).to_numpy(float), b.reindex(order).to_numpy(float)
    if not np.isfinite(np.r_[a,b]).all() or np.any(a < 0) or np.any(b > 1+1e-12) or np.any(a > b+1e-12):
        raise ValueError("Invalid Panel B frequencies or chain inclusion")
    return [_short_label(x) for x in order], a, b


def plot_combined_figure(labels_A, counts_A, colors_A, total_A, labels_B, assigned_freqs, all_chain_freqs):
    """Preserve the physical layout of the supplied Figure 2 version."""
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    n_A, n_B = len(labels_A), len(labels_B)
    require(n_A > 0 and n_B > 0, 'Both Figure 2 panels require data')
    scale = float(FONT_SIZE) / 9.0
    bar_width, pitch_A, pitch_B = 0.075*scale, 0.18*scale, 0.33*scale
    pair_offset = (bar_width + 0.020*scale)/2
    edge_clearance = 0.195
    x_A = edge_clearance + bar_width/2 + np.arange(n_A)*pitch_A
    x_B = edge_clearance + bar_width/2 + pair_offset + np.arange(n_B)*pitch_B
    W_A = 2*edge_clearance + bar_width + (n_A-1)*pitch_A
    W_B = 2*edge_clearance + bar_width + 2*pair_offset + (n_B-1)*pitch_B
    H=2.51; left,right=1.5,0.35; bottom,gap,top=1.15,0.65*H,0.3
    W_total,H_total=left+max(W_A,W_B)+right,bottom+2*H+gap+top
    fig=Figure(figsize=(W_total,H_total),facecolor='white',layout='none'); FigureCanvasAgg(fig)
    axA=fig.add_axes([left/W_total,(bottom+H+gap)/H_total,W_A/W_total,H/H_total])
    axB=fig.add_axes([left/W_total,bottom/H_total,W_B/W_total,H/H_total])
    axA.bar(x_A,counts_A,width=bar_width,color=colors_A,edgecolor='none',linewidth=0)
    axA.set_xlim(0,W_A); axA.set_xticks(x_A); axA.set_xticklabels(labels_A,rotation=45,ha='right',va='top',rotation_mode='anchor',fontsize=FONT_SIZE*0.85,fontfamily=FONT_FAMILY)
    axA.set_ylabel('Number of structures with ≥1 contact',fontsize=FONT_SIZE); axA.set_xlabel('FcµR-D1–Fcµ residue pair',fontsize=FONT_SIZE)
    axA.set_ylim(0,8); axA.set_yticks(range(8))
    for positions,frequencies,color,label in [(x_B-pair_offset,assigned_freqs,PANEL_B_ASSIGNED_COLOR,'Site-assigned Cµ4 chain'),(x_B+pair_offset,all_chain_freqs,PANEL_B_ALL_CHAINS_COLOR,'All Cµ4 chains considered')]:
        axB.bar(positions,frequencies,width=bar_width,color=color,label=label,edgecolor='none',linewidth=0)
        for pos,val in zip(positions,frequencies):
            if np.isclose(val,0,atol=1e-12): axB.text(pos,0.012,'0',ha='center',va='bottom',fontsize=FONT_SIZE-1,color=PANEL_B_ZERO_COLOR)
    axB.set_xlim(0,W_B); axB.set_xticks(x_B); axB.set_xticklabels(labels_B,rotation=45,ha='right',va='top',rotation_mode='anchor',fontsize=FONT_SIZE*0.90,fontfamily=FONT_FAMILY)
    axB.legend(ncol=1,title='Cµ4 chain selection',bbox_to_anchor=(1-0.09*scale/W_B,1-0.08*scale/H),loc='upper right',frameon=False,fontsize=FONT_SIZE,title_fontsize=FONT_SIZE,borderaxespad=0,handlelength=1.35,handletextpad=0.45,columnspacing=1.1,labelspacing=0.35,borderpad=0,alignment='left')
    axB.set_ylabel('Marginal-occupancy-weighted\ncontact frequency',fontsize=FONT_SIZE); axB.set_xlabel('FcµR-D1 residue',fontsize=FONT_SIZE,labelpad=10)
    axB.set_ylim(0,1.25); axB.set_yticks([0,0.25,0.50,0.75,1.0])
    letters=[]; letter_offset=ScaledTranslation(-0.22,0.14,fig.dpi_scale_trans)
    for ax,letter in [(axA,'A'),(axB,'B')]:
        ax.set_facecolor('white'); _style_axes(ax,tick_size=FONT_SIZE)
        ax.tick_params(axis='x',length=2.2,pad=2,labelsize=FONT_SIZE*0.85)
        letters.append(ax.text(0,1,letter,transform=ax.transAxes+letter_offset,fontsize=FONT_SIZE,fontfamily=FONT_FAMILY,fontweight='bold',va='bottom',ha='right',color='black',clip_on=False))
    for _ in range(12):
        fig.canvas.draw(); renderer=fig.canvas.get_renderer(); leg=axB.get_legend().get_window_extent(renderer)
        if not any(leg.overlaps(bar.get_window_extent(renderer)) for bar in axB.patches if bar.get_height()>0): break
        axB.set_ylim(0,axB.get_ylim()[1]*1.05)
    else: raise ValueError('Cannot place legend without covering bars')
    fig.canvas.draw(); renderer=fig.canvas.get_renderer()
    widths=[bar.get_window_extent(renderer).width/fig.dpi for ax in (axA,axB) for bar in ax.patches]
    require(np.allclose(widths,bar_width,rtol=1e-9,atol=1e-6),'Unequal physical bar widths')
    require(np.isclose(axA.bbox.x0,axB.bbox.x0,atol=1e-6) and np.isclose(axA.bbox.height,axB.bbox.height,atol=1e-6),'Panel alignment differs')
    require(axB.bbox.width<axA.bbox.width,'Panel B must be narrower for these data')
    for ax,letter in zip((axA,axB),letters):
        lab=letter.get_window_extent(renderer); require(np.isclose((ax.bbox.x0-lab.x1)/fig.dpi,0.22,atol=1e-6) and np.isclose((lab.y0-ax.bbox.y1)/fig.dpi,0.14,atol=1e-6),'Panel letter offset differs')
        ticks=ax.get_xticklabels(); tick_x=ax.transData.transform(np.column_stack([ax.get_xticks(),np.zeros(len(ticks))]))[:,0]
        max_height=max(max(t.get_fontsize()*fig.dpi/72,renderer.get_text_width_height_descent(t.get_text(),t.get_fontproperties(),False)[1]) for t in ticks)
        require(all(np.isclose(t.get_rotation(),45) for t in ticks) and (len(ticks)<2 or np.min(np.diff(tick_x))*np.sin(np.pi/4)>=max_height),'X tick label clearance differs')
        boxes=[bar.get_window_extent(renderer) for bar in ax.patches]
        require(np.allclose([(min(b.x0 for b in boxes)-ax.bbox.x0)/fig.dpi,(ax.bbox.x1-max(b.x1 for b in boxes))/fig.dpi],edge_clearance,rtol=0,atol=1e-6),'Outer-bar clearance differs')
    leg=axB.get_legend().get_window_extent(renderer)
    require(axB.bbox.x0<leg.x0<leg.x1<axB.bbox.x1 and axB.bbox.y0<leg.y0<leg.y1<axB.bbox.y1,'Legend outside or touching frame')
    require(axA.get_legend() is None and np.allclose(axA.get_ylim(),(0,8)),'Panel A range or legend differs')
    require(axA.xaxis.label.get_window_extent(renderer).y0>axB.bbox.y1,'Panel A title overlaps panel B')
    require(np.isclose((axA.bbox.y0-axB.bbox.y1)/fig.dpi,gap,atol=1/fig.dpi),'Panel gap differs')
    base=OUTPUT_DIR/'Main_Figures'/'Figure_2'; base.parent.mkdir(parents=True,exist_ok=True)
    raster_dpi=min(DPI,int(65000/max(fig.get_size_inches())))
    fig.savefig(f'{base}.pdf',dpi=DPI,facecolor='white',bbox_inches='tight',pad_inches=0.10)
    for ext in ('png','jpg'): fig.savefig(f'{base}.{ext}',dpi=raster_dpi,facecolor='white',bbox_inches='tight',pad_inches=0.10)
    plt.close(fig)


def export_audit_workbook(path):
    """Build the complete intermediate Panel B workbook for validation and packaging."""
    unused = {"structure_audit", "pair_homology_primary", "pair_homology_aux", "pair_homology_aux_side", "pair_weighted_side", "workbook"}
    # Stable, descriptive Excel sheet names. Legacy raw headers remain intact
    # for traceability; the Sheet_Index gives their operational meaning.
    sheet_names = {'weighted_all': 'Weighted_Assigned_AllHeavy', 'weighted_side': 'Weighted_Assigned_FcSidechain', 'weighted_any': 'Weighted_AllChains_AllHeavy', 'weighted_any_side': 'Weighted_AllChains_FcSidechain', 'site_matrix_all': 'Matrix_Assigned_AllHeavy', 'site_matrix_side': 'Matrix_Assigned_FcSidechain', 'site_matrix_any': 'Matrix_AllChains_AllHeavy', 'site_matrix_any_side': 'Matrix_AllChains_FcSidechain', 'occupancy_audit': 'Site_Occupancy', 'mapping_template': 'Site_Chain_Mapping', 'site_contacts': 'Site_ResiduePair_Contacts', 'igm_homology_audit': 'IgM_Cmu4_Homology', 'fcur_full_mapping': 'FcR_Full_UniProt_Mapping', 'stalk_all_structures': 'Stalk_All7_Structures', 'table3': 'Mutation_Site_Contact_Audit'}
    files = sorted([(k,p) for k,p in FILES.items() if k not in unused and p.suffix == ".csv"],
                   key=lambda item: item[1].name)
    missing = [str(p) for k,p in files if not p.is_file()]
    if missing:
        raise FileNotFoundError("Missing expected current audit outputs: " + "; ".join(missing))
    fig2b_xlsx = Path(path)
    index_rows = []
    used = {"Sheet_Index"}
    with pd.ExcelWriter(fig2b_xlsx, engine="openpyxl") as writer:
        for key, filepath in files:
            df = pd.read_csv(filepath)
            if len(df) > 1_048_575:
                raise ValueError(f"Excel row limit exceeded: {filepath}")
            name = sheet_names.get(key, filepath.stem[:31])
            if name in used or len(name)>31:
                raise ValueError(f"Non-unique or invalid sheet name: {name}")
            used.add(name)
            df.to_excel(writer, sheet_name=name, index=False)
            ws = writer.sheets[name]
            ws.freeze_panes = "A2"
            ws.auto_filter.ref = ws.dimensions
            ws.sheet_view.showGridLines = False
            index_rows.append({"Sheet":name,"Source_file":filepath.name,"Rows":len(df),
                               "Columns":len(df.columns),"Definition":
                               ("Site-assigned Cµ4 chain; receptor side-chain heavy atoms; target all heavy atoms" if key in ("weighted_side","site_matrix_side") else
                                "Site-assigned Cµ4 chain; all heavy atoms on both proteins" if key in ("weighted_all","site_matrix_all") else
                                "All Cµ4 chains considered (logical OR); receptor side-chain heavy atoms; target all heavy atoms" if key in ("weighted_any_side","site_matrix_any_side") else
                                "All Cµ4 chains considered (logical OR); all heavy atoms on both proteins" if key in ("weighted_any","site_matrix_any") else
                                "Raw audit; legacy Primary refers to the site-assigned chain, not a functional hierarchy")})
        pd.DataFrame(index_rows).to_excel(writer, sheet_name="Sheet_Index", index=False)
    print(f"Figure 2B Excel saved to: {fig2b_xlsx}")
    print(f"Total Figure 2B audit sheets: {len(files)} + Sheet_Index")


SITES = ['1f','2f','2b','3f','3b','4f','4b','5b']
LABEL = 'FcµR_residue_O60667'
FREQ = 'Occupancy_weighted_contact_frequency'
PRIMARY = 'Primary_corresponding_Cmu4_subunit'
NONPRIMARY = 'Non_primary_Cmu4_contact'
MODES = {
    'Primary_all_heavy': ('all_heavy', PRIMARY, 'Figure_2B_Site_Primary_Cmu4_AllAtom_Contact_Matrix', 'Figure_2B_PrimaryCmu4_AllAtom_Occupancy_Weighted'),
    'Primary_receptor_sidechain': ('sidechain', PRIMARY, 'Figure_2B_Site_Primary_Cmu4_FcSidechain_Contact_Matrix', 'Figure_2B_PrimaryCmu4_FcSidechain_Occupancy_Weighted'),
    'Any_all_heavy': ('all_heavy', 'any', 'Figure_2B_Site_AnyCmu4_AllAtom_Contact_Matrix', 'Figure_2B_AnyCmu4_AllAtom_Occupancy_Weighted'),
    'Any_receptor_sidechain': ('sidechain', 'any', 'Figure_2B_Site_AnyCmu4_FcSidechain_Contact_Matrix', 'Figure_2B_AnyCmu4_FcSidechain_Occupancy_Weighted'),
}

def require(condition, message):
    if not condition:
        raise ValueError(message)

SHEET_ALIASES = {
    'Figure_2B_Occupancy_Audit':'Site_Occupancy',
    'Figure_2B_Site_Chain_Mapping_Audit':'Site_Chain_Mapping',
    'Figure_2B_IgM_Cmu4_Homology_Audit':'IgM_Cmu4_Homology',
    'Figure_2B_Site_Specific_Primary_NonPrimary_Contacts':'Site_ResiduePair_Contacts',
    'Figure_2B_FcµR_Full_UniProt_Mapping_Audit':'FcR_Full_UniProt_Mapping',
    'Figure_2B_All_Structures_FcµR_Stalk_Coverage_Audit':'Stalk_All7_Structures',
}
for key, matrix_name, weighted_name in [
    ('Primary_all_heavy','Matrix_Assigned_AllHeavy','Weighted_Assigned_AllHeavy'),
    ('Primary_receptor_sidechain','Matrix_Assigned_FcSidechain','Weighted_Assigned_FcSidechain'),
    ('Any_all_heavy','Matrix_AllChains_AllHeavy','Weighted_AllChains_AllHeavy'),
    ('Any_receptor_sidechain','Matrix_AllChains_FcSidechain','Weighted_AllChains_FcSidechain'),
]:
    SHEET_ALIASES[MODES[key][2]]=matrix_name
    SHEET_ALIASES[MODES[key][3]]=weighted_name

def read_sheet(book, stem):
    # Accept original 31-character truncated names or the new stable names.
    candidates = list(dict.fromkeys([SHEET_ALIASES.get(stem, stem[:31]), stem[:31]]))
    found = [name for name in candidates if name in book.sheet_names]
    require(len(found)==1, f'Expected exactly one sheet for {stem}: {found}')
    return book.parse(found[0])

def analyse(workbook):
    book = pd.ExcelFile(workbook)
    occ = read_sheet(book, 'Figure_2B_Occupancy_Audit')
    require(len(occ)==8 and set(occ.Binding_site)==set(SITES), 'Invalid site list')
    w = occ.set_index('Binding_site').Marginal_occupancy.reindex(SITES).astype(float)
    require(np.isfinite(w).all() and w.between(0,1).all() and (w>0).all(), 'Invalid occupancies')
    require(np.isclose(w.sum(),3.705,rtol=0,atol=1e-12), 'Unexpected 8BPE occupancy denominator')
    mapping_raw = read_sheet(book, 'Figure_2B_Site_Chain_Mapping_Audit')
    require(len(mapping_raw)==8 and set(mapping_raw.Binding_site)==set(SITES), 'Invalid site mapping list')
    mapping = mapping_raw.set_index('Binding_site').reindex(SITES)
    require(mapping.index.is_unique and mapping['FcµR_chain'].nunique()==8, 'Invalid site-to-receptor mapping')
    require(np.allclose(mapping.Marginal_occupancy,w,rtol=0,atol=1e-12), 'Mapping occupancy mismatch')
    h = read_sheet(book, 'Figure_2B_IgM_Cmu4_Homology_Audit')
    require(h.Same_author_residue_positions.eq(True).all() and h.Sequence_identical.eq(True).all(), 'IgM numbering/homology audit failed')
    d = read_sheet(book, 'Figure_2B_Site_Specific_Primary_NonPrimary_Contacts')
    require(len(d)>0 and d.Target_region.eq('Cmu4').all(), 'Expected Cmu4 contact records only')
    require(set(d.Atom_mode)=={'all_heavy','sidechain'}, 'Expected both atom definitions')
    require(d.Binding_site.isin(SITES).all() and d.Target_chain.isin(h.IgM_chain).all(), 'Unexpected site or target chain')
    require(d['FcµR_chain'].eq(d.Binding_site.map(mapping['FcµR_chain'])).all(), 'Receptor chain mismatch')
    require(np.allclose(d.Marginal_occupancy,d.Binding_site.map(w),rtol=0,atol=1e-12), 'Contact occupancy mismatch')
    require(d.Primary_IgM_Cmu4_chain.eq(d.Binding_site.map(mapping.Assigned_primary_IgM_chain)).all(), 'Primary chain mismatch')
    require(np.array_equal(d.Contact_class,np.where(d.Target_chain.eq(d.Primary_IgM_Cmu4_chain),PRIMARY,NONPRIMARY)), 'Contact class mismatch')
    require(d.Minimum_distance_A.between(0,4.5+1e-9).all(), 'Distance exceeds cutoff')
    d['Fc_residue'] = d['FcµR_residue_name'] + d['FcµR_UniProt_residue'].astype(int).astype(str)
    d['Ig_residue'] = d.Target_residue_name + d.Target_residue.astype(int).astype(str)
    d['pair'] = d.Fc_residue + '–' + d.Ig_residue
    pair_labels = sorted(d.pair.unique(),key=lambda p:tuple(map(int,re.findall(r'\d+',p))))
    matrices, pair_matrices, summary = {}, {}, []
    labels = None
    for key,(mode,cls,matstem,freqstem) in MODES.items():
        m = read_sheet(book,matstem).set_index(LABEL)[SITES]
        require(m.index.is_unique and np.isin(m.to_numpy(),[0,1]).all(), f'Invalid matrix: {key}')
        if labels is None: labels = m.index
        require(set(labels)==set(m.index), f'Residue set mismatch: {key}')
        m = m.reindex(labels).astype(int)
        q = d[d.Atom_mode.eq(mode)]
        if cls!='any': q=q[q.Contact_class.eq(cls)]
        require(q.Fc_residue.isin(labels).all(), f'Unmapped contact residue: {key}')
        rec = pd.DataFrame(0,index=labels,columns=SITES)
        pm = pd.DataFrame(0,index=pair_labels,columns=SITES)
        for residue,pair,site in q[['Fc_residue','pair','Binding_site']].drop_duplicates().itertuples(index=False,name=None):
            rec.loc[residue,site] = 1
            pm.loc[pair,site] = 1
        require(np.array_equal(rec.to_numpy(),m.to_numpy()), f'Contact records and matrix differ: {key}')
        old=read_sheet(book,freqstem).set_index(LABEL)
        require(old.index.is_unique and set(old.index)==set(labels), f'Frequency labels differ: {key}')
        old=old.reindex(labels)
        calc=m.dot(w)/w.sum()
        require(np.allclose(calc,old[FREQ],rtol=0,atol=1e-12), f'Weighted frequency mismatch: {key}')
        require(np.array_equal(m.sum(axis=1),old.Number_of_sites_with_contact), f'Site counts differ: {key}')
        require(np.allclose(m.dot(w),old.Occupancy_weighted_numerator,rtol=0,atol=1e-12), f'Numerator differs: {key}')
        require(np.allclose(old.Occupancy_sum_denominator,w.sum(),rtol=0,atol=1e-12), f'Denominator differs: {key}')
        require(np.array_equal(m.to_numpy(),old[[f'Contact_{site}' for site in SITES]].to_numpy()), f'Weighted table contact columns differ: {key}')
        matrices[key]=m; pair_matrices[key]=pm
        summary.append({'Definition':key,'Residues_with_contact':int((m.sum(axis=1)>0).sum()),'Positive_residue_site_indicators':int(m.to_numpy().sum()),'Residues_contacting_all_8_sites':int((m.sum(axis=1)==8).sum()),'Distinct_residue_pairs_with_contact':int((pm.sum(axis=1)>0).sum())})
    for collection in [matrices,pair_matrices]:
        for scope in ['Primary','Any']:
            require((collection[scope+'_receptor_sidechain']<=collection[scope+'_all_heavy']).all().all(), f'Side-chain subset failed: {scope}')
        for atoms in ['all_heavy','receptor_sidechain']:
            require((collection['Primary_'+atoms]<=collection['Any_'+atoms]).all().all(), f'Primary subset failed: {atoms}')
    # Verify all displayed receptor positions are resolved in each modeled receptor.
    ref=read_sheet(book,'Figure_2B_FcµR_Full_UniProt_Mapping_Audit')
    ref=ref[ref.Mapping_status.eq('Mapped_in_range')].copy()
    ref['label']=ref.Residue_name+ref.UniProt_O60667_residue.astype(int).astype(str)
    for chain in mapping['FcµR_chain']:
        require(set(labels)<=set(ref.loc[ref['FcµR_chain'].eq(chain),'label']), f'Unresolved displayed receptor positions: {chain}')
    # Four existing frequencies in one concise table, plus descriptive differences.
    comparison=pd.DataFrame(index=labels)
    for key,m in matrices.items():
        comparison[key+'_n_sites']=m.sum(axis=1)
        comparison[key+'_unweighted']=m.mean(axis=1)
        comparison[key+'_weighted']=m.dot(w)/w.sum()
    comparison['Gly_no_sidechain_heavy_atoms']=comparison.index.str.startswith('GLY')
    # Difference counts site indicators with backbone-mediated contact but no detected receptor-side-chain contact.
    for scope in ['Primary','Any']:
        delta=matrices[scope+'_all_heavy']-matrices[scope+'_receptor_sidechain']
        comparison[scope+'_backbone_without_detected_sidechain_n_sites']=delta.sum(axis=1)
        comparison[scope+'_backbone_without_detected_sidechain_weighted']=delta.dot(w)/w.sum()
    comparison.index.name=LABEL
    # New post-processing: pair-level frequencies, retaining the same denominator for all sites.
    pairs=pd.DataFrame(index=pair_labels)
    details=[]
    for key,pm in pair_matrices.items():
        pairs[key+'_n_sites']=pm.sum(axis=1)
        pairs[key+'_unweighted']=pm.mean(axis=1)
        pairs[key+'_weighted']=pm.dot(w)/w.sum()
        long=pm.reset_index(names='Residue_pair').melt(id_vars='Residue_pair',var_name='Binding_site',value_name='Contact')
        long['Definition']=key; long['Marginal_occupancy']=long.Binding_site.map(w)
        details.append(long)
    pairs.index.name='FcµR–IgM_Cmu4_residue_pair'
    return w, mapping, matrices, comparison, pd.DataFrame(summary), pairs, pd.concat(details,ignore_index=True)

def public_names(df):
    def label(x):
        return x.replace('Primary_', 'Site_assigned_').replace('Any_', 'All_Cmu4_chains_')
    result=df.rename(columns=label).copy()
    if 'Definition' in result:
        result['Definition']=result['Definition'].map(label)
    return result

def write_excel(path, frames):
    from openpyxl.styles import Font, PatternFill, Border, Side, Alignment
    from openpyxl.utils import get_column_letter
    path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(path, engine='openpyxl') as writer:
        for sheet, df in frames.items():
            df.to_excel(writer,sheet_name=sheet,index=False)
            ws=writer.sheets[sheet]
            ws.freeze_panes='B2'; ws.auto_filter.ref=ws.dimensions
            ws.sheet_view.showGridLines=False
            for c in ws[1]:
                c.font=Font(bold=True,color='000000'); c.fill=PatternFill('solid',fgColor='FFFFFF')
                c.border=Border(bottom=Side(style='thin',color='000000'))
                c.alignment=Alignment(wrap_text=True,vertical='center')
            ws.row_dimensions[1].height=42
            for i,col in enumerate(df.columns,1):
                longest=max([len(str(col))]+[len(str(x)) for x in df[col].head(100)])
                ws.column_dimensions[get_column_letter(i)].width=min(max(13,longest+2),42)
                if any(x in str(col).lower() for x in ['weighted','occupancy','fraction','frequency','numerator','denominator']) and pd.api.types.is_float_dtype(df[col]):
                    for cells in ws.iter_cols(min_col=i,max_col=i,min_row=2):
                        for c in cells: c.number_format='0.000000'

ROOT = Path(__file__).resolve().parent.parent
EXPECTED_PDBS = {'7YTE','7YTC','7YTD','7YSG','8BPE','8BPF','8BPG'}


def load_occurrence(path):
    d = pd.read_excel(path, sheet_name='Figure_2A_Occurrence')
    require('Occurrence' in d.columns, 'Missing Figure 2A Occurrence column')
    candidates = [c for c in d.columns if 'residue pair' in str(c).lower() or str(c).lower() == 'pair']
    require(len(candidates) == 1, f'Expected one residue-pair column: {candidates}')
    d = d[[candidates[0], 'Occurrence']].rename(columns={candidates[0]:'FcµR-D1–IgM Fc residue pair'})
    pair = d.iloc[:,0]
    require(pair.notna().all() and pair.astype(str).str.strip().ne('').all() and not pair.duplicated().any(), 'Invalid or duplicate residue pairs')
    n = pd.to_numeric(d.Occurrence,errors='raise')
    require(n.between(1,7).all() and (n%1==0).all(), 'Occurrence must be an integer from 1 to 7')
    d['Occurrence'] = n.astype(int)
    require(len(d)>0, 'No Figure 2A contacts')
    return d


def load_stalk(book):
    d=read_sheet(book,'Figure_2B_All_Structures_FcµR_Stalk_Coverage_Audit')
    required=['PDB_ID','FcµR_chain','Audit_status','ATOM_post_D1_residue_count_ge125',
              'SEQRES_length','SEQRES_post_D1_residue_count_ge125','SEQRES_vs_DBREF_status']
    require(set(required)<=set(d.columns), f'Missing stalk audit fields: {set(required)-set(d.columns)}')
    require(set(d.PDB_ID)==EXPECTED_PDBS and len(d)==22 and d['FcµR_chain'].notna().all(), 'Unexpected seven-structure stalk coverage')
    require(not d.duplicated(['PDB_ID','FcµR_chain']).any(), 'Duplicate receptor chain in stalk audit')
    require(d.Audit_status.eq('Audited').all() and d.SEQRES_vs_DBREF_status.eq('Validated').all(), 'Unvalidated stalk audit rows')
    for name in ['ATOM_post_D1_residue_count_ge125','SEQRES_length','SEQRES_post_D1_residue_count_ge125']:
        v=pd.to_numeric(d[name],errors='raise')
        require(v.notna().all() and (v>=0).all() and (v%1==0).all(), f'Invalid counts: {name}')
    require((d.ATOM_post_D1_residue_count_ge125<=d.SEQRES_post_D1_residue_count_ge125).all(), 'Resolved post-D1 count exceeds construct coverage')
    return d



# Figure 2 source data and supplementary data are ONE publication workbook.
# Existing sheets are kept intact; no second copy of the same S5–S9 table is exported.
PUBLICATION_BOOK = "Figure_2_occupancy_weighted_barplot_data.xlsx"

# Excel sheet names (31-character limit); publication roles, not computational classifications.
PUBLICATION_SHEETS = {
    "stalk_all_structures": ("Table1_Stalk_Chain_Detail", "Table 1; structural preparation; Figures 2A and 2B", "Supporting data", "Construct sequence and resolved post-D1 coverage across all seven structures"),
    "altloc_audit": ("Fig2B_Alternate_Conformations", "Figure 2B", "Supporting data", "Alternate-conformation selection records"),
    "weighted_any": ("Fig2B_Freq_AllChains_AllHeavy", "Figure 2B", "Direct figure source data", "Source data: all Cµ4 chains considered; all-heavy-atom contacts"),
    "weighted_any_side": ("Fig2B_Freq_AllChains_Sidechain", "Figure 2B", "Supporting data", "All Cµ4 chains considered; FcµR side-chain-restricted contacts"),
    "contact_pairs": ("Fig2B_Atom_Pair_Contacts", "Figure 2B", "Supporting data", "Atom-level intermolecular Cµ4 contacts"),
    "chain_contacts": ("Fig2B_Chain_Contact_Summary", "Figure 2B", "Supporting data", "Receptor-chain-level Cµ4 contact counts"),
    "dbref_audit": ("Fig2B_DBREF_Records", "Figure 2B", "Supporting data", "Deposited sequence-reference records"),
    "chain_matrix": ("Fig2B_AllCmu4_Chain_Matrix", "Figure 2B", "Supporting data", "Binary Cµ4 contact indicators by FcµR chain (all heavy atoms)"),
    "chain_geometry": ("Fig2B_Receptor_Chain_Geometry", "Figure 2B", "Supporting data", "Receptor centroids relative to Cµ4 centroid; deposited coordinate frame"),
    "fcur_full_mapping": ("Fig2B_FcR_UniProt_Mapping", "Figure 2B", "Supporting data", "FcµR PDB-to-UniProt O60667 coordinate mapping"),
    "fcur_missing_positions": ("Fig2B_FcR_Unresolved_Residues", "Figure 2B", "Supporting data", "Unresolved or unmodeled FcµR-D1 residues"),
    "fcur_reference_sequence": ("Fig2B_FcR_Sequence_Comparison", "Figure 2B", "Supporting data", "ATOM and SEQRES comparison with reference sequence"),
    "residue_mapping": ("Fig2B_Mutation_Site_Mapping", "Figure 2B", "Supporting data", "Independent 8BPE mapping of 13 selected sites; prior 7YTE stability estimates are reference metadata only"),
    "fcur_seqres_vs_uniprot": ("Fig2B_FcR_Construct_Sequence", "Figure 2B", "Supporting data", "SEQRES comparison with UniProt sequence"),
    "hetero_audit": ("Fig2B_Hetero_Residue_Classes", "Figure 2B", "Supporting data", "Hetero-residue classification; not a glycan-contact calculation"),
    "igm_homology_audit": ("Fig2B_Cmu4_Sequence_Check", "Figure 2B", "Supporting data", "Cµ4 author-number and residue-identity concordance across IgM chains"),
    "igm_mapping_audit": ("Fig2B_IgM_DBREF_Numbering", "Figure 2B", "Supporting data", "IgM author-number range validation"),
    "extra_contacts": ("Fig2B_NonCmu4_Contacts", "Figure 2B scope", "Supporting data", "Contacts with Cµ3, tailpiece or J chain; not included in Cµ4 weights; no glycans"),
    "occupancy_audit": ("Fig2B_Site_Occupancy", "Figure 2B", "Supporting data", "Eight site marginal occupancies"),
    "weighted_all": ("Fig2B_Freq_Assigned_AllHeavy", "Figure 2B", "Direct figure source data", "Source data: site-assigned Cµ4 chain; all-heavy-atom contacts"),
    "weighted_side": ("Fig2B_Freq_Assigned_Sidechain", "Figure 2B", "Supporting data", "Site-assigned Cµ4 chain; FcµR side-chain-restricted contacts"),
    "contact_details": ("Fig2B_Residue_Pair_Contacts", "Figure 2B", "Supporting data", "Chain-resolved Cµ4 residue-pair contacts"),
    "site_matrix_any": ("Fig2B_Matrix_AllChains_AllHeavy", "Figure 2B", "Supporting data", "Binary residue–site contact indicators; all Cµ4 chains considered; all heavy atoms"),
    "site_matrix_any_side": ("Fig2B_Matrix_AllChains_Side", "Figure 2B", "Supporting data", "Binary residue–site contact indicators; all Cµ4 chains considered; FcµR side chain"),
    "mapping_template": ("Site_Chain_Assign", "Figure 2B", "Source for Supplementary Table S5", "Binding-site assignment and minimum distance to assigned-chain residues 465–468"),
    "site_matrix_all": ("Fig2B_Matrix_Assigned_AllHeavy", "Figure 2B", "Supporting data", "Binary residue–site contact indicators; site-assigned chain; all heavy atoms"),
    "site_matrix_side": ("Fig2B_Matrix_Assigned_Side", "Figure 2B", "Supporting data", "Binary residue–site contact indicators; site-assigned chain; FcµR side chain"),
    "site_contacts": ("Fig2B_Site_ResiduePair_Contacts", "Figure 2B", "Supporting data", "Site-resolved Cµ4 residue-pair contacts with chain assignment"),
    "stalk_audit": ("Fig2B_8BPE_D1_Stalk_Coverage", "Figure 2B", "Supporting data", "8BPE chain-specific coordinate coverage; underlying records, not a second S9 table"),
    "mutation_site_contacts": ("Fig2B_Mutation_Site_Contacts", "Figure 2B", "Supporting data", "Independent 8BPE geometric contact frequencies; prior 7YTE stability predictions are reference metadata only and do not enter contact detection or weighting"),
}
# Internal fields stay stable; human-readable labels are applied only at export.
HEADER_LABELS = {
    "FcµR-D1–IgM Fc Residue Pair":"FcµR-D1–IgM Fc residue pair", "FcµR-D1–IgM Fc residue pair":"FcµR-D1–IgM Fc residue pair", "Occurrence":"Number of PDB structures with detected contact",
    "PDB_ID":"PDB ID", "FcµR_chain":"FcµR chain (PDB author ID)", "FcR_chain":"FcµR chain (PDB author ID)", "IgM_chain":"IgM heavy chain (PDB author ID)", "Chain":"Chain (PDB author ID)",
    "FcµR_residue":"FcµR residue label", "FcµR_residue_O60667":"FcµR residue (UniProt O60667)", "FcµR_PDB_residue":"FcµR PDB author residue number", "FcµR_UniProt_residue":"FcµR UniProt O60667 position", "UniProt_O60667_residue":"UniProt O60667 position", "UniProt_position":"UniProt position", "FcµR_residue_name":"FcµR residue name", "FcµR_atom":"FcµR atom name", "Target_chain":"Target chain (PDB author ID)", "Target_residue":"Target PDB author residue number", "Target_residue_name":"Target residue name", "Target_atom":"Target atom name", "Target_region":"Target structural region", "Binding_site":"8BPE binding site", "Marginal_occupancy":"Site marginal occupancy", "Number_of_sites_with_contact":"Number of sites with detected contact", "Occupancy_weighted_contact_frequency":"Marginal-occupancy-weighted contact frequency", "Occupancy_weighted_numerator":"Sum of occupancies at contact-positive sites", "Occupancy_sum_denominator":"Sum of all eight site occupancies", "Primary_IgM_Cmu4_chain":"Site-assigned IgM Cµ4 chain", "Assigned_primary_IgM_chain":"Site-assigned IgM Cµ4 chain", "Assigned_chain_hub_min_distance_A":"Minimum distance to assigned-chain residues 465–468 (Å)", "Atom_mode":"Atom selection definition", "Contact_class":"Cµ4 chain assignment class", "Minimum_distance_A":"Minimum detected interatomic distance (Å)", "Distance_A":"Interatomic distance (Å)", "Atom_pair_count":"Number of detected atom pairs", "Definition":"Contact definition", "Contact":"Binary contact indicator (0 or 1)", "Residue_pair":"FcµR–IgM Cµ4 residue pair", "FcµR–IgM_Cmu4_residue_pair":"FcµR–IgM Cµ4 residue pair", "FoldX_DDG_kcal_mol":"Prior 7YTE FoldX ΔΔG (kcal/mol; reference only)", "PremPS_DDG_kcal_mol":"Prior 7YTE PremPS ΔΔG (kcal/mol; reference only)", "ATOM_post_D1_residue_count_ge125":"Resolved post-D1 residues (UniProt ≥125)", "SEQRES_post_D1_residue_count_ge125":"Construct post-D1 residues (UniProt ≥125)", "SEQRES_length":"Construct SEQRES length (residues)", "ATOM_post_D1_min_position":"Minimum resolved post-D1 UniProt position", "ATOM_post_D1_max_position":"Maximum resolved post-D1 UniProt position", "Audit_status":"Validation status", "Residue_resolved":"Residue coordinates present", "SG_resolved":"Sγ coordinate present", "SG_SG_distance_A":"Sγ–Sγ distance (Å)", "Both_SG_resolved":"Both Sγ coordinates present", "Min_SG_SG_A":"Minimum Sγ–Sγ distance (Å)", "Median_SG_SG_A":"Median Sγ–Sγ distance (Å)", "Max_SG_SG_A":"Maximum Sγ–Sγ distance (Å)", "Cys1":"Cys residue 1 (UniProt position)", "Cys2":"Cys residue 2 (UniProt position)", "Partner_position":"Disulfide partner (UniProt position)", "Missing_expected_heavy_atoms":"Missing expected receptor heavy atoms", "Evaluable_chains":"Chains with calculable distances", "Contact_positive_chains":"Chains with detected contacts", "Structures_with_detected_contact":"PDB structures with detected contacts", "Structures_with_evaluable_chains":"PDB structures with calculable distances", "Scope":"Target region selection", "Atom_definition":"Atom selection definition", "Chi1_deg":"Side-chain χ1 angle (°)", "Absolute_circular_Chi1_difference_deg":"Absolute circular χ1 difference (°)", "CA_displacement_A":"Cα displacement after Cµ4 superposition (Å)", "Backbone_RMSD_A":"Backbone RMSD after Cµ4 superposition (Å)", "RMSD_A":"Cα RMSD (Å)", "Reference":"Reference structure and chain", "PDB_residue":"PDB author residue number", "Target_model_kind":"Target structure type", "FCMR_position":"FcµR UniProt O60667 position", "FCMR_AA":"FcµR amino acid", "Status":"Correspondence status",
}

HEADER_LABELS.update({
    "SEQRES_UniProt_min": "First construct UniProt position",
    "SEQRES_UniProt_max": "Last construct UniProt position",
    "SEQRES_vs_DBREF_status": "SEQRES–DBREF validation status",
    "Non_blank_altlocs": "Nonblank alternate-conformation identifiers",
    "Resolution_ok": "Alternate-conformation selection valid",
    "Chosen_altloc": "Selected alternate-conformation identifier",
    "Cmu4_contacting_FcµR_residues_all_heavy": "Number of FcµR residues contacting Cµ4 (all heavy atoms)",
    "Cmu4_contacting_IgM_residues_all_heavy": "Number of IgM Cµ4 residues contacted (all heavy atoms)",
    "Cmu4_residue_pairs_all_heavy": "Number of chain-specific FcµR–Cµ4 residue pairs (all heavy atoms)",
    "Cmu4_contacting_FcµR_residues_sidechain": "Number of FcµR residues contacting Cµ4 (FcµR side-chain restricted)",
    "Azimuth_degree": "Azimuth in deposited coordinate frame (°)",
    "Elevation_degree": "Elevation in deposited coordinate frame (°)",
    "PDB_begin": "First PDB author residue number",
    "PDB_end": "Last PDB author residue number",
    "PDB_begin_ins": "First PDB insertion code",
    "PDB_end_ins": "Last PDB insertion code",
    "DB_begin": "First reference sequence position",
    "DB_end": "Last reference sequence position",
    "In_analysis_range_18_124": "Within FcµR-D1 UniProt positions 18–124",
    "ATOM_1letter": "Modeled amino acid (one-letter code)",
    "UniProt_1letter": "UniProt amino acid (one-letter code)",
    "SEQRES_1letter": "Construct amino acid (one-letter code)",
    "Expected_WT": "Reference wild-type amino acid",
    "Observed_WT": "Modeled wild-type amino acid",
    "Observed_WT_3letter": "Modeled wild-type amino acid (three-letter code)",
    "Observed_WT_1letter": "Modeled wild-type amino acid (one-letter code)",
    "Experimental_mutation_site": "Position selected for targeted variant analysis",
    "FoldX_DDG_kcal_mol": "FoldX predicted ΔΔG in 7YTE (kcal/mol)",
    "PremPS_DDG_kcal_mol": "PremPS predicted ΔΔG in 7YTE (kcal/mol)",
    "Cmu4_coordinate_count": "Number of Cµ4 residues with modeled coordinates",
    "Same_author_residue_positions": "Same modeled Cµ4 author residue positions",
    "Sequence_identical": "Modeled Cµ4 residue identities concordant",
    "Residues_with_contact": "Number of FcµR residues with detected contact",
    "Positive_residue_site_indicators": "Number of contact-positive residue–site combinations",
    "Residues_contacting_all_8_sites": "Number of residues with detected contact at all eight sites",
    "Distinct_residue_pairs_with_contact": "Number of distinct homologous residue pairs with detected contact",
    "Sidechain_atom_count": "Number of resolved FcµR side-chain heavy atoms",
    "Chains_with_complete_receptor_atoms": "Chains with complete expected receptor atom set and calculable distance",
    "Chains_total": "Total modeled receptor chains",
    "Both_SG_resolved_chains": "Receptor chains with both Sγ coordinates",
    "Structures_with_evaluable_pair": "PDB structures with both Sγ coordinates in at least one chain",
    "IgM_position": "IgM PDB author residue number",
    "IgM_author_position": "IgM PDB author residue number",
    "IgM_aa": "IgM amino acid (three-letter code)",
    "FcµR_position": "FcµR UniProt O60667 position",
    "FcµR_aa": "FcµR amino acid (three-letter code)",
    "AA": "IgM amino acid (three-letter code)",
    "Chain_1": "PDB ID and IgM chain 1",
    "Chain_2": "PDB ID and IgM chain 2",
    "Shared_fit_CA": "Number of shared Cα positions used for superposition",
    "Shared_CA_author_position": "Shared IgM PDB author residue position",
    "Cmu4_resolved_residues": "Number of modeled Cµ4 residues",
    "Cmu4_CA_count": "Number of resolved Cµ4 Cα atoms",
    "IgM_chain_has_J_contact_4p5A": "IgM chain–J chain contact detected (≤4.5 Å)",
    "J_chain_modelled": "J-chain coordinates present",
    "Minimum_detected_contact_distance_A": "Minimum detected interatomic contact distance (Å)",
    "LINSI_candidate_position": "MAFFT L-INS-i candidate reference position",
    "GINSI_candidate_position": "MAFFT G-INS-i candidate reference position",
    "Structure_candidate_position": "Structure-alignment candidate reference position",
    "Concordant_candidate_position": "Concordant sequence and structure candidate reference position",
    "Concordant_candidate_AA": "Concordant candidate amino acid (one-letter code)",
    "Sequence_candidate_AA": "Sequence-alignment candidate amino acid (one-letter code)",
    "TM_align_marker": "TM-align correspondence marker",
    "Target_CA_pLDDT_if_predicted": "Target Cα pLDDT (predicted structures only)",
})
for _scope, _display in [("PrimaryCmu4", "Site-assigned Cµ4 chain"),("AnyCmu4", "All Cµ4 chains considered")]:
    for _mode, _atoms in [("AllAtom", "all heavy atoms"),("FcSidechain", "FcµR side-chain heavy atoms; IgM all heavy atoms")]:
        HEADER_LABELS[f"{_scope}_{_mode}_OccupancyWeighted_frequency"] = f"{_display}: marginal-occupancy-weighted contact frequency ({_atoms})"
for _site in SITE_ORDER:
    HEADER_LABELS[f"AllAtom_Contact_{_site}"] = f"Site {_site} contact (site-assigned Cµ4 chain; all heavy atoms; 0 or 1)"
for _scope, _display in [("IgM_Fc", "IgM Fc"),("Cmu4", "Cµ4")]:
    for _mode, _atoms in [("all_heavy", "all heavy atoms"),("Fc_sidechain", "FcµR side-chain restricted")]:
        _prefix=f"{_scope}_{_mode}"
        HEADER_LABELS[f"{_prefix}_min_A"] = f"{_display}: minimum interatomic distance ({_atoms}; Å)"
        HEADER_LABELS[f"{_prefix}_contact_le4p5A"] = f"{_display}: detected contact ({_atoms}; ≤4.5 Å; 0 or 1)"
        HEADER_LABELS[f"{_prefix}_observation_status"] = f"{_display}: contact observation status ({_atoms})"

def publication_header(name):
    name=str(name)
    if name in HEADER_LABELS: return HEADER_LABELS[name]
    if name in SITE_ORDER: return f"Site {name} contact (0 or 1)"
    if name.startswith("Contact_") and name[8:] in SITE_ORDER: return f"Site {name[8:]} contact (0 or 1)"
    # Recognize the full compound phrases before expanding generic separators.
    for old,new in [("PrimaryCmu4", "Site-assigned Cµ4 chain"),("AnyCmu4", "All Cµ4 chains considered"),("Site_assigned_", "Site-assigned Cµ4 chain: "),("All_Cmu4_chains_", "All Cµ4 chains considered: "),("Primary_", "Site-assigned Cµ4 chain: "),("Any_", "All Cµ4 chains considered: "),("FcSidechain", "FcµR side-chain-restricted"),("AllAtom", "All-heavy-atom"),("all_heavy", "all heavy atoms"),("receptor_sidechain", "FcµR side-chain-restricted"),("Fc_sidechain", "FcµR side-chain-restricted"),("OccupancyWeighted", "marginal-occupancy-weighted"),("_weighted", "_weighted contact frequency"),("_unweighted", "_unweighted site contact proportion"),("_n_sites", "_number of contact-positive sites"),("Cmu4", "Cµ4"),("Cmu3", "Cµ3"),("FcR", "FcµR"),("_min_A", " minimum distance (Å)"),("_distance_A", " distance (Å)"),("_RMSD_A", " RMSD (Å)"),("le4p5A", "≤4.5 Å"),("_pLDDT", " pLDDT")]:
        name=name.replace(old,new)
    name=re.sub(r"_A$", " (Å)", name)
    name=re.sub(r"_deg$", " (°)", name)
    return name.replace("_"," ")

def publication_frame(df):
    result=df.rename(columns=publication_header).copy()
    require(result.columns.is_unique, "Publication header collision")
    # Replace internal categorical terminology without changing the underlying categories.
    categories={"Primary_corresponding_Cmu4_subunit":"Site-assigned Cµ4 chain", "Non_primary_Cmu4_contact":"Other Cµ4 chain", "all_heavy":"All-heavy-atom contacts", "sidechain":"FcµR side-chain-restricted contacts", "Fc_sidechain":"FcµR side-chain-restricted contacts", "IgM_Fc":"IgM Fc", "Cmu4":"Cµ4", "Cmu3":"Cµ3", "J_chain":"J chain", "Tailpiece":"Tailpiece"}
    for key in MODES:
        scope="Site-assigned Cµ4 chain" if key.startswith("Primary") else "All Cµ4 chains considered"
        atoms="all heavy atoms" if key.endswith("all_heavy") else "FcµR side-chain heavy atoms; IgM all heavy atoms"
        categories[key]=categories[public_names(pd.DataFrame({"Definition":[key]})).iloc[0,0]]=f"{scope}; {atoms}"
    for old in ("Atom_mode","Contact_class","Definition","Target_region","Scope","Atom_definition"):
        col=publication_header(old)
        if col in result: result[col]=result[col].map(lambda x:categories.get(x,x))
    return result


def consolidate_redundant_source_views(frames, records):
    """Consolidate only exact, recoverable projections; record reconstruction metadata."""
    import json
    candidates = [('Fig2B_Site_Occupancy','Site_Chain_Assign',{},False),
        ('Fig2B_Matrix_Assigned_AllHeavy','Fig2B_Freq_Assigned_AllHeavy',{},False),
        ('Fig2B_Matrix_Assigned_Side','Fig2B_Freq_Assigned_Sidechain',{},False),
        ('Fig2B_Matrix_AllChains_AllHeavy','Fig2B_Freq_AllChains_AllHeavy',{},False),
        ('Fig2B_Matrix_AllChains_Side','Fig2B_Freq_AllChains_Sidechain',{},False),
        ('Fig2B_FcR_Construct_Sequence','Fig2B_FcR_Sequence_Comparison',{},False),
        ('Fig2B_AllCmu4_Chain_Matrix','Fig2B_Freq_AllChains_AllHeavy',
         {f'FcµR chain {chain} contact (0 or 1)':site for site,chain in SITE_TO_FC_CHAIN.items()},False),
        ('Fig2B_Residue_Pair_Contacts','Fig2B_Site_ResiduePair_Contacts',{},True)]
    by_name={r['Worksheet']:r for r in records}
    for r in records:
        r.update({'Consolidation status':'Retained','Retained worksheet':r['Worksheet'],'Reconstruction instructions':'Not applicable'})
    for old,keep,rename,reorder in candidates:
        if old not in frames or keep not in frames: continue
        original=frames[old]; target=frames[keep]; mapped=original.rename(columns=rename)
        if not len(original) or len(original)!=len(target) or not mapped.columns.is_unique or not set(mapped.columns)<=set(target.columns): continue
        projection=target.loc[:,mapped.columns]; order='Original row order'
        try:
            pd.testing.assert_frame_equal(mapped.reset_index(drop=True),projection.reset_index(drop=True),check_dtype=False,check_exact=True)
        except AssertionError:
            if not reorder: continue
            try:
                cols=list(mapped.columns)
                pd.testing.assert_frame_equal(mapped.sort_values(cols).reset_index(drop=True),projection.sort_values(cols).reset_index(drop=True),check_dtype=False,check_exact=True)
            except (AssertionError,TypeError,ValueError): continue
            order='Identical row multiset; original row ordering not retained'
        by_name[old].update({'Consolidation status':'Consolidated (no unique fields or values)','Retained worksheet':keep,
            'Reconstruction instructions':json.dumps({'original_display_columns':list(original.columns),'retained_columns_in_original_order':list(mapped.columns),'row_order':order},ensure_ascii=False)})
        del frames[old]
        print(f'[OK] Redundant source view consolidated: {old} -> {keep}')
    return frames


def publish_workbook(df_A, panel_b):
    """One publication workbook; preserve all rows/columns from the supplied Panel B source."""
    w,mapping,matrices,comparison,summary,pairs,details=analyse(panel_b)
    with pd.ExcelFile(panel_b) as book:
        stalk=load_stalk(book)
        original={name:book.parse(name) for name in book.sheet_names}
    frames={}; records=[]; used=set()
    def add(name,frame,figure,table,title,source):
        require(len(name)<=31 and name not in frames,f"Invalid or duplicate worksheet: {name}")
        public=publication_frame(frame)
        if name=="Fig2B_AllCmu4_Chain_Matrix":
            public=public.rename(columns={c:f"FcµR chain {c} contact (0 or 1)" for c in frame.columns if c in SITE_TO_FC_CHAIN.values()})
        if name.startswith(('Fig2B_Matrix_', 'Fig2B_Freq_')):
            public=public.rename(columns={f'Site {site} contact (0 or 1)':site for site in SITE_ORDER})
            require(public.columns.is_unique and list(c for c in public.columns if c in SITE_ORDER)==SITE_ORDER, f'Invalid site columns in {name}')
            require(np.isin(public[SITE_ORDER].to_numpy(),[0,1]).all(), f'Invalid site indicators in {name}')
        frames[name]=public
        records.append({"Worksheet":name,"Manuscript figure or table":figure,"Data classification":table, "Direct plotted source data":"Yes" if table=="Direct figure source data" else "No","Content":title,"Original worksheet or calculation":source,"Data rows":len(public),"Data columns":len(public.columns)})
    add("Fig2A_Pair_Recurrence",df_A,"Figure 2A","Direct figure source data","Figure 2A source data: number of seven structures with a detected residue-pair contact (≤4.5 Å; resolved heavy atoms; configured IgM Fc protein chains, not Cµ4 only)","Panel A computation or supplied Panel A workbook")
    # Read old 31-character truncated titles and new intermediate sheet names.
    for key,(name,figure,table,title) in PUBLICATION_SHEETS.items():
        stem=FILES[key].stem
        candidates=list(dict.fromkeys([SHEET_ALIASES.get(stem,stem[:31]),stem[:31],*( ["Figure_2B_NonCmu4_and_Glycan_Co"] if key=="extra_contacts" else []),*( ["Mutation_Site_Contact_Audit"] if key=="mutation_site_contacts" else [])]))
        match=[x for x in candidates if x in original]
        require(len(match)==1,f"Cannot identify input worksheet {key}: {match}")
        old=match[0]; require(old not in used,f"Repeated input sheet {old}");used.add(old)
        add(name,original[old],figure,table,title,old)
    # Preserve any additional input sheet, including intermediate provenance metadata.
    for old,frame in original.items():
        if old not in used:
            add("Input_Sheet_Index" if old=="Sheet_Index" else old,frame,"Supporting data","Supporting data","Preserved input worksheet",old)
    coverage_rows = []
    for pdb, g in stalk.groupby('PDB_ID', sort=True):
        for column in ('SEQRES_UniProt_min','SEQRES_UniProt_max','SEQRES_length','SEQRES_post_D1_residue_count_ge125'):
            require(g[column].notna().all(), f'{pdb}: missing construct coverage: {column}')
        coverage_rows.append({'PDB_ID':pdb,'Receptor_chains':len(g),
            'Construct_first_UniProt_min':int(g.SEQRES_UniProt_min.min()),
            'Construct_last_UniProt_max':int(g.SEQRES_UniProt_max.max()),
            'Construct_post_D1_count_min':int(g.SEQRES_post_D1_residue_count_ge125.min()),
            'Construct_post_D1_count_max':int(g.SEQRES_post_D1_residue_count_ge125.max()),
            'Resolved_post_D1_count_max':int(g.ATOM_post_D1_residue_count_ge125.max()),
            'Chains_with_resolved_post_D1':int(g.ATOM_post_D1_residue_count_ge125.gt(0).sum())})
    add('Table1_Stalk_Summary',pd.DataFrame(coverage_rows),'Table 1','Supporting data for Table 1','Seven-entry construct and coordinate coverage summary','Validated stalk audit')
    for site in SITE_ORDER:
        summary[f"{site} (residue count)"] = [int(matrices[k][site].sum()) for k in summary["Definition"]]
    add("Contact_Def_Summary",public_names(summary),"Figure 2B","Source for Supplementary Table S6","Descriptive totals for the four operational contact definitions","Reconstructed from site matrices")
    add("Fig2B_Pair_Frequencies",public_names(pairs.reset_index()),"Figure 2B","Supporting data","8BPE: weighted and unweighted homologous residue-pair contact frequencies; one indicator per site; denominator 3.705","8BPE site-resolved residue-pair contacts")
    add("Fig2B_Pair_Site_Matrix",public_names(details),"Figure 2B","Supporting data","Binary homologous residue-pair indicators in long format","8BPE site-resolved residue-pair contacts")
    records.sort(key=lambda r: (0 if r["Worksheet"]=="Site_Chain_Assign" else 1 if r["Worksheet"]=="Contact_Def_Summary" else 2,r["Worksheet"]))
    frames=consolidate_redundant_source_views(frames,records)
    index=pd.DataFrame(records)
    frames={'Contents':index,**{r['Worksheet']:frames[r['Worksheet']] for r in records if r['Worksheet'] in frames}}
    output=OUTPUT_DIR/"Main_Figures"/PUBLICATION_BOOK
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        temp=Path(tmp)/PUBLICATION_BOOK
        write_excel(temp,frames)
        with pd.ExcelFile(temp) as check:
            require(check.sheet_names==list(frames),"Workbook sheet inventory differs")
            for name,expected in frames.items():
                actual=check.parse(name)
                pd.testing.assert_frame_equal(actual,expected,check_dtype=False,check_exact=False,rtol=1e-12,atol=1e-12)
        temp.replace(output)
    print(f"[OK] {output}; {len(frames)} sheets; all {len(original)} input sheets retained")
    return output


def main():
    print("=== Panel A: occurrence across structures ===")
    occurrence_A,total_A=compute_panel_A_occurrence()
    labels_A,counts_A,colors_A=prepare_panel_A_plot(occurrence_A,total_A)
    df_A=pd.DataFrame({"FcµR-D1–IgM Fc Residue Pair":labels_A,"Occurrence":counts_A})
    print("=== Panel B: occupancy-weighted contact frequency ===")
    original_files = FILES.copy()
    try:
        with tempfile.TemporaryDirectory(prefix='fcmr_fig2_') as tmp:
            scratch = Path(tmp)
            FILES.update({k: scratch / p.name for k,p in original_files.items()})
            weighted,_=run_fig2b_pipeline()
            labels_B,assigned,all_chains=_prepare_panel_B_data(weighted)
            intermediate=scratch/'Figure_2B_audit_data.xlsx'
            export_audit_workbook(intermediate)
            publish_workbook(df_A,intermediate)
    finally:
        FILES.clear(); FILES.update(original_files)
    plot_combined_figure(labels_A,counts_A,colors_A,total_A,labels_B,assigned,all_chains)
    print("Figure 2 and single consolidated publication workbook completed.")


def replot_from_excel(panel_a,panel_b):
    a=load_occurrence(panel_a)
    occurrence={}
    for label,count in a.itertuples(index=False,name=None):
        pair=tuple(re.split(r"[-–]",str(label)))
        if len(pair)!=2 or pair in occurrence:
            raise ValueError(f"Invalid residue pair label: {label}")
        occurrence[pair]=int(count)
    labels_A,counts_A,colors_A=prepare_panel_A_plot(occurrence,7)
    with pd.ExcelFile(panel_b) as book:
        weighted={"weighted_all":read_sheet(book,MODES["Primary_all_heavy"][3]),"weighted_any":read_sheet(book,MODES["Any_all_heavy"][3])}
    labels_B,assigned,all_chains=_prepare_panel_B_data(weighted)
    df_A=pd.DataFrame({"FcµR-D1–IgM Fc Residue Pair":labels_A,"Occurrence":counts_A})
    publish_workbook(df_A,panel_b)
    plot_combined_figure(labels_A,counts_A,colors_A,7,labels_B,assigned,all_chains)
    print("Figure 2 and the full publication workbook re-exported from existing data, without PDB recalculation.")



from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Border, Side, Alignment
from openpyxl.utils import get_column_letter
import textwrap
TITLES = {
 'S5':'Binding-site assignments, marginal occupancies and geometric relationships in the FcµR–Fcµ–J complex (8BPE; modeled FcµR-D1:Fcµ–J stoichiometry, 8:1).',
 'S6':'Sensitivity of FcµR-D1–Cµ4 contact patterns to atom and ligand-chain selection in 8BPE.',
 'S7':'Contact characteristics and disulfide geometry of FcµR-D1 cysteine residues across seven FcµR–IgM structures.',
 'S8':'Local structural variation at Cµ4 residues 465–468 in different interchain contact contexts.',
 'S9':'Sequence- and structure-based candidate residue correspondences among FcµR-D1, FcαµR and pIgR Ig-like domains.'}

FORMAL_TABLE_TITLES = {f'Table {k}': f'Table {k}. {v}' for k,v in TITLES.items()}
FORMAL_TABLE_NOTES = {f'Table {k}': '' for k in TITLES}
def academic_frames(frames):
    return frames

def read_publication_sheet(book, sheet):
    frame=book.parse(sheet)
    aliases={
        'Site_Chain_Assign':{'8BPE binding-site ID':'8BPE binding site','Marginal site occupancy (fraction)':'Site marginal occupancy','Assigned IgM Cµ4 chain (PDB author ID)':'Site-assigned IgM Cµ4 chain','Minimum FcµR-D1 distance to assigned Cµ4 residues 465–468 (Å)':'Minimum distance to assigned-chain residues 465–468 (Å)'},
        'Contact_Def_Summary':{'Distinct contacting FcµR-D1 residues (n)':'Number of FcµR residues with detected contact','Contact-positive FcµR residue–site combinations (n)':'Number of contact-positive residue–site combinations','FcµR-D1 residues contacting all eight sites (n)':'Number of residues with detected contact at all eight sites','Distinct homologous FcµR–Cµ4 contacting residue pairs (n)':'Number of distinct homologous residue pairs with detected contact',**{f'{site}: contacting FcµR residues (n)':f'{site} (residue count)' for site in SITE_ORDER}},
        'Cysteine_Contact_Summary':{'Cysteine position (UniProt O60667)':'UniProt position','Contact-positive FcµR chains (n)':'Chains with detected contacts','FcµR chains with calculable contact distance (n)':'Chains with calculable distances','Evaluable FcµR chains with complete expected receptor atoms (n)':'Chains with complete expected receptor atom set and calculable distance','Contact-positive PDB structures (n)':'PDB structures with detected contacts','PDB structures with evaluable contact distance (n)':'PDB structures with calculable distances'},
        'Disulfide_Summary':{'Cysteine 1 (UniProt O60667 position)':'Cys residue 1 (UniProt position)','Cysteine 2 (UniProt O60667 position)':'Cys residue 2 (UniProt position)','Modeled FcµR chains (n)':'Total modeled receptor chains','FcµR chains with both Sγ coordinates (n)':'Receptor chains with both Sγ coordinates','Structures with ≥1 chain containing both Sγ coordinates (n)':'PDB structures with both Sγ coordinates in at least one chain'}}
    frame=frame.rename(columns=aliases.get(sheet,{}))
    require(frame.columns.is_unique,f'Ambiguous source columns in {sheet}')
    return frame

def col(d, *names):
    hits = [x for x in names if x in d.columns]
    require(len(hits)==1, f'Expected exactly one of {names}; found {hits}; available: {list(d.columns)}')
    return d[hits[0]]

def read(path, sheet):
    return pd.read_excel(path, sheet_name=sheet, keep_default_na=False, na_values=[''])

def compact_geometry(n, mid, lo, hi, default_n, decimals=3, *, show_singleton_range=False):
    """Use actual numerical values; retain singleton ranges when requested."""
    validated=metric(n,mid,lo,hi,decimals)
    if n==0:
        value='NA'
    elif n==1:
        require(np.isclose(mid,lo,rtol=0,atol=1e-12) and np.isclose(mid,hi,rtol=0,atol=1e-12),'Singleton geometry range differs')
        value=validated.split('; n=')[0] if show_singleton_range else f'{mid:.{decimals}f}'
    else:
        value=validated.split('; n=')[0]
    return value if n==default_n else f'{value}; n={int(n)}'

def residue_display(value):
    """Format standard three-letter amino-acid labels only at formal export."""
    if not isinstance(value,str): return value
    return re.sub(r'(?<![A-Za-z])([A-Za-z]{3})(?=\d|$)',
                  lambda m: m[1].capitalize() if m[1].upper() in AA3_TO_1 else m[1],value)

def aa3_display(value):
    reverse={v:k.capitalize() for k,v in AA3_TO_1.items()}
    if pd.isna(value): return value
    return reverse.get(str(value).upper(),residue_display(value))

def metric(n, mid, lo, hi, decimals=3):
    require(pd.notna(n) and int(n)==n and n>=0, 'Invalid evaluable count')
    if n==0:
        require(all(pd.isna(x) for x in (mid,lo,hi)), 'Zero count with geometry')
        return 'NA; n=0'
    require(all(np.isfinite(float(x)) for x in (mid,lo,hi)) and lo<=mid<=hi, 'Invalid geometry summary')
    return f'{mid:.{decimals}f} [{lo:.{decimals}f}–{hi:.{decimals}f}]; n={int(n)}'

def observed_metric(v):
    v=pd.to_numeric(v,errors='raise').dropna()
    return metric(len(v),v.median(),v.min(),v.max())

def counts(v, max_n):
    v=pd.to_numeric(v,errors='raise')
    require(v.notna().all() and v.between(0,max_n).all() and (v%1==0).all(),'Invalid count')
    return v.astype(int)

def s5(F,path):
    with pd.ExcelFile(path) as b: d=F.read_publication_sheet(b,'Site_Chain_Assign')
    a=pd.DataFrame({'Binding-site ID':d['8BPE binding site'], 'FcµR chain':d['FcµR chain (PDB author ID)'], 'Assigned Fcµ chain':d['Site-assigned IgM Cµ4 chain'], 'Marginal occupancy':d['Site marginal occupancy'], 'Minimum distance to assigned Cµ4 residues 465–468 (Å)':d['Minimum distance to assigned-chain residues 465–468 (Å)']})
    require(a['Binding-site ID'].is_unique and set(a['Binding-site ID'])==set(SITES),'Invalid sites')
    a=a.set_index('Binding-site ID').loc[SITES].reset_index()
    require(a['FcµR chain'].is_unique and a['Marginal occupancy'].between(0,1).all() and np.isclose(a['Marginal occupancy'].sum(),3.705,atol=1e-12,rtol=0),'Invalid occupancy or mapping')
    require(np.isfinite(a['Minimum distance to assigned Cµ4 residues 465–468 (Å)']).all() and (a['Minimum distance to assigned Cµ4 residues 465–468 (Å)']>=0).all(),'Invalid hub distance')
    return [('',a)], 'Site and chain IDs follow the 8BPE assignment. Distances use resolved heavy atoms of FcµR-D1 and assigned Cµ4 residues 465–468 (PDB author numbering). The occupancy sum (3.705) is a normalization denominator, not simultaneous receptor stoichiometry.'

def s6(F,path):
    with pd.ExcelFile(path) as b: d=F.read_publication_sheet(b,'Contact_Def_Summary')
    defs=['Site-assigned Cµ4 chain; all heavy atoms','Site-assigned Cµ4 chain; FcµR side-chain heavy atoms; IgM all heavy atoms','All Cµ4 chains considered; all heavy atoms','All Cµ4 chains considered; FcµR side-chain heavy atoms; IgM all heavy atoms']
    short=['Assigned: all heavy','Assigned: receptor side chain','All chains: all heavy','All chains: receptor side chain']
    require(d['Contact definition'].is_unique and set(d['Contact definition'])==set(defs),'Invalid contact definitions')
    d=d.set_index('Contact definition').loc[defs]
    fields={'Number of FcµR residues with detected contact':'Distinct receptor residues (n)','Number of contact-positive residue–site combinations':'Residue–site combinations (n)','Number of residues with detected contact at all eight sites':'Residues contacting all eight sites (n)','Number of distinct homologous residue pairs with detected contact':'Distinct homologous residue pairs (n)'}
    a=d[list(fields)].rename(columns=fields).reset_index(drop=True); a.insert(0,'Contact definition',short)
    b=d[[f'{s} (residue count)' for s in SITES]].T; b.index=SITES; b.columns=short
    for k in b: b[k]=counts(b[k],107)
    require(np.array_equal(b.sum().to_numpy(),a['Residue–site combinations (n)'].to_numpy()),'Site totals disagree')
    b=b.rename_axis('Binding-site ID').reset_index()
    def side(sheet):
        t=read(path,sheet)
        label=col(t,'FcµR residue (O60667 numbering)','FcµR residue (UniProt O60667)')
        f=col(t,'Marginal-occupancy-weighted contact frequency (fraction)','Marginal-occupancy-weighted contact frequency')
        require(label.is_unique and f.between(0,1).all(),'Invalid side-chain frequencies')
        return pd.Series(f.to_numpy(),index=label)
    x,y=side('Fig2B_Freq_Assigned_Sidechain'),side('Fig2B_Freq_AllChains_Sidechain')
    require(set(x.index)==set(y.index),'Side-chain residue sets differ')
    y=y.reindex(x.index); require((x<=y+1e-12).all(),'Side-chain scope inclusion failed')
    c=pd.DataFrame({'Assigned Cµ4: weighted frequency':x,'All Cµ4: weighted frequency':y}).rename_axis('FcµR residue').reset_index()
    return [('(A) Global contact statistics',a),('(B) Site-resolved receptor residue counts',b),('(C) Receptor side-chain-restricted weighted frequencies',c)], 'Contacts use resolved heavy atoms at ≤4.5 Å; side-chain selection restricts FcµR only. All-chain selection counts a contact if detected in any Cµ4 chain. Weighted frequencies use the occupancy sum of 3.705. Residue–site combinations are counted once per residue per site; homologous pairs are deduplicated across sites. FcµR and IgM positions follow O60667 and PDB author numbering, respectively. Zero denotes no detected contact; Gly has no side-chain heavy atoms.'

def s7(F,path):
    with pd.ExcelFile(path) as b:
        d=F.read_publication_sheet(b,'Cysteine_Contact_Summary'); e=F.read_publication_sheet(b,'Disulfide_Summary')
    ix=['UniProt position','Target region selection','Atom selection definition']
    require(len(d)==16 and not d.duplicated(ix).any(),'Invalid cysteine summary')
    d=d.set_index(ix); rows=[]
    for p in (37,49,58,104):
        r={'Cysteine':f'Cys{p}'}
        for region in ('IgM Fc','Cµ4'):
            for mode,label in [('All-heavy-atom contacts','all heavy'),('FcµR side-chain-restricted contacts','receptor side chain')]:
                g=d.loc[(p,region,mode)]; n,N,c=[int(g[k]) for k in ('Chains with detected contacts','Chains with calculable distances','Chains with complete expected receptor atom set and calculable distance')]
                require(0<=n<=N<=22 and 0<=c<=N,'Invalid cysteine counts')
                r[f'{"Fcµ" if region == "IgM Fc" else region}: {label} (chains)']=f'{n}/{N} ({c})'
                if region=='Cµ4':
                    pn,en=[int(g[k]) for k in ('PDB structures with detected contacts','PDB structures with calculable distances')]
                    require(0<=pn<=en<=7,'Invalid structure counts'); r[f'Cµ4: {label} (PDBs)']=f'{pn}/{en}'
        rows.append(r)
    p1,p2='Cys residue 1 (UniProt position)','Cys residue 2 (UniProt position)'
    require(len(e)==2 and set(zip(e[p1],e[p2]))=={(37,104),(49,58)},'Invalid disulfide pairs')
    rows2=[]
    for _,g in e.iterrows():
        n=int(g['Receptor chains with both Sγ coordinates']); N=int(g['Total modeled receptor chains'])
        require(0<=n<=N==22,'Invalid disulfide coverage')
        rows2.append({'Disulfide pair':f'Cys{int(g[p1])}–Cys{int(g[p2])}', 'Chains with both Sγ (n/N)':f'{n}/{N}', 'Evaluable PDB structures (n)':g['PDB structures with both Sγ coordinates in at least one chain'], 'Sγ–Sγ distance (Å), median [min–max]':compact_geometry(n,g['Median Sγ–Sγ distance (Å)'],g['Minimum Sγ–Sγ distance (Å)'],g['Maximum Sγ–Sγ distance (Å)'],n)})
    return [('(A) Cysteine contact characteristics',pd.DataFrame(rows)),('(B) Disulfide geometry',pd.DataFrame(rows2))], 'Positions follow UniProt O60667. Chain counts are n/N (c): contact-positive/calculable chains (complete expected FcµR atom sets among N). PDB counts are positive/evaluable structures. Contacts use resolved heavy atoms at ≤4.5 Å. Distances are median [min–max], or a single value for one observation. Missing coordinates do not establish absent contact; distances do not quantify mutation energetics.'

def s8(path):
    p=read(path,'Pairwise_RMSD')
    a=col(p,'PDB ID and IgM heavy-chain ID 1','PDB ID and IgM chain 1')
    b=col(p,'PDB ID and IgM heavy-chain ID 2','PDB ID and IgM chain 2')
    v=col(p,'Cα RMSD (Å)')
    require(not pd.DataFrame({'a':a,'b':b}).duplicated().any() and (a!=b).all(),'Invalid RMSD pairs')
    same=a.str.split(':').str[0].eq(b.str.split(':').str[0])
    rows=[]
    for label,m in [('Within PDB entry',same),('Between PDB entries',~same)]:
        values=pd.to_numeric(v[m],errors='raise').dropna()
        rows.append({'Comparison group':label,'Chain pairs (n)':len(values),
                     'Cα RMSD (Å), median [min–max]':compact_geometry(len(values),values.median(),values.min(),values.max(),len(values),show_singleton_range=True)})
    d=read(path,'Hub_Local_Summary')
    total=col(d,'Modeled IgM heavy chains (n)','Modeled FcµR chains (n)','Total modeled IgM chains')
    resolved=col(d,'IgM chains with residue coordinates (n)','Resolved chains')
    positive=col(d,'IgM chains with FcµR-D1 contact (n)','Chains with detected contacts')
    evaluable=col(d,'Contact evaluable chains')
    for series in (total,resolved,positive,evaluable):
        require(series.notna().all() and (series%1==0).all() and (series>=0).all(),'Invalid S8 counts')
    require(((positive<=evaluable)&(evaluable<=resolved)&(resolved<=total)).all(),'Invalid S8 coverage')
    j=col(d,'IgM heavy-chain–J-chain contact status','J context').astype(str).replace({'1':'Detected IgM-chain/J contact','0':'No IgM-chain/J contact detected','—':'J chain not modeled'})
    jmap={'Detected IgM-chain/J contact':'1','No IgM-chain/J contact detected':'0','J chain not modeled':'—'}
    require(j.isin(jmap).all(),'Unrecognized J-chain context')
    other=col(d,'Other IgM heavy-chain contact status').astype(str).replace({'1':'Detected','0':'Not detected'})
    require(other.isin(['Detected','Not detected','Source residue coordinates absent','Other IgM chain coordinates absent']).all(),'Unrecognized other-chain context')
    q=pd.DataFrame({'PDB ID':d['PDB ID'],
                    'Fcµ residue':col(d,'IgM amino acid (three-letter code)').astype(str).str.capitalize()+col(d,'IgM PDB author residue number').astype(int).astype(str),
                    'Fcµ–J-chain contact':j.map(jmap),'Other Fcµ-chain contact':other.map({'Detected':'1','Not detected':'0','Source residue coordinates absent':'—','Other IgM chain coordinates absent':'—'}),
                    'FcµR contacts (n/N)':[f'{int(n)}/{int(N)}' for n,N in zip(positive,evaluable)]})
    coverage_equal=bool((total.eq(resolved)&resolved.eq(evaluable)).all())
    if not coverage_equal:
        q.insert(4,'Resolved/modeled chains',[f'{int(n)}/{int(N)}' for n,N in zip(resolved,total)])
    metrics=[
      ('Backbone RMSD (Å)','Backbone RMSD (Å) n','Backbone RMSD (Å) median','Backbone RMSD (Å) min','Backbone RMSD (Å) max',3),
      ('|Δχ1| (°)','Absolute circular Chi1 difference deg n','Absolute circular Chi1 difference deg median','Absolute circular Chi1 difference deg min','Absolute circular Chi1 difference deg max',2),
      ('Min. other-chain distance (Å)','Other-chain distance: evaluable IgM chains (n)','Median minimum other-chain distance (Å)','Minimum of minimum other-chain distances (Å)','Maximum of minimum other-chain distances (Å)',3)]
    metric_counts_equal=True
    for label,n,m,l,h,dec in metrics:
        require(d[n].notna().all() and (d[n]%1==0).all() and ((d[n]>=0)&(d[n]<=total)).all(),f'Invalid metric counts: {label}')
        metric_counts_equal &= bool(d[n].eq(evaluable).all())
        q[label+', median [min–max]']=[compact_geometry(count,mid,lo,hi,N,dec,show_singleton_range=True) for (count,mid,lo,hi),N in zip(d[[n,m,l,h]].itertuples(index=False,name=None),evaluable)]
    jfields=['J-chain distance: evaluable IgM chains (n)','Median minimum J-chain distance (Å)','Minimum of minimum J-chain distances (Å)','Maximum of minimum J-chain distances (Å)']
    if set(jfields)<=set(d.columns):
        for (count,mid,lo,hi),context,N in zip(d[jfields].itertuples(index=False,name=None),j, total):
            require(0<=count<=N and int(count)==count,'Invalid J-chain distance count')
            if context=='J chain not modeled':
                require(count==0,'Unexpected J-chain distance without modeled coordinates')
            else:
                require(count==N and (hi<=4.5 if context=='Detected IgM-chain/J contact' else lo>4.5),'J-chain distance contradicts contact classification')
        q['Min. J-chain distance (Å), median [min–max]']=['—' if count==0 else compact_geometry(count,mid,lo,hi,N,show_singleton_range=True) for (count,mid,lo,hi),N in zip(d[jfields].itertuples(index=False,name=None),evaluable)]
        has_j_distance=True
    else:
        require(not set(jfields)&set(d.columns),'Incomplete J-chain distance summary')
        has_j_distance=False
    ref=col(d,'Reference PDB ID and IgM chain','Reference structure and chain').dropna().unique()
    require(len(ref)==1,'Multiple or missing reference chains')
    pdb,sep,chain=str(ref[0]).partition(':')
    require(bool(sep and pdb.strip() and chain.strip()),'Invalid reference identifier')
    note=(f'Cµ4 superposition uses shared resolved Cα positions (reference: PDB {pdb.strip()}, chain {chain.strip()}). '
          'Geometry: median [min–max]; for one observation, median = min = max. '
          'Contacts use resolved heavy atoms (≤4.5 Å); Fcµ–J-chain contacts are chain-level, other Fcµ-chain contacts are residue-level. '
          'Contact indicators: 1 = detected; 0 = not detected (no contact within the cutoff among resolved atoms); — = coordinates unavailable. '
          'Other-chain distances are untruncated and exclude self, FcµR, J chain and nonprotein atoms. '
          '|Δχ1| is the absolute circular difference from the reference. n/N = FcµR-contact-positive/evaluable Fcµ chains. ')
    if coverage_equal and metric_counts_equal:
        note+='N also equals modeled and residue-resolved chains and the evaluable counts for backbone RMSD, χ1 and other-chain distance. '
    elif coverage_equal:
        note+='N also equals modeled and residue-resolved chains. '
    else:
        note+='Resolved/modeled reports residue-coordinate coverage; N requires source and receptor heavy atoms. '
    if metric_counts_equal and not coverage_equal:
        note+='Geometry uses N observations. '
    elif not metric_counts_equal:
        note+='Geometry uses N observations unless a metric-specific n is shown. '
    if has_j_distance: note+='J-chain distances are minimum heavy-atom distances between the entire Fcµ chain and the J chain, without a cutoff. '
    note+='Assembly types: isolated Cµ4 dimer (7YTE), Fcµ–J (7YTC, 7YTD, 8BPE, 8BPF), and Fcµ–J–SC (7YSG). Modeled FcµR-D1:Fcµ–J stoichiometries: 1:1 (7YTC), 4:1 (7YTD), and 8:1 (8BPE). NA = unavailable. Chains and chain pairs are not independent biological replicates.'
    return [('(A) Global Cµ4 structural variation',pd.DataFrame(rows)),('(B) Local geometry at Cµ4 residues 465–468',q)],note

def s9(path):
    d=read(path,'Residue_Correspondence'); e=read(path,'Structural_Alignment')
    target=col(d,'Target receptor','Target'); kind=col(d,'Target structural model type','Target structure type')
    rows=[]
    for t in ('FCAMR','PIGR'):
        kinds=kind[target.eq(t)].unique(); require(len(kinds)==1,f'Inconsistent model type {t}')
        g=e[col(e,'Target receptor','Target').eq(t)]
        r={'Target receptor':{'FCAMR':'FcαµR','PIGR':'pIgR'}[t],'Model type':{'none':'No model','experimental':'Experimental','predicted':'Predicted'}[kinds[0]]}
        require(len(g)==(0 if kinds[0]=='none' else 1),'Inconsistent structural alignment coverage')
        for names,label in [(('Structurally aligned residues (n)','Aligned length'),'Aligned residues (n)'),(('Cα RMSD of aligned residues (Å)','Cα RMSD (Å)'),'Cα RMSD (Å)'),(('TM-score normalized by FcµR-D1 length','TM score FCMR normalized'),'TM-score (FcµR-normalized)'),(('TM-score normalized by target domain length','TM score target normalized'),'TM-score (target-normalized)')]:
            value=col(g,*names).iloc[0] if len(g) else None
            require(not len(g) or pd.notna(value),f'Missing alignment statistic: {label}')
            r[label]=value if len(g) else '—'
        rows.append(r)
    status=col(d,'Candidate correspondence status','Correspondence status')
    mapping={'Concordant_sequence_and_structure_candidate':'Concordant','Sequence_only_candidate':'Sequence only','Sequence_candidate_no_coordinate_match':'No structural match','Ambiguous_alignment_disagreement':'Alignment disagreement','Ambiguous_structure_only':'Structure only','Ambiguous_geometry_ge_5A':'Distance ≥5 Å','Ambiguous_low_prediction_confidence':'Low pLDDT','Unaligned':'Unaligned'}
    require(status.isin(mapping).all(),'Unknown correspondence status')
    pos=col(d,'FcµR UniProt O60667 position'); aa=col(d,'FcµR amino acid (one-letter code)','FcµR amino acid')
    require(len(d)==32 and not pd.DataFrame({'p':pos,'t':target}).duplicated().any(),'Invalid S9 row inventory')
    L=col(d,'MAFFT L-INS-i candidate target position','MAFFT L-INS-i candidate reference position')
    G=col(d,'MAFFT G-INS-i candidate target position','MAFFT G-INS-i candidate reference position')
    T=col(d,'TM-align candidate target position','Structure-alignment candidate reference position')
    consensus=col(d,'Sequence-supported target amino acid (one-letter code)','Sequence-alignment candidate amino acid (one-letter code)')
    def optional_aa(name, fallback):
        return d[name] if name in d else fallback
    la=optional_aa('LINSI candidate AA',consensus)
    ga=optional_aa('GINSI candidate AA',consensus)
    ta=optional_aa('Structure candidate AA',consensus.where(T.eq(L)&L.eq(G)))
    def label(p,a,missing):
        if pd.isna(p): return missing
        require(int(p)==p and p>0,'Invalid candidate position')
        return str(int(p)) if pd.isna(a) else str(aa3_display(a))+str(int(p))
    l_labels=[label(p,a,'Gap') for p,a in zip(L,la)]
    g_labels=[label(p,a,'Gap') for p,a in zip(G,ga)]
    tm_labels=[label(p,a,'No model' if k=='none' else 'Unaligned') for p,a,k in zip(T,ta,kind)]
    q=pd.DataFrame({'FcµR residue':aa.map(aa3_display).astype(str)+pos.astype(int).astype(str),
                    'Target receptor':target.map({'FCAMR':'FcαµR','PIGR':'pIgR'}),
                    'MAFFT L-INS-i candidate':l_labels,'MAFFT G-INS-i candidate':g_labels,'TM-align candidate':tm_labels,'Candidate status':status.map(mapping)})
    if kind.eq('predicted').any():
        pl=col(d,'Target residue pLDDT (predicted models only)','Target Cα pLDDT (predicted structures only)')
        require(pl.dropna().between(0,100).all(),'Invalid pLDDT')
        q.insert(5,'TM-align candidate pLDDT',[round(float(v),2) if pd.notna(v) else '—' for v in pl])
    note=('Positions follow reference sequences. MAFFT L-INS-i and G-INS-i candidates are reported separately, including identical candidates to document agreement. '
          'Gap = sequence-alignment gap; No model = structural model unavailable; Unaligned = no TM-align counterpart. '
          'TM-scores use the respective input Cα sequence lengths; concordance requires agreement and a TM-align pair distance <5 Å. '
          '— = not applicable or unavailable. Correspondence does not imply functional equivalence.')
    if kind.eq('predicted').any():
        note+=' Predicted pLDDT <70 is flagged; pLDDT does not apply to experimental structures.'
    if not {'LINSI candidate AA','GINSI candidate AA','Structure candidate AA'}<=set(d):
        note+=' Position-only entries are retained when target identities were not recorded in legacy source data.'
    return [('(A) Structural alignment summary',pd.DataFrame(rows)),('(B) Residue-level correspondence',q)],note

def write_table(path,number,sections,note):
    # Define only status labels actually printed, without repeating existing notes.
    labels=set()
    for _,frame in sections:
        for value in frame.to_numpy().ravel():
            if pd.isna(value):
                labels.add('NA')
            elif isinstance(value,str):
                labels.add(value.strip().split(';',1)[0].strip())
    definitions={
        'Not detected':'Not detected = no contact within the specified cutoff among resolved atoms.',
        'No model':'No model = structural model unavailable.',
        '—':'— = not applicable or unavailable.',
        'NA':'NA = unavailable.',
    }
    if number=='S8':
        definitions['—']='— = coordinates unavailable.'
    for label,definition in definitions.items():
        if label in labels and f'{label} ='.casefold() not in note.casefold():
            note=note.rstrip()+' '+definition
    wb=Workbook(); ws=wb.active; ws.title=f'Table {number}'; ws.sheet_view.showGridLines=False
    width=max(len(d.columns) for _,d in sections); ws.merge_cells(start_row=1,start_column=1,end_row=1,end_column=width)
    ws.cell(1,1,f'Table {number}. {TITLES[number]}').font=Font(name='Arial',size=11,bold=True); ws.cell(1,1).alignment=Alignment(wrap_text=True,vertical='center'); ws.row_dimensions[1].height=36
    widths=[14]*width; row=3; checks=[]
    for label,d in sections:
        d=d.copy()
        for name in d.columns:
            if name in ('FcµR residue','IgM residue','Fcµ residue','Cysteine','Disulfide pair','Sequence candidate AA'):
                d[name]=d[name].map(residue_display)
        require(d.columns.is_unique and not d.empty,f'Empty or invalid section {label}')
        if label:
            ws.merge_cells(start_row=row,start_column=1,end_row=row,end_column=width); ws.cell(row,1,label).font=Font(name='Arial',size=10,bold=True); row+=2
        for j,h in enumerate(d.columns,1):
            c=ws.cell(row,j,str(h)); c.font=Font(name='Arial',size=10,bold=True); c.alignment=Alignment(wrap_text=True,vertical='center'); c.border=Border(top=Side(style='thin'),bottom=Side(style='thin'))
            widths[j-1]=max(widths[j-1],min(32,len(str(h))+2))
        ws.row_dimensions[row].height=45; row+=1
        for vals in d.itertuples(index=False,name=None):
            for j,x in enumerate(vals,1):
                if pd.isna(x): x='NA'
                elif isinstance(x,np.generic): x=x.item()
                c=ws.cell(row,j,x); c.font=Font(name='Arial',size=10); c.alignment=Alignment(wrap_text=True,vertical='center');
                if isinstance(x,float): c.number_format='0.000' if 'frequency' not in str(d.columns[j-1]).lower() else '0.0000'
                widths[j-1]=max(widths[j-1],min(36,len(str(x))+2)); checks.append((row,j,x))
            row+=1
        for j in range(1,len(d.columns)+1): ws.cell(row-1,j).border=Border(bottom=Side(style='thin'))
        row+=1
    ws.merge_cells(start_row=row,start_column=1,end_row=row,end_column=width); c=ws.cell(row,1,'Note. '+note); c.font=Font(name='Arial',size=9,italic=True); c.alignment=Alignment(wrap_text=True,vertical='top'); ws.row_dimensions[row].height=max(45,14*len(textwrap.wrap(note,width=max(50,int(sum(widths)*0.8))))+12)
    ws.row_dimensions[row+1].height=12
    for j,w in enumerate(widths,1): ws.column_dimensions[get_column_letter(j)].width=w
    for r in range(3,row):
        if ws.row_dimensions[r].height is None:
            ws.row_dimensions[r].height=max(18,13*max([len(textwrap.wrap(str(ws.cell(r,j).value or ''),width=max(8,int(widths[j-1])-3))) for j in range(1,width+1)]))
    ws.page_setup.orientation='landscape'; ws.page_setup.fitToWidth=1; ws.page_setup.fitToHeight=0; ws.sheet_properties.pageSetUpPr.fitToPage=True
    wb.properties.title=f'Table {number}. {TITLES[number]}'; wb.properties.description=note
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        f=Path(tmp)/path.name; wb.save(f); check=load_workbook(f,data_only=True)
        require(check.sheetnames==[ws.title],'Worksheet inventory changed')
        for r,j,x in checks:
            y=check.active.cell(r,j).value
            require(np.isclose(x,y,rtol=1e-12,atol=1e-12) if isinstance(x,float) else x==y,f'Excel roundtrip mismatch {r},{j}')
        check.close(); f.replace(path)
    wb.close()

def export_submission_tables(publication_book=None):
    source = Path(publication_book) if publication_book else FIG2_SOURCE_DATA_DIR / PUBLICATION_BOOK
    results = {'S5': s5(sys.modules[__name__], source), 'S6': s6(sys.modules[__name__], source)}
    FIG2_SUPPLEMENTARY_DIR.mkdir(parents=True, exist_ok=True)
    for number, (sections, note) in results.items():
        dest = FIG2_SUPPLEMENTARY_DIR / {'S5':'Table_S5_8BPE_binding_sites_and_occupancies.xlsx','S6':'Table_S6_8BPE_contact_definition_sensitivity.xlsx'}[number]
        write_table(dest, number, sections, note)
        print(f'[OK] {dest}')

def export_source_csv(publication_book=None):
    """Serialize and verify all physical workbook cells, preserving types and coordinates."""
    import csv
    from itertools import chain, zip_longest
    from datetime import date, datetime, time, timedelta
    source=Path(publication_book) if publication_book else FIG2_SOURCE_DATA_DIR/PUBLICATION_BOOK
    dest=source.with_suffix('.csv')
    fields=('Worksheet','Excel row','Excel column','Field','Value type','Value')
    def encode(cell):
        v=cell.value
        if v is None: return 'blank',''
        if cell.data_type=='f': return 'formula',str(v)
        if cell.data_type=='e': return 'excel_error',str(v)
        if isinstance(v,bool): return 'boolean','true' if v else 'false'
        if isinstance(v,int): return 'integer',str(v)
        if isinstance(v,float): return 'float',repr(v)
        if isinstance(v,(datetime,date,time)): return type(v).__name__,v.isoformat()
        if isinstance(v,timedelta): return 'timedelta',repr(v.total_seconds())
        if isinstance(v,str): return 'text',v
        raise TypeError(f'Unsupported Excel type: {type(v).__name__}')
    def records(book):
        for ws in book.worksheets:
            rows=ws.iter_rows(); header=next(rows,None)
            require(header is not None,f'Empty worksheet {ws.title}')
            labels=[str(c.value) if c.value is not None else '' for c in header]
            for i,row in enumerate(chain((header,),rows),1):
                for j,cell in enumerate(row,1):
                    kind,value=encode(cell)
                    yield ws.title,str(i),str(j),labels[j-1],kind,value
    book=load_workbook(source,read_only=True,data_only=False)
    try:
        with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
            temp=Path(tmp)/dest.name
            with temp.open('w',encoding='utf-8-sig',newline='') as handle:
                writer=csv.writer(handle,lineterminator='\r\n'); writer.writerow(fields)
                writer.writerows(records(book))
            with temp.open('r',encoding='utf-8-sig',newline='') as handle:
                reader=csv.reader(handle); require(tuple(next(reader))==fields,'CSV header mismatch')
                for expected,actual in zip_longest(records(book),reader):
                    require(expected is not None and actual is not None and expected==tuple(actual),'CSV round-trip mismatch')
            temp.replace(dest)
    finally: book.close()
    print(f'[OK] {dest}; exact CSV round-trip verified.')
    return dest


if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel-a-workbook",type=Path)
    parser.add_argument("--panel-b-workbook",type=Path)
    parser.add_argument('--export-supplementary', action='store_true')
    parser.add_argument('--export-source-csv', action='store_true')
    parser.add_argument('--publication-workbook', type=Path)
    args=parser.parse_args()
    if args.export_supplementary or args.export_source_csv:
        if args.export_supplementary and args.export_source_csv or args.panel_a_workbook or args.panel_b_workbook:
            parser.error('Choose one export action without replot inputs.')
        if args.export_supplementary: export_submission_tables(args.publication_workbook)
        else: export_source_csv(args.publication_workbook)
        sys.exit(0)
    if args.publication_workbook: parser.error('Publication workbook requires an export action.')
    if (args.panel_a_workbook is None)!=(args.panel_b_workbook is None):
        parser.error("Specify both original Excel workbooks for Excel-based re-export.")
    if args.panel_a_workbook is None: main()
    else: replot_from_excel(args.panel_a_workbook,args.panel_b_workbook)

    export_submission_tables()
    export_source_csv()

#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Figure 3

A) FcµR-Fcµ stoichiometry heatmap
   Left, spanning both rows.

B) FcµR-J chain stoichiometry heatmap
   Top right.

C) State-dependent contact proportions
   Bottom right.

Outputs:
    Figure_3.png
    Figure_3.jpg
    Figure_3.pdf
    Figure_3a_stoichiometry.csv
    Figure_3b_J_chain.csv
    Figure_3c_state_dependence.csv
    Figure_3_stoichiometry_oligomeric_state_data.xlsx
"""

import sys
from pathlib import Path
from collections import Counter
from functools import lru_cache

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import seaborn as sns

from Bio.PDB import (
    PDBParser,
    NeighborSearch,
    is_aa,
)


# ============================================================
# 1. PROJECT CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parent.parent

sys.path.insert(0, str(ROOT))

from config import (
    OUT_DIR,
    DPI,
    MPL_RCPARAMS,
    PDB_DIR,
    PDB_INFO,
)


OUTPUT_DIR = OUT_DIR / "fig3_output"

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True,
)


# ============================================================
# 2. ORIGINAL FIGURE SETTINGS
# ============================================================

plt.rcParams.update(MPL_RCPARAMS)

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

LABEL_FONTSIZE = 9

BASE_DX = -0.12
BASE_DY = 1.06

SUBPLOT_ADJUST = dict(
    left=0.10,
    right=0.88,
    top=0.94,
    bottom=0.06,
    wspace=0.65,
    hspace=0.45,
)


# ============================================================
# 3. ANALYSIS PARAMETERS
# ============================================================

DIST_CUT = 4.5

FCMUR_START = 18
FCMUR_END = 124

J_CONTACT_THRESHOLD = 0.3

STATE_MEAN_THRESHOLD = 0.8

STOICH_PDBS = [
    "7YTC",
    "7YTD",
    "8BPE",
]

# Preserve original x-axis tick labels

STOICH_COLUMNS = [
    "1 FcμR",
    "4 FcμR",
    "8 FcμR",
]

REPR = {
    "Isolated Cµ4 dimer": "7YTE",
    "Fcµ–J": "7YTC",
    "Fcµ–J–SC": "7YSG",
}

CHAIN_REPR = {

    "7YTE": {
        "Fc": ["C", "D"],
        "Ig": ["A", "B"],
    },

    "7YTC": {
        "Fc": ["R"],
        "Ig": [
            "A", "B", "C", "D", "E",
            "F", "G", "H", "K", "L",
        ],
    },

    "7YSG": {
        "Fc": ["U", "R", "S", "V"],
        "Ig": [
            "A", "B", "C", "D", "E",
            "F", "G", "H", "K", "L",
        ],
    },
}

EXPECTED_FC_COUNTS = {
    "7YTE": 2,
    "7YTC": 1,
    "7YTD": 4,
    "7YSG": 4,
    "8BPE": 8,
}


# ============================================================
# 4. ORIGINAL RESIDUE-PAIR DISPLAY ORDER
# ============================================================

# These lists determine display order only.
# All contact proportions are calculated from PDB coordinates.

ORDER_A = [
    "Thr110-Arg467",
    "Arg45-Leu466",
    "Phe67-Glu468",
    "Thr110-Leu466",
    "Asn66-Arg514",
    "Thr60-Arg467",
    "Asn109-Asn465",
    "Thr60-Leu466",
    "Thr65-Glu468",
    "Thr57-Arg467",
    "Thr110-Asn465",
    "Lys69-Glu526",
    "Ser63-Glu468",
    "Asp111-Arg467",
    "Arg45-Glu468",
    "Gly59-Glu526",
    "Phe67-Arg467",
    "Thr65-Arg514",
    "Met108-Arg451",
    "Arg112-Ala572",
    "Arg112-Thr571",
]

ORDER_B = [
    "Met42-Tyr134",
    "Val44-Asp131",
    "Gly107-Asp131",
    "Met42-Asp131",
    "Val44-Tyr134",
]

ORDER_C = [
    "Thr60-Arg467",
    "Thr60-Leu466",
    "Asp111-Arg467",
    "Thr65-Glu468",
    "Thr110-Arg467",
    "Thr110-Leu466",
    "Thr110-Asn465",
    "Thr57-Arg467",
    "Arg45-Leu466",
    "Arg45-Glu468",
    "Phe67-Glu468",
    "Phe67-Arg467",
    "Asn109-Asn465",
    "Asn66-Arg514",
    "Ser63-Glu468",
    "Lys69-Glu526",
]


# ============================================================
# 5. PDB LOADING
# ============================================================

@lru_cache(maxsize=None)
def load_structure(pdb):

    path = PDB_DIR / f"{pdb}.pdb"

    if not path.is_file():

        raise FileNotFoundError(
            f"Missing PDB file: {path}"
        )

    parser = PDBParser(QUIET=True)

    structure = parser.get_structure(
        pdb,
        str(path),
    )

    if 0 not in structure:

        raise ValueError(
            f"No model 0 found in {pdb}"
        )

    return structure


# ============================================================
# 6. RESIDUE AND ATOM DEFINITIONS
# ============================================================

def fmt(res):

    """
    Residue label using PDB author numbering.
    """

    return (
        res.resname.capitalize()
        + str(res.id[1])
        + res.id[2].strip()
    )


def heavy(atom):

    """
    Exclude hydrogen, deuterium and tritium.
    """

    return atom.element.strip().upper() not in {
        "H",
        "D",
        "T",
    }


def sidechain(res):

    """
    FcµR-D1 side-chain heavy atoms.

    Glycine is represented by Cα.
    """

    backbone = {
        "N",
        "CA",
        "C",
        "O",
        "OXT",
    }

    if res.resname == "GLY":

        return [
            atom
            for atom in res.get_atoms()
            if heavy(atom)
            and atom.name == "CA"
        ]

    return [
        atom
        for atom in res.get_atoms()
        if heavy(atom)
        and atom.name not in backbone
    ]


# ============================================================
# 7. CHAIN VALIDATION
# ============================================================

def validate_chains(
    structure,
    fc_chains,
    target_chains,
):

    model = structure[0]

    if not fc_chains:

        raise ValueError(
            "No FcµR-D1 chains specified."
        )

    if not target_chains:

        raise ValueError(
            "No target chains specified."
        )

    if len(set(fc_chains)) != len(fc_chains):

        raise ValueError(
            "Duplicated FcµR-D1 chain identifiers."
        )

    if len(set(target_chains)) != len(target_chains):

        raise ValueError(
            "Duplicated target chain identifiers."
        )

    if set(fc_chains) & set(target_chains):

        raise ValueError(
            "Receptor and target chains overlap."
        )

    required = set(fc_chains) | set(target_chains)

    missing = required - set(model.child_dict)

    if missing:

        raise ValueError(
            f"{structure.id}: missing chains "
            f"{sorted(missing)}"
        )

    expected = EXPECTED_FC_COUNTS.get(
        structure.id
    )

    if (
        expected is not None
        and len(fc_chains) != expected
    ):

        raise ValueError(
            f"{structure.id}: expected "
            f"{expected} FcµR-D1 chains, "
            f"found {len(fc_chains)}."
        )


# ============================================================
# 8. RESIDUE-PAIR CONTACT PROPORTIONS
# ============================================================

def get_pair_proportion(
    structure,
    fc_chains,
    target_chains,
    cutoff,
):

    """
    Calculate residue-pair contact proportions.

    Receptor selection:
        FcµR-D1 residues 18–124.
        Side-chain heavy atoms.
        Glycine represented by Cα.

    Target selection:
        Resolved protein heavy atoms.

    Contact criterion:
        Minimum interatomic distance ≤ 4.5 Å.

    Counting unit:
        Each receptor chain contributes at most once
        to each residue pair.

    Denominator:
        Number of specified FcµR-D1 chains in the model.
    """

    validate_chains(
        structure,
        fc_chains,
        target_chains,
    )

    model = structure[0]

    target_atoms = []

    # --------------------------------------------------------
    # Target protein heavy atoms
    # --------------------------------------------------------

    for chain_id in target_chains:

        atoms = [
            atom
            for res in model[chain_id]
            if is_aa(res)
            for atom in res.get_atoms()
            if heavy(atom)
        ]

        if not atoms:

            raise ValueError(
                f"{structure.id}: no target heavy atoms "
                f"in chain {chain_id}."
            )

        target_atoms.extend(atoms)

    ns = NeighborSearch(target_atoms)

    total_fc = len(fc_chains)

    pair_cnt = Counter()

    # --------------------------------------------------------
    # Receptor-chain-level counting
    # --------------------------------------------------------

    for fc in fc_chains:

        seen = set()

        selected_atoms = 0

        for res in model[fc]:

            if not is_aa(res):
                continue

            if not (
                FCMUR_START
                <= res.id[1]
                <= FCMUR_END
            ):
                continue

            sc = sidechain(res)

            if not sc:
                continue

            selected_atoms += len(sc)

            fc_key = fmt(res)

            for atom in sc:

                for nb in ns.search(
                    atom.coord,
                    cutoff,
                ):

                    nb_res = nb.get_parent()

                    tgt_key = fmt(nb_res)

                    seen.add(
                        (fc_key, tgt_key)
                    )

        if selected_atoms == 0:

            raise ValueError(
                f"{structure.id}: no selected receptor "
                f"atoms in chain {fc}."
            )

        # Each residue pair is counted once per receptor chain

        pair_cnt.update(seen)

    proportions = {

        pair: count / total_fc

        for pair, count in pair_cnt.items()

    }

    # Numerical validation

    if any(
        value < 0 or value > 1
        for value in proportions.values()
    ):

        raise ValueError(
            f"Invalid contact proportion in {structure.id}"
        )

    return proportions


# ============================================================
# 9. RESIDUE-PAIR ORDER VALIDATION
# ============================================================

def restore_order(
    df,
    expected_order,
    panel_name,
):

    observed = set(df.index)

    expected = set(expected_order)

    missing = expected - observed

    additional = observed - expected

    if missing or additional:

        raise ValueError(
            f"\nUnexpected residue pairs in {panel_name}\n"
            f"Missing: {sorted(missing)}\n"
            f"Additional: {sorted(additional)}"
        )

    if df.index.duplicated().any():

        raise ValueError(
            f"Duplicated residue pairs in {panel_name}"
        )

    return df.loc[expected_order].copy()


# ============================================================
# 10. FIGURE 3A
# ============================================================

def get_stoich_data():

    data_igm = {}

    for pdb in STOICH_PDBS:

        structure = load_structure(pdb)

        info = PDB_INFO[pdb]

        data_igm[pdb] = get_pair_proportion(

            structure,

            info["Fc"],

            info["Ig"],

            DIST_CUT,

        )

    grp1 = data_igm["7YTC"]

    grp4 = data_igm["7YTD"]

    grp8 = data_igm["8BPE"]

    all_pairs = (
        set(grp1)
        | set(grp4)
        | set(grp8)
    )

    # Retain residue pairs detected in all three models

    keep = [

        p

        for p in all_pairs

        if grp1.get(p, 0) > 0

        and grp4.get(p, 0) > 0

        and grp8.get(p, 0) > 0

    ]

    if not keep:

        raise ValueError(
            "No qualifying Figure 3A residue pairs."
        )

    labels = [

        f"{p[0]}-{p[1]}"

        for p in keep

    ]

    mat = [

        [

            grp1.get(p, 0),

            grp4.get(p, 0),

            grp8.get(p, 0),

        ]

        for p in keep

    ]

    df_igm = pd.DataFrame(

        mat,

        index=labels,

        columns=STOICH_COLUMNS,

    )

    df_igm = restore_order(

        df_igm,

        ORDER_A,

        "Figure 3A",

    )

    return df_igm


# ============================================================
# 11. FIGURE 3B
# ============================================================

def get_jchain_data():

    data_j = {}

    for pdb in STOICH_PDBS:

        structure = load_structure(pdb)

        info = PDB_INFO[pdb]

        if info.get("J") is None:

            raise ValueError(
                f"No J-chain assignment for {pdb}"
            )

        data_j[pdb] = get_pair_proportion(

            structure,

            info["Fc"],

            [info["J"]],

            DIST_CUT,

        )

    j1 = data_j["7YTC"]

    j4 = data_j["7YTD"]

    j8 = data_j["8BPE"]

    j_set = (

        set(j1)

        | set(j4)

        | set(j8)

    )

    # Retain pairs with a maximum proportion > 0.3

    keep_j = [

        p

        for p in j_set

        if max(

            j1.get(p, 0),

            j4.get(p, 0),

            j8.get(p, 0),

        ) > J_CONTACT_THRESHOLD

    ]

    if not keep_j:

        raise ValueError(
            "No qualifying Figure 3B residue pairs."
        )

    j_labels = [

        f"{p[0]}-{p[1]}"

        for p in keep_j

    ]

    j_mat = [

        [

            j1.get(p, 0),

            j4.get(p, 0),

            j8.get(p, 0),

        ]

        for p in keep_j

    ]

    df_j = pd.DataFrame(

        j_mat,

        index=j_labels,

        columns=STOICH_COLUMNS,

    )

    df_j = restore_order(

        df_j,

        ORDER_B,

        "Figure 3B",

    )

    return df_j


# ============================================================
# 12. FIGURE 3C
# ============================================================

def get_state_data_high():

    state_data = {}

    for state, pdb in REPR.items():

        structure = load_structure(pdb)

        prop = get_pair_proportion(

            structure,

            CHAIN_REPR[pdb]["Fc"],

            CHAIN_REPR[pdb]["Ig"],

            DIST_CUT,

        )

        state_data[state] = prop

    all_pairs = set()

    for d in state_data.values():

        all_pairs.update(d.keys())

    pair_mean = {}

    for p in all_pairs:

        dimer_val = state_data[

            "Isolated Cµ4 dimer"

        ].get(p, 0)

        pent_val = state_data[

            "Fcµ–J"

        ].get(p, 0)

        sigm_val = state_data[

            "Fcµ–J–SC"

        ].get(p, 0)

        pair_mean[p] = (

            dimer_val

            + pent_val

            + sigm_val

        ) / 3.0

    # Strict threshold only.
    # No fallback selection.

    high_pairs = [

        p

        for p in all_pairs

        if pair_mean[p] >= STATE_MEAN_THRESHOLD

    ]

    observed = {

        f"{p[0]}-{p[1]}"

        for p in high_pairs

    }

    expected = set(ORDER_C)

    if observed != expected:

        raise ValueError(

            "\nUnexpected Figure 3C residue pairs.\n"

            f"Missing: {sorted(expected - observed)}\n"

            f"Additional: {sorted(observed - expected)}"

        )

    # Restore original display order

    order_map = {

        name: i

        for i, name in enumerate(ORDER_C)

    }

    high_pairs.sort(

        key=lambda p: order_map[

            f"{p[0]}-{p[1]}"

        ]

    )

    return state_data, high_pairs


# ============================================================
# 13. DATA VALIDATION
# ============================================================

def validate_dataframe(
    df,
    expected_rows,
    panel,
):

    if df.shape != (expected_rows, 3):

        raise ValueError(

            f"{panel}: unexpected shape {df.shape}"

        )

    values = df.to_numpy(dtype=float)

    if not np.isfinite(values).all():

        raise ValueError(

            f"{panel}: non-finite contact values."

        )

    if np.any(values < 0) or np.any(values > 1):

        raise ValueError(

            f"{panel}: contact proportions outside [0, 1]."

        )

    if df.index.duplicated().any():

        raise ValueError(

            f"{panel}: duplicate residue pairs."

        )


# ============================================================
# 14. FIGURE GENERATION
# ============================================================

def plot_figure(

    df_igm,

    df_j,

    state_data,

    high_pairs,

):

    nA = len(df_igm)

    nB = len(df_j)

    if nA > nB and nB > 0:

        height_ratios = [

            nB,

            nA - nB,

        ]

    else:

        raise ValueError(

            "Unexpected Figure 3A/B dimensions."

        )

    # --------------------------------------------------------
    # Original figure layout
    # --------------------------------------------------------

    fig = plt.figure(

        figsize=(11, 7)

    )

    fig.patch.set_facecolor("white")

    fig.subplots_adjust(

        **SUBPLOT_ADJUST

    )

    gs = fig.add_gridspec(

        2,

        2,

        width_ratios=[1, 1],

        height_ratios=height_ratios,

    )

    cmap = sns.color_palette(

        "YlGnBu",

        as_cmap=True,

    )

    # --------------------------------------------------------
    # Panel A — original appearance and labels
    # --------------------------------------------------------

    axA = fig.add_subplot(

        gs[:, 0]

    )

    sns.heatmap(

        df_igm,

        annot=False,

        cmap=cmap,

        vmin=0,

        vmax=1.0,

        linewidths=0.5,

        cbar=False,

        square=False,

        ax=axA,

    )

    axA.set_ylabel(

        "FcµR-D1–Fcµ residue pair"

    )

    # Original x-axis title retained

    axA.set_xlabel(

        "Stoichiometry of FcμR in FcμR-D1–Fcμ–J complex"

    )

    axA.tick_params(

        axis="y",

        rotation=0,

    )

    axA.yaxis.tick_right()

    axA.yaxis.set_label_position(

        "right"

    )

    # --------------------------------------------------------
    # Panel B — original appearance and labels
    # --------------------------------------------------------

    axB = fig.add_subplot(

        gs[0, 1]

    )

    sns.heatmap(

        df_j,

        annot=False,

        cmap=cmap,

        vmin=0,

        vmax=1.0,

        linewidths=0.5,

        cbar=False,

        square=False,

        ax=axB,

    )

    axB.set_ylabel(

        "FcµR-D1–J residue pair"

    )

    # Original x-axis title retained

    axB.set_xlabel(

        "Stoichiometry of FcμR in the FcµR–Fcµ–J complex"

    )

    axB.tick_params(

        axis="y",

        rotation=0,

    )

    axB.yaxis.tick_right()

    axB.yaxis.set_label_position(

        "right"

    )

    # --------------------------------------------------------
    # Panel C — original width and position
    # --------------------------------------------------------

    axC = fig.add_subplot(

        gs[1, 1]

    )

    pos = axC.get_position()

    new_width = pos.width * 1.48

    axC.set_position([

        pos.x0,

        pos.y0,

        new_width,

        pos.height,

    ])

    axC.set_clip_on(False)

    posA = axA.get_position()

    posB = axB.get_position()

    posC = axC.get_position()

    # --------------------------------------------------------
    # Panel C data
    # --------------------------------------------------------

    labelsC = [

        f"{p[0]}-{p[1]}"

        for p in high_pairs

    ]

    x = np.arange(

        len(labelsC)

    )

    w = 0.25

    dimer_vals = [

        state_data[

            "Isolated Cµ4 dimer"

        ].get(p, 0)

        for p in high_pairs

    ]

    pent_vals = [

        state_data[

            "Fcµ–J"

        ].get(p, 0)

        for p in high_pairs

    ]

    sigm_vals = [

        state_data[

            "Fcµ–J–SC"

        ].get(p, 0)

        for p in high_pairs

    ]

    # --------------------------------------------------------
    # Original bar colours
    # --------------------------------------------------------

    axC.bar(

        x - w,

        dimer_vals,

        w,

        label="Isolated Cµ4 dimer",

        color="#1f77b4",

        edgecolor="black",

    )

    axC.bar(

        x,

        pent_vals,

        w,

        label="Fcµ–J",

        color="#ff7f0e",

        edgecolor="black",

    )

    axC.bar(

        x + w,

        sigm_vals,

        w,

        label="Fcµ–J–SC",

        color="#2ca02c",

        edgecolor="black",

    )

    axC.set_xticks(x)

    axC.set_xticklabels(

        labelsC,

        rotation=45,

        ha="right",

    )

    axC.set_ylabel(

        "Contact proportion"

    )

    # --------------------------------------------------------
    # Original Panel C x-axis title position
    # --------------------------------------------------------

    x_title = (

        posC.x0

        + posC.width / 2

    )

    y_title = posC.y0 - 0.145

    fig.text(

        x_title,

        y_title,

        "FcµR-D1–Fcµ residue pair",

        ha="center",

        va="bottom",

        fontsize=LABEL_FONTSIZE,

    )

    axC.set_ylim(0, 1.3)

    axC.set_yticks([

        0,

        0.2,

        0.4,

        0.6,

        0.8,

        1.0,

    ])

    axC.tick_params(

        labelleft=True

    )

    margin = 0.05 * (

        len(labelsC) - 1

    )

    axC.set_xlim(

        -0.5 - margin,

        len(labelsC) - 0.5 + margin,

    )

    axC.legend(

        frameon=False,

        loc="upper right",

        title="IgM assembly type",

    )

    axC.tick_params(

        axis="x",

        pad=8,

    )

    for spine in axC.spines.values():

        spine.set_linewidth(0.8)

    axC.tick_params(

        width=0.8

    )

    # --------------------------------------------------------
    # Original panel labels
    # --------------------------------------------------------

    x_margin = -0.02

    y_margin = 0.02

    xA = posA.x0 + x_margin

    yA = posA.y0 + posA.height + y_margin

    xB = posB.x0 + x_margin

    yB = posB.y0 + posB.height + y_margin

    xC = posC.x0 + x_margin

    yC = posC.y0 + posC.height + y_margin

    axA.text(

        xA,

        yA,

        "A",

        transform=fig.transFigure,

        fontweight="bold",

        fontsize=LABEL_FONTSIZE,

        va="bottom",

        ha="right",

        color="black",

    )

    axB.text(

        xB,

        yB,

        "B",

        transform=fig.transFigure,

        fontweight="bold",

        fontsize=LABEL_FONTSIZE,

        va="bottom",

        ha="right",

        color="black",

    )

    axC.text(

        xC,

        yC,

        "C",

        transform=fig.transFigure,

        fontweight="bold",

        fontsize=LABEL_FONTSIZE,

        va="bottom",

        ha="right",

        color="black",

    )

    # --------------------------------------------------------
    # Original colour bar
    # --------------------------------------------------------

    cbar_ax = fig.add_axes([

        posB.x1 + 0.13,

        posB.y0,

        0.015,

        posB.height,

    ])

    norm = plt.Normalize(

        vmin=0,

        vmax=1.0,

    )

    sm = plt.cm.ScalarMappable(

        cmap=cmap,

        norm=norm,

    )

    sm.set_array([])

    cbar = fig.colorbar(

        sm,

        cax=cbar_ax,

    )

    cbar.set_label(

        "Contact proportion"

    )

    # --------------------------------------------------------
    # Save original output formats
    # --------------------------------------------------------

    base = OUTPUT_DIR / "Figure_3"

    for ext in ("png", "jpg", "pdf"):

        fig.savefig(

            f"{base}.{ext}",

            dpi=DPI,

            facecolor="white",

            bbox_inches="tight",

        )

        print(

            f"[OK] Figure saved: Figure_3.{ext}"

        )

    plt.close(fig)


# ============================================================
# 15. CSV AND EXCEL EXPORT
# ============================================================

def export_data(

    df_igm,

    df_j,

    state_data,

    high_pairs,

):

    # --------------------------------------------------------
    # Original CSV outputs
    # --------------------------------------------------------

    csv_a = (

        OUTPUT_DIR

        / "Figure_3a_stoichiometry.csv"

    )

    csv_b = (

        OUTPUT_DIR

        / "Figure_3b_J_chain.csv"

    )

    csv_c = (

        OUTPUT_DIR

        / "Figure_3c_state_dependence.csv"

    )

    df_igm.to_csv(csv_a)

    df_j.to_csv(csv_b)

    df_state = pd.DataFrame({

        "pair": [

            f"{p[0]}-{p[1]}"

            for p in high_pairs

        ],

        "Isolated Cµ4 dimer": [

            state_data[

                "Isolated Cµ4 dimer"

            ].get(p, 0)

            for p in high_pairs

        ],

        "Fcµ–J": [

            state_data[

                "Fcµ–J"

            ].get(p, 0)

            for p in high_pairs

        ],

        "Fcµ–J–SC": [

            state_data[

                "Fcµ–J–SC"

            ].get(p, 0)

            for p in high_pairs

        ],

    })

    df_state.to_csv(

        csv_c,

        index=False,

    )

    # --------------------------------------------------------
    # Original Excel workbook
    # --------------------------------------------------------

    excel_path = (

        OUTPUT_DIR

        / "Figure_3_stoichiometry_oligomeric_state_data.xlsx"

    )

    excel_a = df_igm.copy()

    excel_b = df_j.copy()

    excel_c = df_state.rename(

        columns={

            "pair": "FcµR-D1–Fcµ Residue Pair"

        }

    )

    excel_a.index.name = (

        "FcµR-D1–Fcµ Residue Pair"

    )

    excel_b.index.name = (

        "FcμR-D1–J-chain Residue Pair"

    )

    sheet_a = "A_FcµR-Fcµ_stoichiometry"

    sheet_b = "B_FcµR-J_chain"

    sheet_c = "C_state_dependence"

    with pd.ExcelWriter(

        excel_path,

        engine="openpyxl",

    ) as writer:

        excel_a.to_excel(

            writer,

            sheet_name=sheet_a,

        )

        excel_b.to_excel(

            writer,

            sheet_name=sheet_b,

        )

        excel_c.to_excel(

            writer,

            sheet_name=sheet_c,

            index=False,

        )

    # ========================================================
    # 16. EXCEL READ-BACK VALIDATION
    # ========================================================

    check_a = pd.read_excel(

        excel_path,

        sheet_name=sheet_a,

        index_col=0,

    )

    check_b = pd.read_excel(

        excel_path,

        sheet_name=sheet_b,

        index_col=0,

    )

    check_c = pd.read_excel(

        excel_path,

        sheet_name=sheet_c,

    )

    pd.testing.assert_frame_equal(

        excel_a,

        check_a,

        check_dtype=False,

        check_exact=True,

    )

    pd.testing.assert_frame_equal(

        excel_b,

        check_b,

        check_dtype=False,

        check_exact=True,

    )

    pd.testing.assert_frame_equal(

        excel_c,

        check_c,

        check_dtype=False,

        check_exact=True,

    )

    # ========================================================
    # 17. CSV READ-BACK VALIDATION
    # ========================================================

    check_csv_a = pd.read_csv(

        csv_a,

        index_col=0,

    )

    check_csv_b = pd.read_csv(

        csv_b,

        index_col=0,

    )

    check_csv_c = pd.read_csv(

        csv_c,

    )

    pd.testing.assert_frame_equal(

        df_igm,

        check_csv_a,

        check_dtype=False,

        check_exact=True,

    )

    pd.testing.assert_frame_equal(

        df_j,

        check_csv_b,

        check_dtype=False,

        check_exact=True,

    )

    pd.testing.assert_frame_equal(

        df_state,

        check_csv_c,

        check_dtype=False,

        check_exact=True,

    )

    print("\nData export completed:")

    print(f"  [OK] {csv_a.name}")

    print(f"  [OK] {csv_b.name}")

    print(f"  [OK] {csv_c.name}")

    print(f"  [OK] {excel_path.name}")

    print("\n[OK] CSV and Excel data verified.")

    return excel_path


# ============================================================
# 18. OUTPUT FILE AUDIT
# ============================================================

def audit_outputs():

    expected_files = [

        "Figure_3.png",

        "Figure_3.jpg",

        "Figure_3.pdf",

        "Figure_3a_stoichiometry.csv",

        "Figure_3b_J_chain.csv",

        "Figure_3c_state_dependence.csv",

        "Figure_3_stoichiometry_oligomeric_state_data.xlsx",

    ]

    print("\n" + "=" * 65)

    print("FIGURE 3 OUTPUT AUDIT")

    print("=" * 65)

    for filename in expected_files:

        path = OUTPUT_DIR / filename

        if not path.is_file():

            raise FileNotFoundError(

                f"Missing output: {path}"

            )

        size = path.stat().st_size

        if size == 0:

            raise IOError(

                f"Empty output file: {path}"

            )

        print(

            f"[OK] {filename} "

            f"({size:,} bytes)"

        )

    print("=" * 65)

    print(

        "SUCCESS: All 7 expected output files "

        "were generated."

    )


# ============================================================
# 19. MAIN
# ============================================================

def main():

    print("\n" + "=" * 65)

    print("FIGURE 3 ANALYSIS")

    print("=" * 65)

    print(f"PDB directory : {PDB_DIR}")

    print(f"Output folder : {OUTPUT_DIR}")

    # --------------------------------------------------------
    # Calculate contact proportions
    # --------------------------------------------------------

    state_data, high_pairs = get_state_data_high()

    df_igm = get_stoich_data()

    df_j = get_jchain_data()

    # --------------------------------------------------------
    # Validate Panel A and Panel B
    # --------------------------------------------------------

    validate_dataframe(

        df_igm,

        21,

        "Figure 3A",

    )

    validate_dataframe(

        df_j,

        5,

        "Figure 3B",

    )

    # --------------------------------------------------------
    # Validate Panel C
    # --------------------------------------------------------

    df_c = pd.DataFrame(

        {

            state: [

                state_data[state].get(p, 0)

                for p in high_pairs

            ]

            for state in REPR

        },

        index=[

            f"{p[0]}-{p[1]}"

            for p in high_pairs

        ],

    )

    validate_dataframe(

        df_c,

        16,

        "Figure 3C",

    )

    # Verify panel-specific filtering criteria

    if not (df_igm > 0).all().all():

        raise ValueError(

            "Figure 3A filtering criterion failed."

        )

    if not (

        df_j.max(axis=1)

        > J_CONTACT_THRESHOLD

    ).all():

        raise ValueError(

            "Figure 3B filtering criterion failed."

        )

    if not (

        df_c.mean(axis=1)

        >= STATE_MEAN_THRESHOLD

    ).all():

        raise ValueError(

            "Figure 3C filtering criterion failed."

        )

    # --------------------------------------------------------
    # Terminal summary
    # --------------------------------------------------------

    total_values = (

        df_igm.size

        + df_j.size

        + df_c.size

    )

    print("\nContact analysis:")

    print(

        f"  [OK] Figure 3A: "

        f"{len(df_igm)} residue pairs"

    )

    print(

        f"  [OK] Figure 3B: "

        f"{len(df_j)} residue pairs"

    )

    print(

        f"  [OK] Figure 3C: "

        f"{len(df_c)} residue pairs"

    )

    print(

        f"  [OK] Total contact proportions: "

        f"{total_values}"

    )

    print(

        "  [OK] Original residue-pair order retained"

    )

    print(

        "  [OK] Original stoichiometry labels retained"

    )

    # --------------------------------------------------------
    # Plot
    # --------------------------------------------------------

    plot_figure(

        df_igm,

        df_j,

        state_data,

        high_pairs,

    )

    # --------------------------------------------------------
    # Export
    # --------------------------------------------------------

    excel_path = export_data(

        df_igm,

        df_j,

        state_data,

        high_pairs,

    )

    # --------------------------------------------------------
    # Final audit
    # --------------------------------------------------------

    audit_outputs()

    print(

        f"\nCombined Excel workbook saved to:\n"

        f"{excel_path}"

    )

    print(

        f"\nOutput directory:\n"

        f"{OUTPUT_DIR}"

    )


# ============================================================
# 20. RUN
# ============================================================

if __name__ == "__main__":

    main()
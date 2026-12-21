#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Table S2. Markov state model parameters and kinetic diagnostics

Input:
    dtraj_k150.npy
    system_labels.npy

Output:
    output/tables/TableS2_MSM_validation.xlsx
"""

import argparse
import sys
import io
import zipfile

from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import connected_components

from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, Border, Side


# ============================================================
# 1. Project configuration
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

sys.path.insert(0, str(ROOT))

from config import OUT_DIR


TAU = 10

NAMES = [
    "WT",
    "D111A",
    "T110A/D111A",
    "T60A/S63A",
]

A = "dtraj_k150.npy"
B = "system_labels.npy"


# ============================================================
# 2. Load original discrete trajectories
# ============================================================

def load(base):

    if base.is_dir():

        for sub in (

            "MSM_final/archive/complete/data",
            "MSM/archive/complete/data",
            "zenodo_upload/MSM",
            "MSM",
            "MSM_final",
            "data",
            "",

        ):

            d = base / sub

            for p in (d / "msm" / A, d / A):

                for q in (

                    d / "tica" / B,
                    p.parent / B,
                    d.parent / "tica" / B,

                ):

                    if p.is_file() and q.is_file():

                        print(p, q, sep="\n")

                        return [

                            np.load(
                                f,
                                allow_pickle=False,
                            )

                            for f in (p, q)

                        ]

        # Optional ZIP fallback

        for sub in ("", "scripts", "data"):

            z = base / sub / "zenodo_upload.zip"

            if z.is_file():

                return load(z)

        raise FileNotFoundError(

            f"Missing {A} or {B} under {base}"

        )

    # Read arrays directly from ZIP archive

    with zipfile.ZipFile(base) as z:

        def read(name):

            data = {

                z.read(f)

                for f in z.infolist()

                if Path(f.filename).name == name

                and "__MACOSX" not in f.filename

            }

            if len(data) != 1:

                raise ValueError(

                    f"Missing or conflicting copies of {name}"

                )

            return np.load(

                io.BytesIO(data.pop()),

                allow_pickle=False,

            )

        return read(A), read(B)


# ============================================================
# 3. System-specific MSM analysis
# ============================================================

def analyse(name, trajectory):

    # Identify sampled microstates

    ids, x = np.unique(

        trajectory,

        return_inverse=True,

    )

    x = x.ravel().astype(np.int64)

    n = len(ids)

    if len(x) <= 5 * TAU or n < 6:

        raise ValueError(

            f"{name}: insufficient data"

        )

    # --------------------------------------------------------
    # Sliding-window transition counts
    # --------------------------------------------------------

    def count(k):

        return np.bincount(

            x[:-k] * n + x[k:],

            minlength=n * n,

        ).reshape(n, n)

    c = count(TAU)

    w = c.sum(axis=1)

    if np.any(w == 0):

        raise ValueError(

            f"{name}: undefined transition rows"

        )

    # --------------------------------------------------------
    # Empirical transition probability matrix
    # --------------------------------------------------------

    p = c / w[:, None]

    # --------------------------------------------------------
    # Strongly connected components
    # --------------------------------------------------------

    s, labels = connected_components(

        c,

        directed=True,

        connection="strong",

    )

    largest = int(

        np.bincount(labels).max()

    )

    # --------------------------------------------------------
    # Chapman–Kolmogorov discrepancies
    # --------------------------------------------------------

    ck = []

    for m in (2, 3, 5):

        # Directly observed transition counts

        d = count(m * TAU)

        # Predicted counts at the corresponding horizon

        pred = (

            d.sum(axis=1)[:, None]

            * np.linalg.matrix_power(p, m)

        )

        # Origin-count-weighted total variation distance

        ck.append(

            float(

                np.abs(d - pred).sum()

                / (2 * d.sum())

            )

        )

    # --------------------------------------------------------
    # Eigenvalue decomposition
    # --------------------------------------------------------

    e = np.linalg.eigvals(p)

    # Rank by decreasing modulus

    e = e[np.argsort(-np.abs(e))]

    # Validate leading unit eigenvalue

    if (

        not np.isclose(e[0], 1)

        or np.abs(e[1]) >= 1 - 1e-10

    ):

        raise ValueError(

            f"{name}: nonunique or unresolved unit mode"

        )

    # Check the five leading nontrivial modes

    if (

        np.max(np.abs(e[1:6].imag)) > 1e-9

        or np.any(e[1:6].real <= 0)

    ):

        raise ValueError(

            f"{name}: check complex or nonpositive modes"

        )

    # --------------------------------------------------------
    # Implied timescales
    # --------------------------------------------------------

    r = e.real

    times = -TAU / np.log(r[1:6])

    # --------------------------------------------------------
    # Eigenvalue modulus gap
    # --------------------------------------------------------

    # The leading unit eigenvalue is included in the ranking.

    gap = float(

        abs(e[4]) - abs(e[5])

    )

    # --------------------------------------------------------
    # Terminal audit
    # --------------------------------------------------------

    print("\n" + "-" * 60)

    print(name)

    print("-" * 60)

    print(f"Discrete records      : {len(x):,}")

    print(f"Transition pairs      : {c.sum():,}")

    print(f"Sampled microstates   : {n}")

    print(f"SCCs                  : {s}")

    print(

        f"Largest SCC           : "

        f"{largest} ({100 * largest / n:.2f}%)"

    )

    for mult, value in zip((2, 3, 5), ck):

        print(

            f"CK ({mult}τ)               : "

            f"{value:.6f}"

        )

    for i, value in enumerate(times, start=1):

        print(

            f"ITS{i}                  : "

            f"{value:.6f} steps"

        )

    print(f"Eigenvalue gap        : {gap:.8f}")

    # Return unrounded numerical values

    values = [

        TAU,

        n,

        f"{largest} ({100 * largest / n:.2f})",

        *ck,

        *times.tolist(),

        gap,

    ]

    return values, int(c.sum())


# ============================================================
# 4. Main analysis
# ============================================================

def main(base):

    print("\n" + "=" * 65)

    print("TABLE S2 — MSM ANALYSIS")

    print("=" * 65)

    print(f"Project directory: {ROOT}")

    # Load original data

    x, y = load(base)

    # --------------------------------------------------------
    # Validate microstate indices and system boundaries
    # --------------------------------------------------------

    if (

        x.ndim != 1

        or x.shape != y.shape

        or x.dtype.kind not in "iu"

        or not np.array_equal(

            np.unique(x),

            np.arange(150),

        )

        or not np.array_equal(

            np.unique(y),

            np.arange(4),

        )

        or np.count_nonzero(

            y[1:] != y[:-1]

        ) != 3

    ):

        raise ValueError(

            "Check microstate IDs, system labels "

            "and trajectory boundaries."

        )

    values = []

    total = 0

    # --------------------------------------------------------
    # Analyse each system independently
    # --------------------------------------------------------

    for sid, name in enumerate(NAMES):

        col, pairs = analyse(

            name,

            x[y == sid],

        )

        values.append(col)

        total += pairs

    # --------------------------------------------------------
    # Verify exclusion of cross-system transitions
    # --------------------------------------------------------

    if total != len(x) - len(NAMES) * TAU:

        raise ValueError(

            "Transition count mismatch"

        )

    print("\n" + "=" * 65)

    print("TRANSITION COUNT AUDIT")

    print("=" * 65)

    print(f"Total discrete records : {len(x):,}")

    print(f"Within-system pairs    : {total:,}")

    print(

        f"Excluded boundary pairs: "

        f"{len(x) - TAU - total:,}"

    )

    # ========================================================
    # 5. Publication table
    # ========================================================

    wb = Workbook()

    ws = wb.active

    ws.title = "Table S2"

    ws.sheet_view.showGridLines = False

    # --------------------------------------------------------
    # Table title
    # --------------------------------------------------------

    ws.append([

        "Table S2. Markov state model parameters "

        "and kinetic diagnostics"

    ])

    ws.merge_cells("A1:E1")

    # --------------------------------------------------------
    # Column headers
    # --------------------------------------------------------

    ws.append([

        "Parameter",

        *NAMES,

    ])

    # --------------------------------------------------------
    # Parameter labels
    # --------------------------------------------------------

    labels = [

        "Lag time (discrete steps)",

        "Sampled microstates",

        "Largest SCC, n (%)",

        "CK (2τ)",

        "CK (3τ)",

        "CK (5τ)",

        "ITS₁ (discrete steps)",

        "ITS₂ (discrete steps)",

        "ITS₃ (discrete steps)",

        "ITS₄ (discrete steps)",

        "ITS₅ (discrete steps)",

        "Eigenvalue modulus gap (|λ₅| − |λ₆|)",

    ]

    # --------------------------------------------------------
    # Populate numerical results
    # --------------------------------------------------------

    for label, row in zip(

        labels,

        zip(*values, strict=True),

        strict=True,

    ):

        ws.append([

            label,

            *row,

        ])

    # --------------------------------------------------------
    # Table note
    # --------------------------------------------------------

    note = (

        "Note. ITS, implied timescale. "

        "CK, Chapman–Kolmogorov. "

        "SCC, strongly connected component. "

        "Percentages indicate the fraction of sampled "

        "microstates in the largest SCC. "

        "τ denotes the lag time. "

        "CK discrepancies are total variation distances "

        "between observed and predicted transition "

        "probabilities from the same trajectory, weighted "

        "by the number of observed transitions from each "

        "origin state at each horizon. "

        "ITS estimates may reflect transient decay in "

        "reducible networks. "

        "Eigenvalues were ranked by decreasing modulus, "

        "including the unit eigenvalue."

    )

    ws.append([note])

    ws.merge_cells("A15:E15")

    # ========================================================
    # 6. Publication formatting
    # ========================================================

    # Column widths

    for col in "ABCDE":

        ws.column_dimensions[col].width = (

            40 if col == "A" else 18

        )

    # Fonts, alignment and borders

    for i, row in enumerate(ws, 1):

        ws.row_dimensions[i].height = (

            125 if i == 15 else 25

        )

        for c in row:

            c.font = Font(

                name="Arial",

                size=10,

                bold=i <= 2,

            )

            c.alignment = Alignment(

                horizontal=(

                    "left"

                    if c.column == 1

                    else "right"

                ),

                vertical="center",

                wrap_text=True,

            )

            # Three-line table

            if i == 2:

                c.border = Border(

                    top=Side(style="medium"),

                    bottom=Side(style="thin"),

                )

            if i == 14:

                c.border = Border(

                    bottom=Side(style="medium")

                )

            # ------------------------------------------------
            # Numerical precision
            # ------------------------------------------------

            if c.column > 1:

                # Lag time and microstates: integers

                if i in (3, 4):

                    c.number_format = "0"

                # CK discrepancies: three decimal places

                elif 6 <= i <= 8:

                    c.number_format = "0.000"

                # ITS values: two decimal places

                elif 9 <= i <= 13:

                    c.number_format = "0.00"

                # Eigenvalue gap: three decimal places

                elif i == 14:

                    c.number_format = "0.000"

    # --------------------------------------------------------
    # Print layout
    # --------------------------------------------------------

    ws.print_area = "A1:E15"

    ws.sheet_properties.pageSetUpPr.fitToPage = True

    ws.page_setup.fitToWidth = 1

    ws.page_setup.fitToHeight = 1

    ws.page_setup.orientation = "portrait"

    ws.page_setup.paperSize = ws.PAPERSIZE_A4

    # ========================================================
    # 7. Save Excel workbook
    # ========================================================

    out = (

        Path(OUT_DIR)

        / "tables"

        / "TableS2_MSM_validation.xlsx"

    )

    out.parent.mkdir(

        parents=True,

        exist_ok=True,

    )

    wb.save(out)

    wb.close()

    print("\n" + "=" * 65)

    print("TABLE S2 OUTPUT")

    print("=" * 65)

    print("[OK] Four simulation systems")

    print("[OK] Twelve parameters")

    print("[OK] Twenty recalculated ITS values")

    print("[OK] Twelve recalculated CK discrepancies")

    print("[OK] Four recalculated eigenvalue gaps")

    print(f"\nExcel workbook saved to:\n{out}")


# ============================================================
# 8. Run
# ============================================================

if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument(

        "--data",

        type=Path,

        default=ROOT,

        help="MSM data directory or Zenodo ZIP archive",

    )

    args = parser.parse_args()

    main(

        args.data.expanduser().resolve()

    )
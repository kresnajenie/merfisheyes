"""Rules every script that prepares data shares, so they cannot drift apart:
which features are not genes, and which columns of a table are molecules.

Used by scripts/prepare.py (and the prepare_* scripts it runs), the server
worker (worker/entrypoint.py) and the legacy processors.
"""
from __future__ import annotations

import os
import re

# Workers for a long step on a computer others may share: half the idle cores, worked out
# when each stage starts (the load changes over hours), at least MIN_WORKERS and at most
# MAX_WORKERS. 16 built Sam's set 4 27% faster than 8 on a busy 64-core server (520 s → 378 s,
# 2026-12-05); 4 keeps one busy moment from slowing a job for hours (Sam PVT3_7 MapMyCells
# ran on 5 for hours after the server freed up, 2026-12-08)
# What an output folder holds beside its dataset and is never part of it (docs/specs/store-layout.md
# §"Beside the store"): dot-folders (MERFISHEYES's own .merfisheyes/ — the job and the store while it
# is written — and macOS droppings), __MACOSX, and a raw run's work folder, <name>.work. The viewer,
# an upload and a dropped folder skip them; lib/utils/not-dataset.ts says the same.
WORK_SUFFIX = ".work"
REPORT_SUFFIX = ".report"  # a raw run's conversion report, <name>.report/ beside the store (raw_merfish_report)


def not_dataset(name: str) -> bool:
    """True for a file or folder name that is never part of a dataset."""
    return (name.startswith(".") or name == "__MACOSX" or name.endswith(WORK_SUFFIX)
            or name.endswith(REPORT_SUFFIX))


MIN_WORKERS = 4
MAX_WORKERS = 16


def idle_workers(cores: int | None = None, load: float | None = None) -> int:
    cores = cores if cores is not None else (os.cpu_count() or 1)
    if load is None:
        load = os.getloadavg()[0] if hasattr(os, "getloadavg") else 0.0
    return max(min(MIN_WORKERS, cores), min(MAX_WORKERS, int((cores - load) // 2)))


def resolve_workers(workers) -> int:
    """A number the person gave stays; "auto" (or None) is the rule above, as loaded now."""
    if workers is None or str(workers).strip().lower() == "auto":
        return idle_workers()
    return max(1, int(workers))


def workers_arg(value: str):
    """argparse type for --workers: a number, or "auto"."""
    if value.strip().lower() == "auto":
        return "auto"
    try:
        n = int(value)
    except ValueError:
        raise __import__("argparse").ArgumentTypeError(f"{value!r}: a number of workers, or auto")
    if n < 1:
        raise __import__("argparse").ArgumentTypeError("workers: at least 1")
    return n

# Control probes / unassigned codewords are not genes. Mirrors
# lib/utils/gene-filters.ts shouldFilterGene() — the two lists must stay equal.
_GENE_FILTER_PATTERNS = [
    re.compile(p, re.IGNORECASE)
    for p in (
        r"negative[\s_-]*control",
        r"neg[\s_-]*ctrl",
        r"unassigned",
        r"deprecated",
        r"codeword",
        r"blank",
        r"negcontrol",
    )
]


def should_filter_gene(gene: str) -> bool:
    g = str(gene)
    return any(p.search(g) for p in _GENE_FILTER_PATTERNS)


# The names a molecule table's columns may have, each list tried in order and
# without regard to case: a platform's own (Xenium, MERSCOPE) and a lab's own
# (Gene, X, Y, Z). worker/entrypoint.py and lib/ingest/molecule-columns.ts
# recognise the same names — tests keep the three equal.
MOLECULE_COLUMN_NAMES = {
    "gene": ["gene", "feature_name", "feature", "target", "gene_name", "target_name", "genes", "gene_names"],
    "x": ["x", "x_location", "global_x", "x_um", "x_global", "x_position"],
    "y": ["y", "y_location", "global_y", "y_um", "y_global", "y_position"],
    "z": ["z", "z_location", "global_z", "z_um", "z_global", "z_position"],
}

# Cell values that mean "assigned to no cell", by platform: MERSCOPE -1,
# Xenium "UNASSIGNED", CosMx 0 (its cells count from 1); and blanks. So any
# number <= 0 is unassigned, as are these words; any other string (a Xenium
# cell id such as "aaabbbcc-1") is a cell. lib/config/moleculeColumnMappings.ts
# (isUnassignedCellId) applies the same rule in the browser.
UNASSIGNED_TOKENS = {"unassigned", "none", "nan", "na", "null", ""}


def unassigned_mask(cell_ids):
    """True where a molecule is assigned to no cell (see UNASSIGNED_TOKENS)."""
    import numpy as np
    import pandas as pd

    arr = np.asarray(cell_ids)
    if np.issubdtype(arr.dtype, np.floating):
        return np.isnan(arr) | (arr <= 0)
    if np.issubdtype(arr.dtype, np.integer):
        return arr <= 0
    # Strings (Xenium's ids, blanks, "UNASSIGNED"), all at once: a table
    # holds hundreds of millions of them
    s = pd.Series(arr, dtype=object)
    text = s.astype(str).str.strip().str.lower()
    number = pd.to_numeric(text, errors="coerce")
    return (s.isna() | text.isin(UNASSIGNED_TOKENS) | (number <= 0)).to_numpy(dtype=bool)


def match_molecule_columns(columns) -> dict | None:
    """gene / x / y (and z when there is one) among `columns`, by name in any
    case; None without a gene, an x and a y column."""
    by_name: dict[str, str] = {}
    for column in columns:
        by_name.setdefault(str(column).strip().lower(), column)

    found = {}
    for role, names in MOLECULE_COLUMN_NAMES.items():
        match = next((by_name[n] for n in names if n in by_name), None)
        if match is not None:
            found[role] = match

    return found if {"gene", "x", "y"} <= found.keys() else None


# Where a table without obsm['spatial'] keeps its cells' coordinates: obs
# columns, each list tried in order — the same as process_spatial_data.py's
# fallback and the browser's H5adAdapter.
OBS_COORDINATE_COLUMNS = {
    "x": ["center_x", "centerX", "centerx", "x", "X", "x_centroid", "centroid_x", "x_location", "center_X", "spatial_x", "spatial_X"],
    "y": ["center_y", "centerY", "centery", "y", "Y", "y_centroid", "centroid_y", "y_location", "center_Y", "spatial_y", "spatial_Y"],
    "z": ["center_z", "centerZ", "centerz", "z", "Z", "z_centroid", "centroid_z", "z_location", "center_Z", "spatial_z", "spatial_Z"],
}


def obs_coordinate_columns(columns) -> list[str] | None:
    """[x, y] or [x, y, z] among an obs frame's columns; None without x and y."""
    names = set(columns)
    found = [next((c for c in OBS_COORDINATE_COLUMNS[a] if c in names), None) for a in ("x", "y", "z")]
    if found[0] is None or found[1] is None:
        return None
    return found[:2] + ([found[2]] if found[2] else [])

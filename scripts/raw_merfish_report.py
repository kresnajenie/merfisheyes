#!/usr/bin/env python3
"""The conversion report of a raw MERFISH run (RAW-MERFISH step 5h): what was converted, with
which answers and thresholds, and how well its parts line up — molecules with their cells'
masks, cells with their outlines, fields with their neighbours, every image round with the
cells — so a person can verify a conversion without redoing it.

Written at the end of every raw conversion (prepare.py) and on demand for an output converted
before:

    python raw_merfish_report.py OUT [--fields 8]

into OUT/<name>.report/ (never part of the dataset: meyes_common.REPORT_SUFFIX):

    report.json        everything measured, per set, per round and per sampled field
    report.html        the same, readable: a verdict, warnings, tables and field maps
    image_fields.json  every field's image placement measures (raw_merfish_images writes it)

and summarised in the store's root attribute `meyes_report` (verdict, warnings, a few numbers
a set) and in stats.json (`report`). Reported, never corrected: nothing is moved by it.

What it reads, and when it can:
  the store (always)      cells, outlines, the conversion record, the images' placement
  the work folder         the decoder's own report (stage fit, segmentation match, fields short)
                          and the baseline spot files: molecules against their fields' masks and
                          neighbouring fields' masks against each other, on a sample of fields.
                          Gone (deleted after a conversion): those parts say so.
"""
from __future__ import annotations

import argparse
import base64
import html
import io
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))   # its neighbours, also under python -I

import meyes_common  # noqa: E402

VERSION = 1
REPORT_KEY = "meyes_report"          # the store's root attribute: the summary
REPORT_JSON = "report.json"
REPORT_HTML = "report.html"
SAMPLE_FIELDS = 8                    # fields a set measured from molecules and masks (the person chose "sampled")
SAMPLE_MOLECULES = 1_000_000         # molecules read a sampled field, at most
MIN_CELL_MOLECULES = 20              # a cell's z offset is measured from at least this many molecules
SEAM_MATCH_UM = 6.0                  # the same cell in two fields' masks: centroids at most this far apart
SEAM_EDGE_UM = 1.0                   # cells this close to the overlap's edge are left out (cut by it)

# When a set is flagged. Settled on real runs (Sonia 08_03 / 09_07, Sam, Mahsa) before they are
# fixed: what each catches is in RAW-MERFISH.md 5h.
WARN = {
    "outline_offset_median_um": 2.0,     # cell position to its outline's centroid, median over cells
    "inside_outline_min": 0.90,          # share of cells inside their own outline
    "field_shift_p90_um": 2.0,           # a field's cells all shifted from their outlines (90th pct of fields)
    "near_cells_min": 0.50,              # share of a field's molecules in or within 2.5 µm of a cell
    "z_offset_um": 1.0,                  # molecules' depth to their cell's mask, median over cells
    "seam_median_um": 2.0,               # the same cell seen by two neighbouring fields
    "stage_error_median_um": 1.0,        # the stage error left after the frame fit (fields layout)
    "blank_share_max": 0.10,             # blank codewords among a set's counted molecules
    "image_off_um": 2.0,                 # an image field this far from its cells counts as off …
    "image_off_share_max": 0.10,         # … and a round with more than this share of them is flagged
    "image_uncorrected_share_max": 0.50, # a round whose own measure moved fewer than half its fields
    "image_round_offset_spread_um": 2.0, # a borrowed round's offset to its donor, too uncertain
}


WARN_MEANS = {
    "outline_offset_median_um": "a set is flagged when its cells sit further than this from their outlines' centres (median)",
    "inside_outline_min": "… or fewer than this share of its cells lie inside their own outline",
    "field_shift_p90_um": "… or one field in ten has all its cells shifted further than this from their outlines",
    "near_cells_min": "… or fewer than this share of its sampled molecules lie in or within 2.5 µm of a cell",
    "z_offset_um": "… or its molecules sit deeper or shallower than their cells' masks by more than this",
    "seam_median_um": "… or neighbouring fields see the same cell further apart than this (median)",
    "stage_error_median_um": "… or the stage error left after the frame fit exceeds this (median)",
    "blank_share_max": "… or blank codewords are more than this share of its counted molecules",
    "image_off_um": "an image field further than this from its cells, on the written image, counts as off",
    "image_off_share_max": "a round is flagged when more than this share of its measurable fields are off",
    "image_uncorrected_share_max": "… or when its own measure moved fewer than this share of its fields",
    "image_round_offset_spread_um": "a borrowed round is flagged when its offset to its donor is this uncertain",
}


# ── small helpers ───────────────────────────────────────────────────────

def _q(a, qs=(50, 90, 99), digits=2) -> dict:
    a = np.asarray(a, float)
    a = a[np.isfinite(a)]
    if not len(a):
        return {}
    out = {f"p{q}" if q != 50 else "median": round(float(np.percentile(a, q)), digits) for q in qs}
    out["max"] = round(float(a.max()), digits)
    out["n"] = int(len(a))
    return out


def _r(v, d=3):
    return None if v is None or (isinstance(v, float) and not math.isfinite(v)) else round(float(v), d)


def locate(out: Path) -> Path:
    """The store of an output folder: the one mapping.json names, else its only .zarr."""
    out = Path(out)
    if out.suffix == ".zarr":
        return out
    m = out / "mapping.json"
    if m.is_file():
        cells = json.loads(m.read_text()).get("cells")
        if cells and (out / cells).is_dir():
            return out / cells
    stores = [p for p in out.glob("*.zarr") if p.is_dir()]
    if len(stores) != 1:
        raise SystemExit(f"{out}: no single store to report on ({len(stores)} .zarr folders)")
    return stores[0]


def report_dir(store: Path) -> Path:
    return store.parent / f"{store.stem}{meyes_common.REPORT_SUFFIX}"


def _attrs(path: Path) -> dict:
    p = path / "zarr.json"
    return json.loads(p.read_text()).get("attributes", {}) if p.is_file() else {}


# ── what was converted ──────────────────────────────────────────────────

def conversion(store: Path, out: Path) -> dict:
    rec = _attrs(store).get("meyes_conversion") or {}
    stats = {}
    if (out / "stats.json").is_file():
        stats = json.loads((out / "stats.json").read_text())
    work = Path(rec["work"]) if rec.get("work") else None
    keep = ("layout", "run", "final_spots", "library", "sets", "left_out", "fields_skipped", "flagged",
            "score", "masks", "images", "locations", "min_molecules", "cluster", "keep_z", "mapmycells",
            "not_done", "pipeline", "converted_at")
    return {
        "record": {k: rec[k] for k in keep if k in rec},
        "work": str(work) if work else None,
        "work_present": bool(work and work.is_dir()),
        "totals": {k: stats[k] for k in ("cells", "genes", "molecules", "molecule_genes", "dims", "images", "de_stats")
                   if k in stats},
        "packages": stats.get("packages", {}),
    }


def thresholds() -> dict:
    """The thresholds this conversion used, by stage, with what each decides."""
    import raw_merfish as rm
    import raw_merfish_images as rmi

    out = {
        "molecules": {
            "assign_um": (rm.ASSIGN_UM, "a molecule in or within this of a cell's voxels counts for the cell"),
        },
        "images": {
            "match_peak": (rmi.MATCH, "a mosaic whose whole-set correlation with the cells is below this is not the set's: left out"),
            "reliable_peak": (rmi.RELIABLE, "a field whose image correlates with its cells at least this well is moved by its own measure"),
            "min_reliable_fields": (rmi.MIN_RELIABLE, "fewer reliable fields: the set is placed by the whole-set fit alone"),
            "reach_um": (rmi.REACH_UM, "the largest shift looked for, per field"),
            "search_grid_um": (rmi.SEARCH_UM, "the whole-set fit's grid"),
            "scales": ([round(float(rmi.SCALES.min()), 3), round(float(rmi.SCALES.max()), 3)], "the whole-set fit's scale range, around the mosaic's own"),
            "passes": (rmi.PASSES, "measure-and-fit passes, at most"),
        },
        "report_warnings": {k: (v, WARN_MEANS.get(k, "")) for k, v in WARN.items()},
    }
    try:
        import raw_merfish_final as rmf

        out["final_spots"] = {
            "pixel_fit_um": (rmf.FIT_UM, "the decoder's pixels must map to its µm within this (a scale, no rotation)"),
            "masks_ok": (rmf.MASKS_OK, "a segmentation is the molecules' when this share of them lie near their own label"),
            "masks_close": (rmf.MASKS_CLOSE, "another segmentation within this share of the best: the person chooses"),
        }
    except Exception:  # noqa: BLE001
        pass
    try:
        import raw_merfish_fields as rf

        out["fields"] = {
            "merge_um": (rf.MERGE_UM, "same-gene candidates closer than this are one molecule"),
            "search_um": (rf.SEARCH_UM, "the largest stage error looked for between neighbouring fields"),
            "pairs": (rf.PAIRS, "neighbour pairs fitted for orientation and camera"),
            "sharp": (rf.SHARP, "a pair lines up when its peak is this many times the next tallest"),
            "blanks_ok": (rf.BLANKS_OK, "the suggested score cutoff keeps at most this share of blanks"),
        }
    except Exception:  # noqa: BLE001
        pass
    return {stage: {k: {"value": v, "means": m} for k, (v, m) in d.items()} for stage, d in out.items()}


def decoder_facts(rec: dict, work: Path | None) -> dict:
    """Per set, what the layout's own build recorded (kept in the work folder): the stage fit and
    fields skipped (fields), the pixel fit, segmentation match and fields short (final spots)."""
    if not work or not work.is_dir():
        return {}
    out = {}
    fin = work / "final_report.json"
    fld = work / "fields_report.json"
    if fin.is_file():
        rep = json.loads(fin.read_text())
        for sid, v in rep.get("sets", {}).items():
            m = v.get("masks") or {}
            out[sid] = {
                "fields": v.get("fields"), "groups": len(v.get("groups") or []) or None,
                "molecules": v.get("molecules"), "cells": v.get("cells"),
                "in_cells": _r(v.get("in_cells")), "um_per_px": v.get("px"), "z_step_um": v.get("z_step"),
                "fields_short": len(v.get("fields_short") or []) if isinstance(v.get("fields_short"), (list, dict)) else v.get("fields_short"),
                "files_unread": len(v.get("files_unread") or []) if isinstance(v.get("files_unread"), (list, dict)) else v.get("files_unread"),
                "masks": {"kind": m.get("kind"), "near": _r(m.get("near")), "others": {k: _r(x) for k, x in (m.get("others") or {}).items()},
                          "fields_with_mask": len(m.get("masks") or {})} if m else None,
                "seconds": v.get("seconds"),
            }
        for sid, why in (rep.get("left_out") or {}).items():
            out.setdefault(sid, {})["left_out"] = why
    if fld.is_file():
        rep = json.loads(fld.read_text())
        for sid, v in rep.get("sets", {}).items():
            out[sid] = {
                "fields": v.get("fields"), "positions": v.get("positions"),
                "orientation": v.get("orientation"), "um_per_px": _r(v.get("um_per_px"), 5), "scale": _r(v.get("scale"), 5),
                "angle_deg": _r(math.degrees(v["angle_rad"]), 3) if v.get("angle_rad") is not None else None,
                "pairs": v.get("pairs"), "trusted_pairs": v.get("trusted_pairs"), "pairs_lined_up": _r(v.get("pairs_lined_up")),
                "stage_error_um": v.get("stage_error_um"), "settled_by_run": v.get("settled_by_run"),
                "score_cutoff": v.get("score") if v.get("score") is not None else v.get("cut"),
                "candidates_over_cut": v.get("candidates_over_cut"), "molecules_after_merge": v.get("molecules_after_merge"),
                "molecules_kept": v.get("molecules_kept"), "cells_in_masks": v.get("cells_in_masks"),
                "fields_skipped": sorted(v.get("fields_skipped") or {}), "masks_skipped": len(v.get("masks_skipped") or {}),
                "seconds": v.get("seconds"),
            }
        for sid, why in (rep.get("left_out") or {}).items():
            out.setdefault(sid, {})["left_out"] = why
    return out


# ── cells and outlines (the store) ──────────────────────────────────────

def read_cells(store: Path):
    import anndata as ad
    import zarr

    g = zarr.open_group(str(store / "tables" / "table"), mode="r")
    obs = ad.io.read_elem(g["obs"])
    xy = np.asarray(g["obsm"]["spatial"][:], np.float64)[:, :2]
    return obs, xy


def outlines(store: Path, obs, xy) -> tuple[dict, dict]:
    """Every cell's position against its outline's centroid: per set the offsets and the share
    inside, and per field the median offset (a whole field shifted is drift, scatter is shape)."""
    import geopandas as gpd
    import shapely

    # one GeoParquet an element (tiled since RFC 4: <element>/spatial/shapes.parquet, one row group a
    # tile; WKB or GeoArrow geometry — geopandas reads both)
    shapes = sorted((store / "shapes").rglob("shapes.parquet"), key=lambda p: len(p.parts)) if (store / "shapes").is_dir() else []
    if not shapes:
        return {}, {}
    gdf = gpd.read_parquet(shapes[0])
    if "cell_id" in gdf.columns:
        names = gdf["cell_id"].astype(str).to_numpy()
    else:
        names = gdf.index.astype(str).to_numpy()
    geoms = gdf.geometry.to_numpy()
    pos = {c: i for i, c in enumerate(obs.index.astype(str))}
    idx = np.array([pos.get(n, -1) for n in names])
    ok = idx >= 0
    geoms, idx = geoms[ok], idx[ok]
    cent = np.c_[shapely.get_x(shapely.centroid(geoms)), shapely.get_y(shapely.centroid(geoms))]
    p = xy[idx]
    d = p - cent
    inside = shapely.contains_xy(geoms, p[:, 0], p[:, 1])
    sec = obs["section"].astype(str).to_numpy()[idx]
    fld = obs["field"].astype(str).to_numpy()[idx]
    per_set, per_field = {}, {}
    for sid in np.unique(sec):
        m = sec == sid
        fshift = []
        for f in np.unique(fld[m]):
            k = m & (fld == f)
            if k.sum() < 10:
                continue
            v = np.median(d[k], 0)
            per_field[f] = {"shift_um": [_r(v[0], 2), _r(v[1], 2)], "cells": int(k.sum())}
            fshift.append(float(np.hypot(*v)))
        n_cells = int((obs["section"].astype(str) == sid).sum())
        per_set[sid] = {
            "cells_with_outline": int(m.sum()), "cells_without": n_cells - int(m.sum()),
            "offset_um": _q(np.hypot(*d[m].T)), "inside_outline": _r(inside[m].mean()),
            "field_shift_um": _q(fshift, (50, 90)),
        }
    return per_set, per_field


def counts(obs) -> dict:
    out = {}
    sec = obs["section"].astype(str)
    for sid in sorted(sec.unique(), key=lambda s: (len(s), s)):
        o = obs[sec == sid]
        mol = int(o["n_molecules"].sum()) if "n_molecules" in o else None
        bl = int(o["n_blank"].sum()) if "n_blank" in o else None
        out[sid] = {
            "cells": int(len(o)), "fields": int(o["field"].nunique()) if "field" in o else None,
            "molecules_in_cells": mol, "blank_share": _r(bl / (mol + bl)) if mol is not None and bl is not None and mol + bl else None,
            "molecules_per_cell": _q(o["n_molecules"], (50, 90)) if "n_molecules" in o else {},
        }
    return out


# ── molecules, masks and seams (the work folder, sampled fields) ────────

def baseline_run(rec: dict, work: Path | None):
    """The run in the baseline shape the store was written from: the work folder (fields, final
    spots), else the run itself (baseline)."""
    import raw_merfish as rm

    for root in ([work] if work and work.is_dir() else []) + ([Path(rec["run"])] if rec.get("layout") == "baseline" and rec.get("run") else []):
        try:
            return rm.detect(root)
        except Exception:  # noqa: BLE001
            continue
    return None


def mask_of(run, s, i: int, work: Path | None, final_masks: dict) -> Path | None:
    import raw_merfish as rm

    name = s.fovs[i]
    if final_masks:
        m = (final_masks.get(s.id) or {}).get(name.split("--", 1)[-1])
        return Path(m) if m and Path(m).is_file() else None
    return rm.mask_file(run, name)


def field_spans(s):
    """A function giving the rows of a field in a set's spot file — when its molecules are stored
    field by field (checked on a sample of rows): two binary searches of single-row reads — or
    None when they are not."""
    import raw_merfish as rm

    xf, n = s.xf(), s.n
    if n == 0:
        return None

    def field_at(r):
        return int(xf.rows(int(r), 1)[0, rm.XF_FIELD])
    probe = np.unique(np.linspace(0, n - 1, 65).astype(np.int64))
    if np.any(np.diff([field_at(r) for r in probe]) < 0):
        return None

    def first_at_least(v):
        lo, hi = 0, n
        while lo < hi:
            mid = (lo + hi) // 2
            if field_at(mid) < v:
                lo = mid + 1
            else:
                hi = mid
        return lo

    def span(i):
        a, b = first_at_least(i), first_at_least(i + 1)
        return (a, b) if b > a else None
    return span


def _read_sample(s, a: int, b: int, cap: int) -> np.ndarray:
    xf = s.xf()
    n = b - a
    if n <= cap:
        return np.asarray(xf.rows(a, n), np.float64)
    blocks = 16
    size = cap // blocks
    starts = np.linspace(a, b - size, blocks).astype(np.int64)
    return np.concatenate([np.asarray(xf.rows(int(st), size), np.float64) for st in starts])


def molecules_vs_mask(s, i: int, rows: np.ndarray, mask: Path) -> dict:
    """A field's molecules against its mask: the share inside a cell's voxels (3-D), inside its
    footprint (2-D, any plane), in or within ASSIGN_UM of one (the rule the counts use); and how
    deep the molecules sit against their cell's mask (µm, + = below the mask's centroid)."""
    import raw_merfish as rm
    from scipy import ndimage

    segm, resc = rm.read_mask(mask)
    zxy = rows[:, :3] * s.pix
    step = np.asarray(s.pix, float) * resc
    corner = np.array([0.0, s.pos_px[i][0], s.pos_px[i][1]]) * np.asarray(s.pix, float)
    idx = np.round((zxy - corner) / step).astype(np.int64)
    ok = np.all((idx >= 0) & (idx < np.array(segm.shape)), axis=1)
    lab3 = np.zeros(len(zxy), np.int64)
    lab3[ok] = segm[tuple(idx[ok].T)]
    proj = segm.max(axis=0)
    ok2 = np.all((idx[:, 1:] >= 0) & (idx[:, 1:] < np.array(segm.shape[1:])), axis=1)
    lab2 = np.zeros(len(zxy), np.int64)
    lab2[ok2] = proj[idx[ok2, 1], idx[ok2, 2]]
    near = rm.CellProximity(segm, resc, s.pos_px[i], s.pix).assigned(zxy)
    labels = np.unique(lab2[lab2 > 0])
    dz = []
    if len(labels):
        cz = np.array(ndimage.center_of_mass(segm > 0, segm, labels))[:, 0] * step[0]
        n = np.bincount(lab2, minlength=int(labels.max()) + 1)
        zs = np.bincount(lab2, zxy[:, 0], minlength=int(labels.max()) + 1)
        has = n[labels] >= MIN_CELL_MOLECULES
        dz = zs[labels[has]] / n[labels[has]] - cz[has]
    return {"molecules": int(len(zxy)), "inside_3d": _r((lab3 > 0).mean()), "inside_2d": _r((lab2 > 0).mean()),
            "near_cells": _r(near.mean()), "cells": int(len(dz)),
            "z_offset_um": _r(np.median(dz), 2) if len(dz) else None, "planes": int(segm.shape[0])}


def mask_centroids(s, i: int, mask: Path):
    """A field's whole cells (not cut by the mask's edge): their 2-D centroids in the set's µm."""
    import raw_merfish as rm
    from scipy import ndimage

    segm, resc = rm.read_mask(mask)
    labels = np.arange(1, int(segm.max()) + 1)
    if not len(labels):
        return np.zeros((0, 2))
    c = np.array(ndimage.center_of_mass(segm > 0, segm, labels))
    edge = np.unique(np.concatenate([segm[:, 0, :].ravel(), segm[:, -1, :].ravel(),
                                     segm[:, :, 0].ravel(), segm[:, :, -1].ravel()]))
    whole = ~np.isin(labels, edge) & np.isfinite(c).all(1)
    return (c[whole][:, 1:] * resc[1:] + s.pos_px[i]) * s.xy_um


def seam(s, i: int, j: int, a_xy: np.ndarray, b_xy: np.ndarray) -> dict | None:
    """Two neighbouring fields' masks in their overlap: the same cell seen by each, how far apart
    (µm, field j minus field i). A field placed wrong shows as a common offset."""
    from scipy.spatial import cKDTree

    size = s.fov_size[1:3] * s.xy_um
    lo = np.maximum(s.pos_px[i], s.pos_px[j]) * s.xy_um + SEAM_EDGE_UM
    hi = np.minimum(s.pos_px[i] * s.xy_um + size, s.pos_px[j] * s.xy_um + size) - SEAM_EDGE_UM
    if np.any(hi <= lo):
        return None
    A = a_xy[((a_xy > lo) & (a_xy < hi)).all(1)]
    B = b_xy[((b_xy > lo) & (b_xy < hi)).all(1)]
    if len(A) < 3 or len(B) < 3:
        return {"matched": 0}
    d, k = cKDTree(B).query(A, distance_upper_bound=SEAM_MATCH_UM)
    hit = np.isfinite(d)
    if hit.sum() < 3:
        return {"matched": int(hit.sum())}
    dd = B[k[hit]] - A[hit]
    return {"matched": int(hit.sum()), "dx_um": _r(np.median(dd[:, 0]), 2), "dy_um": _r(np.median(dd[:, 1]), 2),
            "offset_um": _r(np.hypot(*np.median(dd, 0)), 2)}


def neighbours(s, i: int) -> list[int]:
    """The fields right of and below field `i` (one stage step away), when there are."""
    from scipy.spatial import cKDTree

    pos = np.asarray(s.pos_px, float)
    if len(pos) < 2:
        return []
    d, _ = cKDTree(pos).query(pos, k=2, p=np.inf)
    step = float(np.median(d[:, 1]))
    out = []
    for off in (np.array([step, 0.0]), np.array([0.0, step])):
        err = np.abs(pos - pos[i] - off).max(1)
        j = int(np.argmin(err))
        if err[j] < 0.25 * step and j != i:
            out.append(j)
    return out


def sampled(rec: dict, work: Path | None, obs, n_fields: int, log) -> tuple[dict, dict]:
    """Per set, on `n_fields` tissue-rich fields: molecules against their masks, and each sampled
    field's neighbours' masks against its own (seams). Needs the baseline spot files and masks."""
    run = baseline_run(rec, work)
    if run is None:
        return {}, {"why": "the work folder is gone (or the run cannot be read): molecules and seams were not measured"}
    final_masks = {}
    if work and (work / "final_report.json").is_file():
        rep = json.loads((work / "final_report.json").read_text())
        final_masks = {sid: (v.get("masks") or {}).get("masks") or {} for sid, v in rep.get("sets", {}).items()}
    cells_per_field = obs["field"].astype(str).value_counts().to_dict() if "field" in obs else {}
    want = set(rec.get("sets") or []) or None
    per_set, notes = {}, {}
    for s in run.sets:
        if want and s.id not in want:
            continue
        t0 = time.time()
        have = [i for i in range(len(s.fovs)) if cells_per_field.get(s.fovs[i], 0) > 0]
        masks = {i: mask_of(run, s, i, work, final_masks) for i in have}
        have = [i for i in have if masks[i] is not None]
        if not have:
            per_set[s.id] = {"why": "no field of this set has a mask"}
            continue
        counts_ = np.array([cells_per_field.get(s.fovs[i], 0) for i in have])
        rich = [i for i, c in zip(have, counts_) if c >= np.median(counts_)]
        pick = sorted({rich[int(k)] for k in np.linspace(0, len(rich) - 1, min(n_fields, len(rich)))})
        fields, seams, cache = [], [], {}

        def centroids(k):
            if k not in cache:
                m = masks.get(k) or mask_of(run, s, k, work, final_masks)
                cache[k] = mask_centroids(s, k, m) if m is not None else None
            return cache[k]
        spans = field_spans(s)
        ordered = spans is not None
        for i in pick:
            rec_f = {"field": s.fovs[i], "cells": int(cells_per_field.get(s.fovs[i], 0))}
            span = spans(i) if spans else None
            if span:
                rows = _read_sample(s, span[0], span[1], SAMPLE_MOLECULES)
                rec_f.update(molecules_vs_mask(s, i, rows, masks[i]))
                rec_f["molecules_in_field"] = int(span[1] - span[0])
            for j in neighbours(s, i):
                a, b = centroids(i), centroids(j)
                if a is None or b is None:
                    continue
                sm = seam(s, i, j, a, b)
                if sm:
                    seams.append({"fields": [s.fovs[i], s.fovs[j]], **sm})
            fields.append(rec_f)
        mol = [f for f in fields if f.get("near_cells") is not None]
        meas = [x for x in seams if x.get("offset_um") is not None]
        per_set[s.id] = {
            "fields_sampled": [f["field"] for f in fields],
            "near_cells": _r(np.median([f["near_cells"] for f in mol])) if mol else None,
            "inside_2d": _r(np.median([f["inside_2d"] for f in mol])) if mol else None,
            "inside_3d": _r(np.median([f["inside_3d"] for f in mol])) if mol else None,
            "z_offset_um": _r(np.median([f["z_offset_um"] for f in mol if f["z_offset_um"] is not None]), 2)
            if any(f["z_offset_um"] is not None for f in mol) else None,
            "seam_pairs": len(meas), "seam_um": _q([x["offset_um"] for x in meas], (50, 90)),
            "fields": fields, "seams": seams,
            **({} if ordered else {"molecules_why": "the spot file is not stored field by field: molecules not measured"}),
            "seconds": round(time.time() - t0, 1),
        }
        log(f"report: set {s.id}: {len(fields)} fields sampled, {len(meas)} seams, {time.time() - t0:.0f} s")
    return per_set, notes


# ── images (the store's placement record, and every field's measures) ──

def images(store: Path) -> tuple[list, dict]:
    import raw_merfish_images as rmi

    rows, fields = [], {}
    img_dir = store / "images"
    if not img_dir.is_dir():
        return rows, fields
    for el in sorted(p for p in img_dir.iterdir() if (p / "zarr.json").is_file()):
        placed = _attrs(el).get(rmi.PLACEMENT_KEY)
        if isinstance(placed, str):
            placed = json.loads(placed)
        # A conversion writes a list of rows. A merge of converted stores writes
        # {"merge": [{"section": "<source>-s<set>-<name>", …}, …], "from": {source: [rows]}}:
        # each source's rows, named by the merged section their set became; a set not merged is dropped.
        if isinstance(placed, list):
            for r in placed:
                if isinstance(r, dict) and "folder" in r:
                    rows.append({"element": el.name, **r})
        elif isinstance(placed, dict):
            sections = [m["section"] for m in placed.get("merge") or [] if isinstance(m, dict) and m.get("section")]
            for src, lst in (placed.get("from") or {}).items():
                for r in lst if isinstance(lst, list) else []:
                    if not (isinstance(r, dict) and "folder" in r):
                        continue
                    stem = f"{src}-s{r.get('set')}"
                    name = next((s for s in sections if s == stem or s.startswith(stem + "-")), None)
                    if name is not None or not sections:
                        rows.append({"element": el.name, **r, "set": name or stem})
    f = report_dir(store) / rmi.IMAGE_FIELDS
    if f.is_file():
        for r in json.loads(f.read_text()).get("sets", []):
            fields[(r["folder"], str(r["set"]))] = r
    return rows, fields


def image_rounds(rows: list, fields: dict) -> list[dict]:
    """Per round (mosaic folder) and set: how it was placed, and — from every field's measure on
    the written image — how far its fields sit from their cells."""
    import raw_merfish_images as rmi

    out = []
    for r in rows:
        sid = str(r.get("set"))
        how = "left out" if r.get("skipped") else "borrowed" if r.get("placed_as") else "own"
        e = {"round": r["folder"], "set": sid, "placed": how, "channel": r.get("channel_used"),
             "global_peak": r.get("global_peak"), "fields": r.get("fields"), "measured": r.get("measured"),
             "reliable": r.get("reliable"), "shift_before_um": r.get("shift_before_um"),
             "shift_after_um": r.get("shift_after_um"), "rotation_deg": r.get("rotation_deg"),
             "placed_as": r.get("placed_as"), "round_offset_um": r.get("round_offset_um"),
             "round_offset_spread_um": r.get("round_offset_spread_um"), "round_offset_fields": r.get("round_offset_fields"),
             "why": r.get("skipped") or r.get("warning")}
        f = fields.get((r["folder"], sid))
        if f:
            after = [v for v in f["after"] if v is not None and v[2] >= rmi.RELIABLE]
            before = [v for v in f["before"] if v is not None]
            dist = [math.hypot(v[0], v[1]) for v in after]
            e.update({
                "fields_corrected": int(sum(f["corrected"])),
                "fields_uncorrected": int(len(before) - sum(f["corrected"])),
                "after_measurable": len(after),
                "after_um": _q(dist, (50, 90)),
                "off_2um": int(sum(d > 2 for d in dist)), "off_5um": int(sum(d > 5 for d in dist)),
            })
        out.append(e)
    return out


# ── warnings and the verdict ────────────────────────────────────────────

def warnings(sets: dict, rounds: list[dict]) -> list[dict]:
    W, out = WARN, []

    def add(sid, what, value, limit, text):
        out.append({"set": sid, "measure": what, "value": value, "limit": limit, "text": text})

    for sid, s in sets.items():
        o, smp, dec, c = s.get("outlines") or {}, s.get("sampled") or {}, s.get("decoder") or {}, s.get("counts") or {}
        if (v := (o.get("offset_um") or {}).get("median")) is not None and v > W["outline_offset_median_um"]:
            add(sid, "outline_offset_um", v, W["outline_offset_median_um"], f"cells sit a median {v} µm from their outlines' centres")
        if (v := o.get("inside_outline")) is not None and v < W["inside_outline_min"]:
            add(sid, "inside_outline", v, W["inside_outline_min"], f"only {v:.0%} of cells lie inside their own outline")
        if (v := (o.get("field_shift_um") or {}).get("p90")) is not None and v > W["field_shift_p90_um"]:
            add(sid, "field_shift_um", v, W["field_shift_p90_um"], f"one field in ten has its cells shifted ≥ {v} µm from their outlines")
        if (v := smp.get("near_cells")) is not None and v < W["near_cells_min"]:
            add(sid, "near_cells", v, W["near_cells_min"], f"only {v:.0%} of sampled fields' molecules lie in or near a cell")
        if (v := smp.get("z_offset_um")) is not None and abs(v) > W["z_offset_um"]:
            add(sid, "z_offset_um", v, W["z_offset_um"], f"molecules sit {abs(v)} µm {'below' if v > 0 else 'above'} their cells' masks (median)")
        if (v := (smp.get("seam_um") or {}).get("median")) is not None and v > W["seam_median_um"]:
            add(sid, "seam_um", v, W["seam_median_um"], f"neighbouring fields see the same cell {v} µm apart (median of {smp.get('seam_pairs')} pairs)")
        se = dec.get("stage_error_um")
        if se and se[0] is not None and se[0] > W["stage_error_median_um"]:
            add(sid, "stage_error_um", se[0], W["stage_error_median_um"], f"the stage error left after the frame fit is {se[0]} µm (median)")
        if (v := c.get("blank_share")) is not None and v > W["blank_share_max"]:
            add(sid, "blank_share", v, W["blank_share_max"], f"blank codewords are {v:.1%} of the counted molecules")
        if dec.get("left_out"):
            add(sid, "left_out", None, None, f"left out: {dec['left_out']}")
        if dec.get("fields_skipped"):
            add(sid, "fields_skipped", len(dec["fields_skipped"]), 0, f"{len(dec['fields_skipped'])} field(s) skipped (unreadable)")
        if dec.get("fields_short"):
            add(sid, "fields_short", dec["fields_short"], 0, f"{dec['fields_short']} field(s) lack a gene group's file")
    for r in rounds:
        sid, name = r["set"], r["round"]
        if r["placed"] == "left out":
            add(sid, "image_left_out", None, None, f"{name}: left out — {r.get('why')}")
            continue
        if r["placed"] == "borrowed":
            if r.get("round_offset_um") is None:
                add(sid, "image_borrowed_uncorrected", None, None, f"{name}: placed as {r.get('placed_as')}, its own offset not measured")
            elif (v := r.get("round_offset_spread_um")) is not None and v > W["image_round_offset_spread_um"]:
                add(sid, "image_round_offset_spread_um", v, W["image_round_offset_spread_um"],
                    f"{name}: its offset to {r.get('placed_as')} is uncertain (±{v} µm)")
            continue
        meas = r.get("measured") or 0
        if meas and r.get("fields_corrected") is not None:
            share = 1 - r["fields_corrected"] / meas
            if share > W["image_uncorrected_share_max"]:
                add(sid, "image_uncorrected_share", _r(share, 2), W["image_uncorrected_share_max"],
                    f"{name}: {r['fields_uncorrected']} of {meas} fields kept the mosaic's own placement (their image did not match their cells)")
        n = r.get("after_measurable") or 0
        if n and r.get("off_2um") is not None and r["off_2um"] / n > W["image_off_share_max"]:
            add(sid, "image_off_share", _r(r["off_2um"] / n, 2), W["image_off_share_max"],
                f"{name}: {r['off_2um']} of {n} measurable fields sit > {W['image_off_um']} µm from their cells ({r['off_5um']} > 5 µm)")
    return out


# ── building and writing ────────────────────────────────────────────────

def build(out: Path, *, n_fields: int = SAMPLE_FIELDS, log=print, cells=None) -> dict:
    out = Path(out)
    store = locate(out)
    t0 = time.time()
    conv = conversion(store, out if out.suffix != ".zarr" else store.parent)
    rec = conv["record"]
    work = Path(conv["work"]) if conv["work"] else None
    obs, xy = cells or read_cells(store)
    cnt = counts(obs)
    o_set, o_field = outlines(store, obs, xy)
    dec = decoder_facts(rec, work)
    smp, smp_notes = sampled(rec, work, obs, n_fields, log)
    img_rows, img_fields = images(store)
    rounds = image_rounds(img_rows, img_fields)
    sets = {}
    for sid in sorted(set(cnt) | set(dec), key=lambda s: (len(s), s)):
        sets[sid] = {"counts": cnt.get(sid), "decoder": dec.get(sid), "outlines": o_set.get(sid),
                     "sampled": smp.get(sid)}
    warns = warnings(sets, rounds)
    return {
        "version": VERSION, "store": store.name, "written_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "verdict": "check" if warns else "ok", "warnings": warns,
        "conversion": conv, "thresholds": thresholds(), "sets": sets,
        "fields": {"outline_shift": o_field},
        "images": {"rounds": rounds, "fields": [{"round": k[0], "set": k[1], **v} for k, v in img_fields.items()]},
        "not_measured": [x for x in [smp_notes.get("why"),
                                     None if img_fields or not img_rows else "every field's image measures (converted before the report)"] if x],
        "seconds": round(time.time() - t0, 1),
    }


def summary(rep: dict) -> dict:
    """The store's attribute: small, read with its metadata."""
    sets = {}
    for sid, s in rep["sets"].items():
        o, smp = s.get("outlines") or {}, s.get("sampled") or {}
        sets[sid] = {k: v for k, v in {
            "cells": (s.get("counts") or {}).get("cells"),
            "outline_offset_um": (o.get("offset_um") or {}).get("median"), "inside_outline": o.get("inside_outline"),
            "near_cells": smp.get("near_cells"), "z_offset_um": smp.get("z_offset_um"),
            "seam_um": (smp.get("seam_um") or {}).get("median"),
            "stage_error_um": ((s.get("decoder") or {}).get("stage_error_um") or [None])[0],
        }.items() if v is not None}
    rounds = [{k: r[k] for k in ("round", "set", "placed") if k in r} | {k: r[k] for k in ("reliable", "measured", "off_2um", "after_measurable", "round_offset_um")
                                                                         if r.get(k) is not None} for r in rep["images"]["rounds"]]
    return {"version": rep["version"], "verdict": rep["verdict"], "written_at": rep["written_at"],
            "file": f"{report_dir(Path(rep['store'])).name}/{REPORT_HTML}",   # from the output folder
            "warnings": [w["text"] if w["set"] is None else f"set {w['set']}: {w['text']}" for w in rep["warnings"]],
            "sets": sets, "images": rounds}


def write(out: Path, *, n_fields: int = SAMPLE_FIELDS, log=print) -> dict:
    """Build the report of an output folder (or store) and write it: <name>.report/, the store's
    attribute and stats.json. Returns the report."""
    import zarr

    out = Path(out)
    store = locate(out)
    cells = read_cells(store)
    rep = build(out, n_fields=n_fields, log=log, cells=cells)
    d = report_dir(store)
    d.mkdir(exist_ok=True)
    (d / REPORT_JSON).write_text(json.dumps(rep, indent=1, default=str) + "\n")
    (d / REPORT_HTML).write_text(render_html(rep, store, cells))
    root = zarr.open_group(str(store), mode="r+")
    root.attrs[REPORT_KEY] = summary(rep)
    zarr.consolidate_metadata(str(store))
    stats = store.parent / "stats.json"
    if stats.is_file():
        st = json.loads(stats.read_text())
        st["report"] = {"verdict": rep["verdict"], "warnings": len(rep["warnings"]),
                        "file": f"{d.name}/{REPORT_HTML}"}
        stats.write_text(json.dumps(st, indent=2) + "\n")
    log(f"report: {rep['verdict']} — {len(rep['warnings'])} warning(s); {d.name}/{REPORT_HTML} ({rep['seconds']:.0f} s)")
    for w in rep["warnings"]:
        log(f"WARN report: set {w['set']}: {w['text']}")
    return rep


# ── the page ────────────────────────────────────────────────────────────

CSS = """body{font:14px/1.45 system-ui,-apple-system,Segoe UI,sans-serif;margin:24px auto;max-width:1180px;color:#1d2430;padding:0 16px}
h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;margin:28px 0 8px;border-bottom:1px solid #d9dee6;padding-bottom:4px}
h3{font-size:15px;margin:18px 0 6px}.muted{color:#5c6678}table{border-collapse:collapse;margin:6px 0 12px;font-size:13px}
th,td{border:1px solid #d9dee6;padding:3px 8px;text-align:right;vertical-align:top}th{background:#f3f5f8;text-align:center}
td.l,th.l{text-align:left}td.l:nth-child(-n+2){white-space:nowrap}.badge{display:inline-block;padding:2px 10px;border-radius:12px;font-weight:600;color:#fff}
.ok{background:#1f8a4c}.check{background:#c0661a}td.warn{background:#fde9d6}ul.w li{margin:2px 0}
details{margin:6px 0}summary{cursor:pointer;color:#2459a8}img{max-width:100%}code{background:#f3f5f8;padding:0 3px}"""


def _cell(v, warn=False) -> str:
    text = False
    if v is None:
        s = "–"
    elif isinstance(v, bool):
        s = "yes" if v else "no"
    elif isinstance(v, float):
        s = f"{v:.3g}" if abs(v) < 1000 else f"{v:,.0f}"
    elif isinstance(v, int):
        s = f"{v:,}"
    elif isinstance(v, (list, tuple)):
        s = ", ".join("–" if x is None else str(x) for x in v)
    elif isinstance(v, dict):
        s = ", ".join(f"{k} {x}" for k, x in v.items())
    else:
        s, text = str(v), not str(v).endswith("%")
    if isinstance(v, (list, tuple, dict)) and any(isinstance(x, str) for x in (v.values() if isinstance(v, dict) else v)):
        text = True
    cls = " ".join(c for c, on in (("warn", warn), ("l", text)) if on)
    return f'<td{f" class={chr(34)}{cls}{chr(34)}" if cls else ""}>{html.escape(s)}</td>'


def _table(head: list[str], rows: list[list], left: int = 1, warn: set | None = None) -> str:
    h = "".join(f'<th{" class=l" if k < left else ""}>{html.escape(x)}</th>' for k, x in enumerate(head))
    body = []
    for r_i, r in enumerate(rows):
        cells = []
        for k, v in enumerate(r):
            c = _cell(v, bool(warn and (r_i, k) in warn))
            cells.append(c.replace("<td", '<td class="l"', 1) if k < left and " class=" not in c else c)
        body.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><tr>{h}</tr>{''.join(body)}</table>"


def _pct(v):
    return None if v is None else f"{v:.1%}"


def _maps(rep: dict, cells) -> str:
    """Per set: each field at its cells' position, coloured by its outline shift and by its worst
    image round on the written image (µm)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:  # noqa: BLE001
        return "<p class=muted>(no maps: matplotlib is missing)</p>"
    obs, xy = cells
    fld = obs["field"].astype(str).to_numpy()
    sec = obs["section"].astype(str).to_numpy()
    shift = rep["fields"]["outline_shift"]
    img_worst: dict[str, float] = {}
    for f in rep["images"]["fields"]:
        for name, a in zip(f["fields"], f["after"]):
            if a is not None and a[2] >= 0.3:
                img_worst[name] = max(img_worst.get(name, 0.0), math.hypot(a[0], a[1]))
    parts = []
    for sid in rep["sets"]:
        m = sec == sid
        if not m.any():
            continue
        names = np.unique(fld[m])
        pos = np.array([np.median(xy[m & (fld == f)], 0) for f in names])
        panels = [("cells to outlines, per field (µm)", [math.hypot(*(shift.get(f) or {}).get("shift_um", [np.nan, np.nan]))
                                                          if (shift.get(f) or {}).get("shift_um") else np.nan for f in names], 2.0)]
        if img_worst:
            panels.append(("worst image round, per field (µm)", [img_worst.get(f, np.nan) for f in names], 5.0))
        fig, axes = plt.subplots(1, len(panels), figsize=(5.2 * len(panels), 4.6), squeeze=False)
        for ax, (title, vals, vmax) in zip(axes[0], panels):
            vals = np.asarray(vals, float)
            ok = np.isfinite(vals)
            ax.scatter(pos[~ok, 0], pos[~ok, 1], s=22, marker="s", c="#d9dee6", linewidths=0)
            sc = ax.scatter(pos[ok, 0], pos[ok, 1], s=22, marker="s", c=vals[ok], cmap="viridis", vmin=0, vmax=vmax, linewidths=0)
            fig.colorbar(sc, ax=ax, shrink=0.8)
            ax.set_title(f"set {sid}: {title}", fontsize=10)
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
        buf = io.BytesIO()
        fig.tight_layout()
        fig.savefig(buf, format="png", dpi=90)
        plt.close(fig)
        parts.append(f'<img alt="set {sid} maps" src="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}">')
    if not parts:
        return "<p class=muted>(no fields to map)</p>"
    return ("<p class=muted>Each square a field, at its cells' median position (the store's frame). Grey: not "
            "measured (fewer than 10 cells, or no image round measurable there).</p>" + "".join(parts))


def render_html(rep: dict, store: Path, cells) -> str:
    W = WARN
    conv, rec = rep["conversion"], rep["conversion"]["record"]
    esc = html.escape
    out = [f"<!DOCTYPE html><html lang=en><head><meta charset=utf-8><title>Conversion report — {esc(rep['store'])}</title>"
           f"<style>{CSS}</style></head><body>",
           f"<h1>Conversion report — {esc(rep['store'])}</h1>",
           (f"<p class=muted>{esc(str(rec.get('run', '')))} · layout {esc(str(rec.get('layout', '?')))} · converted "
            f"{esc(str(rec.get('converted_at', '?')))} · pipeline {esc(str(rec.get('pipeline', '?')))} · report {esc(rep['written_at'])}</p>"
            if rec else f"<p class=muted>no conversion record in the store (merged, or converted before it was kept) · "
                        f"report {esc(rep['written_at'])}</p>"),
           f"<p><span class='badge {rep['verdict']}'>{'All checks passed' if rep['verdict'] == 'ok' else 'Check the warnings'}</span></p>"]
    if rep["warnings"]:
        out.append("<h2>Warnings</h2><ul class=w>" + "".join(
            f"<li><b>set {esc(str(w['set']))}</b>: {esc(w['text'])}" + (f" <span class=muted>(limit {w['limit']})</span>" if w["limit"] is not None else "")
            + "</li>" for w in rep["warnings"]) + "</ul>")
    if rep["not_measured"]:
        out.append("<p class=muted>Not measured: " + "; ".join(esc(x) for x in rep["not_measured"]) + ".</p>")

    # what was converted
    t = conv["totals"]
    out.append("<h2>What was converted</h2>")
    rows = [["input", rec.get("final_spots") or rec.get("run")], ["sets", rec.get("sets")],
            ["left out", rec.get("left_out") or "none"], ["score cutoff", rec.get("score")],
            ["cells kept from", f"{rec.get('min_molecules', 0)} molecules"], ["masks", rec.get("masks")],
            ["images", rec.get("images")], ["3-D molecules", rec.get("keep_z")], ["Leiden", rec.get("cluster")],
            ["MapMyCells", (rec.get("mapmycells") or {}).get("reference") if rec.get("mapmycells") else None],
            ["not done", rec.get("not_done")]] if rec else [["sets", len(rep["sets"])], ["images", ", ".join(t.get("images") or []) or None]]
    rows += [["cells", t.get("cells")], ["genes", t.get("genes")],
            ["molecules", t.get("molecules")], ["work folder", f"{conv['work']} ({'present' if conv['work_present'] else 'deleted'})" if conv["work"] else None]]
    out.append(_table(["", "value"], rows, left=2))

    # per set summary
    out.append("<h2>Per set</h2><p class=muted>Cells to outlines and the share inside are over every cell; molecules, "
               "depth and seams are measured on sampled fields (listed below).</p>")
    head = ["set", "cells", "blank share", "cells→outline median µm", "p99 µm", "inside outline", "field shift p90 µm",
            "molecules near a cell", "inside mask 3-D", "depth to mask µm", "seam median µm", "seam pairs", "stage error µm"]
    rows, warn = [], set()
    for r_i, (sid, s) in enumerate(rep["sets"].items()):
        c, o, smp, dec = s.get("counts") or {}, s.get("outlines") or {}, s.get("sampled") or {}, s.get("decoder") or {}
        off = o.get("offset_um") or {}
        se = dec.get("stage_error_um")
        row = [sid, c.get("cells"), _pct(c.get("blank_share")), off.get("median"), off.get("p99"), _pct(o.get("inside_outline")),
               (o.get("field_shift_um") or {}).get("p90"), _pct(smp.get("near_cells")), _pct(smp.get("inside_3d")),
               smp.get("z_offset_um"), (smp.get("seam_um") or {}).get("median"), smp.get("seam_pairs"),
               f"{se[0]} / {se[1]}" if se else None]
        checks = {2: (c.get("blank_share") or 0) > W["blank_share_max"], 3: (off.get("median") or 0) > W["outline_offset_median_um"],
                  5: o.get("inside_outline") is not None and o["inside_outline"] < W["inside_outline_min"],
                  6: ((o.get("field_shift_um") or {}).get("p90") or 0) > W["field_shift_p90_um"],
                  7: smp.get("near_cells") is not None and smp["near_cells"] < W["near_cells_min"],
                  9: abs(smp.get("z_offset_um") or 0) > W["z_offset_um"],
                  10: ((smp.get("seam_um") or {}).get("median") or 0) > W["seam_median_um"],
                  12: bool(se) and (se[0] or 0) > W["stage_error_median_um"]}
        warn |= {(r_i, k) for k, bad in checks.items() if bad}
        rows.append(row)
    out.append(_table(head, rows, warn=warn))

    # the decoder's own placement
    dec_rows = [(sid, s["decoder"]) for sid, s in rep["sets"].items() if s.get("decoder")]
    if dec_rows:
        out.append("<h2>Fields and segmentation (the build's own record)</h2>")
        if any("stage_error_um" in d for _, d in dec_rows):
            out.append("<p class=muted>Fields placed by their overlaps: the camera's orientation, scale and rotation, and "
                       "the stage error left after the fit (median / max).</p>")
            out.append(_table(["set", "fields", "orientation", "µm/px", "rotation °", "pairs lined up", "stage error µm",
                               "score cutoff", "molecules kept", "cells in masks", "fields skipped"],
                              [[sid, d.get("fields"), d.get("orientation"), d.get("um_per_px"), d.get("angle_deg"),
                                _pct(d.get("pairs_lined_up")), d.get("stage_error_um"), d.get("score_cutoff"),
                                d.get("molecules_kept"), d.get("cells_in_masks"), len(d.get("fields_skipped") or []) or None]
                               for sid, d in dec_rows]))
        else:
            out.append("<p class=muted>Fields placed by the decoder. The segmentation is the one whose labels hold the "
                       "largest share of the molecules' own cells (near: in or within 2.5 µm, the set's largest field).</p>")
            out.append(_table(["set", "fields", "gene groups", "molecules", "cells", "in cells", "µm/px", "z step µm",
                               "masks", "near", "other masks", "fields short", "files unread"],
                              [[sid, d.get("fields"), d.get("groups"), d.get("molecules"), d.get("cells"), _pct(d.get("in_cells")),
                                d.get("um_per_px"), d.get("z_step_um"), (d.get("masks") or {}).get("kind"),
                                _pct((d.get("masks") or {}).get("near")), (d.get("masks") or {}).get("others") or None,
                                d.get("fields_short") or None, d.get("files_unread") or None] for sid, d in dec_rows]))

    # sampled fields
    smp_sets = [(sid, s["sampled"]) for sid, s in rep["sets"].items() if s.get("sampled") and s["sampled"].get("fields")]
    if smp_sets:
        out.append("<h2>Molecules, masks and seams (sampled fields)</h2><p class=muted>Each sampled field's molecules "
                   "against its mask: inside a cell's voxels (3-D), inside its footprint (2-D), in or within 2.5 µm of one "
                   "(the rule the counts use); depth = the molecules' mean depth minus their cell's mask centroid, median "
                   "over cells (+ below). Seams: the same whole cell in two neighbouring fields' masks, their offset.</p>")
        for sid, smp in smp_sets:
            out.append(f"<details><summary>set {esc(sid)}: {len(smp['fields'])} fields, {smp.get('seam_pairs', 0)} seams</summary>")
            if smp.get("molecules_why"):
                out.append(f"<p class=muted>{esc(smp['molecules_why'])}</p>")
            out.append(_table(["field", "cells", "molecules read", "near a cell", "inside 2-D", "inside 3-D", "depth µm"],
                              [[f["field"], f.get("cells"), f.get("molecules"), _pct(f.get("near_cells")), _pct(f.get("inside_2d")),
                                _pct(f.get("inside_3d")), f.get("z_offset_um")] for f in smp["fields"]]))
            if smp.get("seams"):
                out.append(_table(["fields", "cells matched", "dx µm", "dy µm", "offset µm"],
                                  [[" ↔ ".join(x["fields"]), x.get("matched"), x.get("dx_um"), x.get("dy_um"), x.get("offset_um")]
                                   for x in smp["seams"]]))
            out.append("</details>")

    # images
    rounds = rep["images"]["rounds"]
    if rounds:
        out.append("<h2>Images, round by round</h2><p class=muted>Own: the round's mosaic fitted to the cells as a whole, "
                   "then each field moved by its own measure where its image correlates with its cells (peak ≥ 0.3); the "
                   "rest keep the mosaic's own placement. Borrowed: placed as another round of the same set, with its own "
                   "offset to that round measured and corrected. After: every field measured again on the written image, "
                   f"against its cells; off = more than {W['image_off_um']} µm.</p>")
        head = ["round", "set", "placed", "channel", "fields", "measured", "moved by own measure", "kept mosaic's",
                "before median µm", "after median µm", "after p90 µm", "after max µm", "off > 2 µm", "off > 5 µm",
                "round offset µm", "note"]
        rows, warn = [], set()
        for r_i, r in enumerate(rounds):
            a = r.get("after_um") or {}
            rows.append([r["round"], r["set"], r["placed"] + (f" ({r['placed_as']})" if r.get("placed_as") else ""),
                         r.get("channel"), r.get("fields"), r.get("measured"), r.get("fields_corrected", r.get("reliable")),
                         r.get("fields_uncorrected"), (r.get("shift_before_um") or [None])[0], a.get("median"), a.get("p90"),
                         a.get("max"), r.get("off_2um"), r.get("off_5um"),
                         (f"{r['round_offset_um']} ±{r.get('round_offset_spread_um')}" if r.get("round_offset_um") else None),
                         r.get("why")])
            n = r.get("after_measurable") or 0
            if n and (r.get("off_2um") or 0) / n > W["image_off_share_max"]:
                warn |= {(r_i, 12)}
            if r.get("measured") and r.get("fields_corrected") is not None and 1 - r["fields_corrected"] / r["measured"] > W["image_uncorrected_share_max"]:
                warn |= {(r_i, 7)}
            if r["placed"] == "left out":
                warn |= {(r_i, 2)}
        out.append(_table(head, rows, left=4, warn=warn))

    out.append("<h2>Maps</h2>" + _maps(rep, cells))

    # thresholds
    out.append("<h2>Thresholds used</h2>")
    th = []
    for stage, d in rep["thresholds"].items():
        for k, v in d.items():
            th.append([stage, k, v["value"], v["means"]])
    out.append(_table(["stage", "name", "value", "what it decides"], th, left=2))
    out.append(f"<p class=muted>report.json beside this page holds every number. Written by raw_merfish_report.py "
               f"v{rep['version']} in {rep['seconds']:.0f} s.</p></body></html>")
    return "".join(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out", type=Path, help="the output folder (or its .zarr store)")
    ap.add_argument("--fields", type=int, default=SAMPLE_FIELDS, help="fields a set sampled for molecules and seams")
    a = ap.parse_args(argv)
    rep = write(a.out, n_fields=a.fields)
    print(json.dumps({"verdict": rep["verdict"], "warnings": len(rep["warnings"]),
                      "report": str(report_dir(locate(a.out)) / REPORT_HTML)}))
    return 0


if __name__ == "__main__":
    sys.exit(main())

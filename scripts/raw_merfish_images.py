#!/usr/bin/env python3
"""A raw MERFISH run's mosaics, placed under its cells (RAW-MERFISH step 3d).

The lab stitches each set's images into `<folder>/mosaics/<…>set<K>_frame<f>_col<c>.tiff`
(Jess's Mosaic_Scope6 notebook: the max over z, every 5th pixel, each field put at its
stage position, rotated per microscope; float32). The spots were stitched from refined
positions instead, so a mosaic and its set's cells disagree by a few µm — differently per
field (MouseA54 set 10: 6.8 µm median, 11 µm at most, with a 10 µm jump across a column of
fields never imaged). No single transform places it; the cells do:

 1. global — axis flips and scale, by correlating the mosaic with the set's cell density on a
    10 µm grid (the notebook's 5 × 0.108 µm per pixel as the first guess);
 2. per field — the shift that lays the field's cells (blobs) on the mosaic, at 1 µm with a
    sub-µm peak; a field whose peak is weak (empty tissue, a faint channel) is not used;
 3. an affine through the reliable fields; each field's footprint is then sampled from the
    mosaic through the affine plus that field's own residual, overlaps by the nearest field
    centre (the cells' rule), onto the store's own grid (sections shifted, y flipped).

The per-field shift is measured again on the result and reported (set 10: 0.1 µm median,
0.3 µm at most). Every set's mosaics go into ONE image element, on the same section grid as
the cells: of several images the viewer draws only the finest.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import raw_merfish as rm  # noqa: E402

MOSAICS_DIR = "mosaics"
# names differ from lab to lab: a set number, a frame tag (all, middle5 — not one plane) and a
# colour (col0, col-1: the last) anywhere in the name
MOSAIC = re.compile(r"set[_-]?(?P<set>[0-9]+)(?!\d).*?(?:frame(?P<frame>[a-z]*\d*)|(?P<mid>middle\d*)).*?"
                    r"col[_-]?(?P<col>-?[0-9]+)\.tiff?$", re.I)
UNSET = re.compile(r"(?:frame(?P<frame>[a-z]*\d*)|(?P<mid>middle\d*)).*?col[_-]?(?P<col>-?[0-9]+)\.tiff?$", re.I)
PLACEMENT = "placement.json"   # beside mosaics already in their set's frame (raw_merfish_fields.py)
RESC_GUESS = 5        # the notebook takes every 5th pixel
SEARCH_UM = 10.0      # the global search's grid
SCALES = np.linspace(0.97, 1.05, 9)
FINE_SCALE = 0.012    # ± around the best, per axis
REACH_UM = 25         # largest per-field shift looked for
RELIABLE = 0.3        # a field's peak worth trusting
MIN_RELIABLE = 4      # fewer: the set is placed by the global fit alone
PASSES = 4            # measuring passes, at most
CANVAS_PX = 2         # canvases this close were composed from the same field positions
MATCH = 0.15          # a global peak below this: the mosaic is not this set's
ROWS = 512            # grid rows sampled at a time
PLACEMENT_KEY = "merfisheyes_placement"  # the image element's attribute: how each set was placed


@dataclass
class Mosaic:
    """One folder of mosaics: its name (the folder holding `mosaics/`), its channels and,
    per set, one file per channel."""
    name: str
    folder: Path
    channels: list[str]
    files: dict[str, dict[str, Path]] = field(default_factory=dict)
    placement: dict = field(default_factory=dict)   # set → {um_per_px, labels}: already placed

    @property
    def gb(self) -> float:
        return sum(p.stat().st_size for d in self.files.values() for p in d.values()) / 1e9


def _many_planes(m) -> bool:
    """A mosaic of many planes (frameall, middle5), not a single plane (frame20)."""
    tag = (m["frame"] or m["mid"] or "").lower()
    return tag == "all" or tag.startswith("middle") or tag == ""


def find_mosaics(run: rm.Run) -> list[Mosaic]:
    """Folders of mosaics: any folder whose name says mosaic, in the run up to three levels
    down — folders are walked, a folder of thousands of files is not (a run holds tens of
    thousands of fit files)."""
    ids = {s.id for s in run.sets}
    folders, stack = [], [(run.root, 0)]
    while stack:
        d, depth = stack.pop()
        try:
            subs = [e for e in os.scandir(d) if e.is_dir() and not e.name.startswith(".")]
        except OSError:
            continue
        for e in subs:
            if "mosaic" in e.name.lower():
                folders.append(Path(e.path))
            elif depth < 3 and len(subs) < 2000:
                stack.append((Path(e.path), depth + 1))
    out = []
    for folder in sorted(folders):
        files: dict[str, dict[str, Path]] = {}
        for p in sorted(folder.iterdir()):
            m = MOSAIC.search(p.name)
            sid = m and str(int(m["set"]))
            if not m and len(ids) == 1 and (m := UNSET.search(p.name)):
                sid = next(iter(ids))
            if m and _many_planes(m) and sid in ids:
                files.setdefault(sid, {})[f"col{m['col']}"] = p
        if files:
            channels = sorted({c for d in files.values() for c in d}, key=lambda c: int(c[3:]))
            name = folder.parent.name if folder.name.lower() == MOSAICS_DIR else folder.name
            placed = folder / PLACEMENT
            out.append(Mosaic(name, folder, channels, files,
                              json.loads(placed.read_text()) if placed.exists() else {}))
    return out


# ── placing one set ─────────────────────────────────────────────────────

def _norm(a, smooth):
    from scipy import ndimage

    a = a - (ndimage.uniform_filter(a, smooth) if smooth > 3 else ndimage.gaussian_filter(a, smooth))
    return (a - a.mean()) / (a.std() + 1e-9)


def _xcorr(a, b, shape):
    from numpy.fft import irfft2, rfft2

    return irfft2(rfft2(a, shape) * np.conj(rfft2(b, shape)), shape)


def _contrast(m):
    pos = m[m > 0]
    if not pos.size:
        return np.zeros_like(m)
    lo, hi = np.percentile(pos, [1, 99.5])
    return np.log1p(np.clip(m, lo, hi) - lo)


def global_fit(mc: np.ndarray, xy: np.ndarray, w: np.ndarray, ext: np.ndarray, guess: float) -> dict:
    """Axis flips, scale and offset of a mosaic (contrast-stretched, `mc`) against the cells'
    density on a coarse grid. Scale: µm per mosaic pixel."""
    from scipy import ndimage

    g = SEARCH_UM
    bins = [int(ext[0] // g) + 1, int(ext[1] // g) + 1]
    h, _, _ = np.histogram2d(xy[:, 0], xy[:, 1], bins=bins, range=[[0, bins[0] * g], [0, bins[1] * g]], weights=w)
    d = _norm(ndimage.gaussian_filter(np.log1p(h), 1.0), 25)

    def score(fx, fy, sx, sy):
        m = mc[::-1] if fx else mc
        m = m[:, ::-1] if fy else m
        m = _norm(ndimage.zoom(m, (sx / g, sy / g), order=1), 25)
        shape = (d.shape[0] + m.shape[0], d.shape[1] + m.shape[1])
        c = _xcorr(d, m, shape)
        i, j = np.unravel_index(np.argmax(c), c.shape)
        di = i if i < d.shape[0] else i - shape[0]
        dj = j if j < d.shape[1] else j - shape[1]
        return float(c[i, j] / np.sqrt(d.size * m.size)), (di * g, dj * g)

    tries = sorted(((*score(fx, fy, guess * k, guess * k), fx, fy, k) for fx in (0, 1) for fy in (0, 1)
                    for k in SCALES), key=lambda t: -t[0])
    peak, _, fx, fy, k = tries[0]
    runner_up = next((t[0] for t in tries if (t[2], t[3]) != (fx, fy)), 0.0)
    fine = max(((*score(fx, fy, guess * kx, guess * ky), kx, ky)
                for kx in np.linspace(k - FINE_SCALE, k + FINE_SCALE, 5)
                for ky in np.linspace(k - FINE_SCALE, k + FINE_SCALE, 5)), key=lambda t: t[0])
    return {"flip": [int(fx), int(fy)], "um_per_px": [guess * fine[2], guess * fine[3]],
            "offset_um": [float(fine[1][0]), float(fine[1][1])], "peak": fine[0], "other_flips": runner_up}


def field_shifts(sample, cells: list[tuple[int, np.ndarray]]) -> list[tuple[int, float, float, float]]:
    """Per field: the shift (µm, sub-µm) at which the mosaic shows the field's cells, and the
    peak's strength. `sample(gx, gy)` gives the mosaic on a grid of set µm (None: outside)."""
    from scipy import ndimage

    r = REACH_UM
    out = []
    for fid, xy in cells:
        x0, y0 = xy.min(0) - r
        x1, y1 = xy.max(0) + r
        nx, ny = int(x1 - x0), int(y1 - y0)
        h, _, _ = np.histogram2d(xy[:, 0], xy[:, 1], bins=[nx, ny], range=[[x0, x0 + nx], [y0, y0 + ny]])
        d = _norm(ndimage.gaussian_filter(h, 3.0), 15)
        gx, gy = np.meshgrid(x0 + np.arange(nx) + 0.5, y0 + np.arange(ny) + 0.5, indexing="ij")
        m = sample(gx, gy)
        if m is None or (m == 0).mean() > 0.3:
            continue
        c = _xcorr(_norm(m, 15), d, (nx * 2, ny * 2))
        c = np.roll(np.roll(c, r, 0), r, 1)[: 2 * r + 1, : 2 * r + 1]
        i, j = np.unravel_index(np.argmax(c), c.shape)

        def sub(a, k):
            if 0 < k < len(a) - 1 and (dd := a[k - 1] - 2 * a[k] + a[k + 1]):
                return k + 0.5 * (a[k - 1] - a[k + 1]) / dd
            return float(k)

        out.append((fid, sub(c[:, j], i) - r, sub(c[i, :], j) - r, float(c[i, j] / d.size)))
    return out


def _sampler(mc, a):
    from scipy import ndimage

    def f(gx, gy):
        px = a[0, 0] * gx + a[0, 1] * gy + a[0, 2]
        py = a[1, 0] * gx + a[1, 1] * gy + a[1, 2]
        if px.min() < 0 or py.min() < 0 or px.max() >= mc.shape[0] - 1 or py.max() >= mc.shape[1] - 1:
            return None
        return ndimage.map_coordinates(mc, [px, py], order=1)
    return f


def _median_abs(rows):
    a = np.array([(dx, dy) for _, dx, dy, pk in rows if pk >= RELIABLE])
    return (round(float(np.median(np.hypot(*a.T))), 2), round(float(np.hypot(*a.T).max()), 2)) if len(a) else (None, None)


def _fit_fields(mc, g, centres, cells, report):
    """From the global fit `g`: passes of per-field shifts and an affine (set µm → mosaic px)
    through the trusted fields, until they stop changing (a scale off by a few % smears a
    field's cells and weakens its peak; the better the affine, the more fields are measured
    well). Returns the affine and each field's residual (mosaic px); fills `report`."""
    (ux, uy), (ox, oy) = g["um_per_px"], g["offset_um"]
    a0 = np.array([[1 / ux, 0, -ox / ux], [0, 1 / uy, -oy / uy]])

    def fit(through, rows):
        # a field's cells show at through(centre + shift)
        p = np.array([centres[f] for f, *_ in rows])
        q = np.array([through[:, :2] @ (centres[f] + (dx, dy)) + through[:, 2] for f, dx, dy, _ in rows])
        x = np.c_[p, np.ones(len(p))]
        a = np.linalg.lstsq(x, q, rcond=None)[0].T
        corr = np.zeros((len(centres), 2))
        for (f, *_), r in zip(rows, q - x @ a.T):
            corr[f] = r
        return a, corr

    first = field_shifts(_sampler(mc, a0), cells)
    rows, a, corr, good, seen = first, a0, np.zeros((len(centres), 2)), [], None
    for _ in range(PASSES):
        trusted = [r for r in rows if r[3] >= RELIABLE]
        if len(trusted) < MIN_RELIABLE or {r[0] for r in trusted} == seen:
            break
        good, seen = trusted, {r[0] for r in trusted}
        a, corr = fit(a, good)
        rows = field_shifts(_sampler(mc, a), cells)
    if len(good) < MIN_RELIABLE:
        report["warning"] = f"{len(good)} field(s) could be measured: placed by the global fit alone (±10 µm)"
    report.update(fields=len(centres), measured=len(first), reliable=len(good),
                  shift_before_um=_median_abs(first),
                  # the placement's own scale (µm per mosaic pixel) and rotation (degrees)
                  affine_um_per_px=[round(float(1 / np.hypot(*a[0, :2])), 4), round(float(1 / np.hypot(*a[1, :2])), 4)],
                  rotation_deg=round(float(np.degrees(np.arctan2(a[0, 1], a[0, 0]))), 3))
    return a, corr


def place_set(task: dict) -> dict:
    """One set: read its mosaics, place them field by field, sample them onto the store's
    grid. Returns the block (c, rows, cols, uint16) and where it goes, with a report."""
    import tifffile
    from scipy import ndimage
    from scipy.spatial import cKDTree

    t0 = time.time()
    s: rm.SpotSet = task["set"]
    xy, w, fid = task["xy"], task["w"], task["field"]
    ext = (s.pos_px.max(0) + s.fov_size[1:3]) * s.xy_um
    # float32 as the notebook writes it; a NaN (a pixel no field covered) is dark
    ims = {c: np.nan_to_num(tifffile.imread(p).astype(np.float32), nan=0.0, posinf=0.0, neginf=0.0)
           for c, p in task["files"].items()}
    canvas = list(next(iter(ims.values())).shape)
    centres = (s.pos_px + s.fov_size[1:3] / 2) * s.xy_um
    cells = [(f, xy[fid == f]) for f in np.unique(fid)]
    given = task.get("mapping")   # another folder's, on the same canvas: the same field positions
    if given:
        g, best = {"flip": given["flip"]}, next(iter(ims))
        report = {"folder": task["folder"], "set": s.id, "placed_as": given["folder"], "flip": g["flip"],
                  "fields": len(centres)}
    else:
        guess = s.xy_um * RESC_GUESS
        fits = {c: global_fit(_contrast(m), xy, w, ext, guess) for c, m in ims.items()}
        best = max(fits, key=lambda c: fits[c]["peak"])
        g = fits[best]
        report = {"folder": task["folder"], "set": s.id, "channel_used": best, "global_peak": round(g["peak"], 3),
                  "flip": g["flip"], "um_per_px": [round(v, 4) for v in g["um_per_px"]]}
        if g["peak"] < MATCH:
            report["skipped"] = f"the mosaic does not match the set's cells (peak {g['peak']:.2f})"
            return {"report": report, "canvas": canvas}

    def flip(m):
        m = m[::-1] if g["flip"][0] else m
        return m[:, ::-1] if g["flip"][1] else m

    ims = {c: np.ascontiguousarray(flip(m)) for c, m in ims.items()}
    if given:
        a, corr = np.array(given["a"]), np.array(given["corr"])
    else:
        a, corr = _fit_fields(_contrast(ims[best]), g, centres, cells, report)
    mapping = {"folder": task["folder"], "flip": g["flip"], "a": a.tolist(), "corr": corr.tolist(),
               "own": not given and "warning" not in report}

    # sample onto the store's grid: x = x_set + dx, y = dy - y_set
    grid, sh = task["grid"], task["shift"]
    x0g, y0g, step = grid["x0"], grid["y0"], grid["step"]
    box = s.extent_um()
    cols = slice(max(0, int((box[0] + sh["dx"] - x0g) / step)), min(grid["nx"], int(np.ceil((box[2] + sh["dx"] - x0g) / step))))
    rows = slice(max(0, int((sh["dy"] - box[3] - y0g) / step)), min(grid["ny"], int(np.ceil((sh["dy"] - box[1] - y0g) / step))))
    gxs = x0g + (np.arange(cols.start, cols.stop) + 0.5) * step - sh["dx"]
    tree = cKDTree(centres)
    lo_um = s.pos_px * s.xy_um
    fov_um = s.fov_size[1:3] * s.xy_um
    block = np.zeros((len(ims), rows.stop - rows.start, cols.stop - cols.start), np.uint16)
    order = sorted(ims, key=lambda c: int(c[3:]))
    for r0 in range(rows.start, rows.stop, ROWS):
        r1 = min(r0 + ROWS, rows.stop)
        gys = sh["dy"] - (y0g + (np.arange(r0, r1) + 0.5) * step)
        gy, gx = np.meshgrid(gys, gxs, indexing="ij")
        pts = np.stack([gx.ravel(), gy.ravel()], 1)
        owner = tree.query(pts, p=np.inf)[1].reshape(gx.shape)
        inside = ((gx >= lo_um[owner, 0]) & (gx < lo_um[owner, 0] + fov_um[0])
                  & (gy >= lo_um[owner, 1]) & (gy < lo_um[owner, 1] + fov_um[1]))
        px = a[0, 0] * gx + a[0, 1] * gy + a[0, 2] + corr[owner, 0]
        py = a[1, 0] * gx + a[1, 1] * gy + a[1, 2] + corr[owner, 1]
        for k, c in enumerate(order):
            v = ndimage.map_coordinates(ims[c], [px, py], order=1, cval=0.0)
            v[~inside] = 0
            block[k, r0 - rows.start: r1 - rows.start] = np.clip(np.rint(v), 0, 65535).astype(np.uint16)

    # measured again, on what was written
    k = order.index(best)
    res = _contrast(block[k].astype(np.float32))

    def on_block(gx, gy):
        c_ = (gx + sh["dx"] - x0g) / step - 0.5 - cols.start
        r_ = (sh["dy"] - gy - y0g) / step - 0.5 - rows.start
        if c_.min() < 0 or r_.min() < 0 or c_.max() >= res.shape[1] - 1 or r_.max() >= res.shape[0] - 1:
            return None
        return ndimage.map_coordinates(res, [r_, c_], order=1)

    report["shift_after_um"] = _median_abs(field_shifts(on_block, cells))
    report["seconds"] = round(time.time() - t0, 1)
    return {"report": report, "rows": [rows.start, rows.stop], "cols": [cols.start, cols.stop], "block": block,
            "canvas": canvas, "mapping": mapping,
            "channels": [task["first"] + task["all_channels"].index(c) for c in order]}


# ── the image element ───────────────────────────────────────────────────

def write_images(run: rm.Run, sets: list[rm.SpotSet], shifts: dict, store: Path, *,
                 folders: list[str] | None = None, workers: int = 4, log=print) -> list[dict]:
    """The run's mosaic folders (`folders` by name; None: all) as ONE image element of the
    store — one channel per folder and colour (`H0_final col3`), each folder placed set by set
    under the cells. Returns a report per folder and set."""
    import zarr

    import prepare_folder

    mosaics = find_mosaics(run)
    if folders is not None:
        unknown = sorted(set(folders) - {m.name for m in mosaics})
        if unknown:
            raise SystemExit(f"no mosaics folder {', '.join(unknown)} in {run.root.name} (it has: "
                             f"{', '.join(m.name for m in mosaics) or 'none'})")
        mosaics = [m for m in mosaics if m.name in folders]
    if not mosaics:
        return []
    _, fields, _ = rm.read_cells(run, progress=lambda *_: None)
    by_set = {}
    for f in fields:
        if f.keep.any():
            by_set.setdefault(f.set, []).append(f)
    # the store's grid: every chosen set's box, shifted and flipped as the cells are
    boxes = [(s.extent_um(), shifts[s.id]) for s in sets]
    x0 = min(b[0] + sh["dx"] for b, sh in boxes)
    x1 = max(b[2] + sh["dx"] for b, sh in boxes)
    y0 = min(sh["dy"] - b[3] for b, sh in boxes)
    y1 = max(sh["dy"] - b[1] for b, sh in boxes)
    step = round(float(sets[0].xy_um * RESC_GUESS), 4)  # the mosaics' own resolution, about
    grid = {"x0": x0, "y0": y0, "step": step, "nx": int(np.ceil((x1 - x0) / step)), "ny": int(np.ceil((y1 - y0) / step))}
    def label(m, c):
        named = next((p["labels"][c] for p in m.placement.values() if c in p.get("labels", {})), None)
        return f"{m.name} {named or c}"

    channels = [label(m, c) for m in mosaics for c in m.channels]
    name = mosaics[0].name if len(mosaics) == 1 else MOSAICS_DIR
    log(f"images/{name}: {len(mosaics)} folder(s) of mosaics ({', '.join(m.name for m in mosaics)};"
        f" {sum(m.gb for m in mosaics):.1f} GB), {len(channels)} channels → {grid['nx']:,} × {grid['ny']:,} px"
        f" at {step} µm/px")
    work = store.parent / ".images.tmp"   # wrap_image names the element after the folder
    shutil.rmtree(work, ignore_errors=True)
    tmp = work / f"{name}.zarr"
    root = zarr.open_group(tmp, mode="w", zarr_format=3)
    level0 = root.create_array("0", shape=(len(channels), grid["ny"], grid["nx"]), dtype="uint16",
                               chunks=(1, prepare_folder.CHUNK, prepare_folder.CHUNK), fill_value=0)
    cells = {s.id: {"xy": np.concatenate([f.xum[f.keep][:, 1:3] for f in by_set[s.id]]),
                    "w": np.concatenate([f.counts[f.keep].sum(1) for f in by_set[s.id]]).astype(float),
                    "field": np.concatenate([np.full(int(f.keep.sum()), f.field) for f in by_set[s.id]])}
             for s in sets if s.id in by_set}
    tasks, first = [], 0
    for m in mosaics:
        for s in sets:
            if s.id in m.files and s.id in cells:
                given = m.placement.get(s.id)
                tasks.append({"set": s, "folder": m.name, "first": first,
                              **({"mapping": {"folder": "the raw stacks (exact)", "flip": [0, 0], "own": True,
                                              "a": [[1 / given["um_per_px"], 0, -0.5], [0, 1 / given["um_per_px"], -0.5]],
                                              "corr": np.zeros((len(s.fovs), 2)).tolist()}} if given else {}),
                              "files": {c: m.files[s.id][c] for c in m.channels if c in m.files[s.id]},
                              "all_channels": m.channels, **cells[s.id], "grid": grid, "shift": shifts[s.id]})
        first += len(m.channels)
    reports = []

    def write(out, n, total):
        rep = out["report"]
        reports.append({"folder": rep.pop("folder"), **rep})
        where = f"{reports[-1]['folder']} set {rep['set']} ({n}/{total})"
        if "block" not in out:
            log(f"WARN  {where}: {rep['skipped']}; left out")
            return
        (r0, r1), (c0, c1) = out["rows"], out["cols"]
        for k, ch in zip(out["channels"], out["block"]):
            level0[k, r0:r1, c0:c1] = ch
        how = (f"placed as {rep['placed_as']} (the same canvas: the same field positions)" if "placed_as" in rep
               else f"{rep['reliable']}/{rep['fields']} fields placed by their cells")
        log(f"  {where}: {how}; shift {rep.get('shift_before_um', ['-'])[0]} → {rep['shift_after_um'][0]} µm"
            f" (median), {rep['seconds']:.0f} s" + (f" — {rep['warning']}" if "warning" in rep else ""))

    # A set its own folder could not measure is placed as a folder that could, on the same
    # canvas (± CANVAS_PX: composed from the same field positions; only the tissue's drift
    # between rounds is left, well under the coarse fit's ±10 µm). Only those wait for the
    # end; every other set is written as it comes, so memory stays one block per worker.
    donors, waiting, n = {}, [], 0
    with ProcessPoolExecutor(max(1, min(workers, len(tasks), 4))) as pool:
        for t, o in zip(tasks, pool.map(place_set, tasks)):
            if o.get("mapping", {}).get("own"):
                donors.setdefault(t["set"].id, []).append((o["canvas"], o["mapping"]))
            if "block" in o and not o["mapping"]["own"] and any(
                    m.name != t["folder"] and t["set"].id in m.files for m in mosaics):
                waiting.append((t, o))
                continue
            n += 1
            write(o, n, len(tasks))

        def donor(t, o):
            return next((m for c, m in donors.get(t["set"].id, []) if m["folder"] != t["folder"]
                         and all(abs(a - b) <= CANVAS_PX for a, b in zip(c, o["canvas"]))), None)

        again = [({**t, "mapping": d}, o) for t, o in waiting if (d := donor(t, o))]
        for (t, _), o in zip(again, pool.map(place_set, [t for t, _ in again])):
            n += 1
            write(o, n, len(tasks))
        for t, o in waiting:
            if not donor(t, o):
                n += 1
                write(o, n, len(tasks))
    levels, size = 1, max(grid["nx"], grid["ny"])
    while size > prepare_folder.CHUNK:
        size //= 2
        levels += 1
    root.attrs["ome"] = {
        "version": "0.5",
        "multiscales": [{
            "name": name,
            "axes": [{"name": "c", "type": "channel"},
                     {"name": "y", "type": "space", "unit": "micrometer"},
                     {"name": "x", "type": "space", "unit": "micrometer"}],
            "datasets": [{"path": "0", "coordinateTransformations": [
                {"type": "scale", "scale": [1.0, step, step]},
                {"type": "translation", "translation": [0.0, y0 + step / 2, x0 + step / 2]}]}],
        }],
        "omero": {"channels": [{"label": c} for c in channels]},
    }
    shutil.rmtree(store / "images" / name, ignore_errors=True)  # a resumed run's
    prepare_folder.wrap_image(store, tmp, log, levels=levels)
    shutil.rmtree(work, ignore_errors=True)
    # how each set was placed, beside the image (an element's own attributes)
    zarr.open_group(store / "images" / name, mode="r+").attrs[PLACEMENT_KEY] = json.dumps(reports)
    return reports


def add_to_store(source: Path, folder: Path, *, folders: list[str] | None = None, workers: int = 4,
                 log=print) -> list[dict]:
    """A finished conversion gets the run's mosaics (`folders`; None: all) — sets and their
    places from the table's uns — then its stats.json and metadata (the person's answers
    kept) are brought up to date."""
    import anndata as ad
    import zarr

    sys.path.insert(0, str(HERE / "metadata"))
    import build_metadata
    import prepare_folder

    folder = Path(folder)
    store = build_metadata.find_store(folder)
    if store is None:
        raise SystemExit(f"no store in {folder}")
    run = rm.detect(source)
    uns = zarr.open_group(store / "tables" / prepare_folder.default_table_name(store) / "uns", mode="r")
    if "merfisheyes_sections" not in uns:
        raise SystemExit(f"{store.name} was not converted from a raw MERFISH run (no sections in its table)")
    placed = json.loads(ad.io.read_elem(uns["merfisheyes_sections"]))
    shifts = {p["section"]: p for p in placed}
    sets = [s for s in run.sets if s.id in shifts]
    if len(sets) != len(shifts):
        raise SystemExit(f"{run.root.name} lacks sets {sorted(set(shifts) - {s.id for s in sets})} of {store.name}")
    reports = write_images(run, sets, shifts, store, folders=folders, workers=workers, log=log)
    zarr.consolidate_metadata(str(store))
    stats_file = folder / "stats.json"
    if stats_file.exists():
        stats = json.loads(stats_file.read_text())
        stats["images"] = sorted(p.name for p in (store / "images").iterdir() if p.is_dir())
        stats_file.write_text(json.dumps(stats, indent=2) + "\n")
    answers = build_metadata.carried(store)
    _, blocks = build_metadata.build(folder, answers, log=lambda *_: None)
    build_metadata.write(store, blocks)
    log(f"metadata rebuilt ({len(answers)} answer(s) of the person kept)")
    return reports


def main(argv=None) -> int:
    """List a run's mosaics; with --to, place them into a finished conversion of the run."""
    import argparse

    ap = argparse.ArgumentParser(description=main.__doc__)
    ap.add_argument("run", type=Path)
    ap.add_argument("--to", type=Path, help="a folder prepare.py wrote from this run")
    ap.add_argument("--mosaics", help="only these folders, e.g. H0_final,Cre_mk (default: all)")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args(argv)
    if a.to:
        add_to_store(a.run, a.to, folders=a.mosaics.split(",") if a.mosaics else None, workers=a.workers)
        return 0
    for mo in find_mosaics(rm.detect(a.run)):
        print(f"{mo.folder}: {len(mo.files)} set(s), channels {', '.join(mo.channels)}, {mo.gb:.1f} GB")
    return 0


if __name__ == "__main__":
    sys.exit(main())

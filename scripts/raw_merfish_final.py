#!/usr/bin/env python3
"""Raw MERFISH runs whose decoder already wrote its final molecules, field by field
(docs/specs/raw-merfish-profile.md, "Final spots"; RAW-MERFISH step 4f).

One .npz per field, decode group and set, named

    <anything>--<group>--<field>--_set<K>.npz   e.g. saveDecodedFinalV2--MERFISH_Analysis_group2--Conv_zscan__000--_set1.npz

holding `XF` (molecules; its columns named in `header`), `genes` (one per molecule) and,
when the run was segmented, `cellinfo` (cells; columns named in `header_cells`). The files
are recognised by what they hold, never by their names: a header with `x_um_abs`,
`y_um_abs`. What the decoder has already done, and this module trusts:

- molecules are placed: `x_um_abs`, `y_um_abs`, `z_um_abs` are µm in the set's frame;
- filtered by score (`score` is kept on each molecule; a stricter cutoff may be asked for —
  `build(cut=…)` — never a looser one: what the decoder dropped is gone);
- de-duplicated where fields overlap (Sonia's run: 0.3 % same-gene pairs within 0.5 µm in
  a 317 × 16 µm overlap — chance);
- assigned to cells: `cell_id` (0: in none), one id per cell across the set's fields — a
  cell split by a field's edge has the same id on both sides.

A cell is placed at the mean of its molecules (all groups, all fields). The files' own cell
rows (`cellinfo`) give its volume only: their positions differ from group to group by several
µm (Sonia's set 1), while the molecules of every group agree.

A large panel is decoded in groups (Sonia: six of about 190 genes, 1,128 in all): each group
is its own file per field, and a field's molecules are all its groups'. Blank codewords
(`blank0000`…) repeat in every group; they are kept, as blanks.

A run may hold several versions of its final spots (re-runs with another segmentation or
cutoff), each a folder of such files: `versions()` lists them and the person chooses one.

`build()` writes the baseline shape (final_spots/, final_mats/ — the profile's) into a work
folder, a set at a time and resumably; prepare_merfish_run.py writes the store from it, as
for any run. Molecules → each set's spot file (pixels of the decoder's own size); cells →
each cell's parts joined (counts summed over fields and groups, placed at its molecules' mean),
the cell put in the mat of the field whose centre is nearest (the baseline's overlap rule,
so it is read once). Pickles are never opened.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import sys
import time
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# The producer's names, in one place
NAME = re.compile(r"^(?P<tag>.+?)--(?P<group>.+?)--(?P<field>.+?)--_?set(?P<set>\d+)\.npz$", re.I)
MEMBERS = {"XF", "genes", "header"}
PLACED = ("x_um_abs", "y_um_abs")          # what makes a file final spots: molecules already placed
COL_Z_UM, COL_SCORE, COL_CELL = "z_um_abs", "score", "cell_id"
COL_X_PX, COL_Y_PX, COL_Z_PLANE = "x", "y", "z"
CELL_ID, CELL_VOLUME, NUC_VOLUME = "cell_id", "volm", "vol_nuc"
PEEK = 400                                 # entries looked at in a folder before deciding it holds none
FIT_UM = 0.05                              # pixels → µm must fit this well to be a scale (no rotation)
EXTRA_CSV = "final_cells.csv"              # per-cell columns beyond counts (volumes), for the table


class NotFinal(Exception):
    """Not a run of final spots (or not this version / set)."""


def _members(path: Path) -> set[str]:
    with zipfile.ZipFile(path) as z:
        return {n[:-4] if n.endswith(".npy") else n for n in z.namelist()}


def _header(path: Path) -> list[str]:
    with np.load(path, allow_pickle=False) as d:
        return [str(x) for x in d["header"]]


def is_final(path: Path) -> bool:
    """A file of final spots: the members, and a header naming placed coordinates."""
    try:
        if not MEMBERS <= _members(path):
            return False
        h = _header(path)
    except (OSError, ValueError, KeyError, zipfile.BadZipFile):
        return False
    return all(c in h for c in PLACED)


def _named(folder: Path, limit: int | None = PEEK) -> list[str]:
    """Names in `folder` that look like final spot files — after looking at `limit` entries
    without one, none (a folder of decoded candidates holds hundreds of thousands)."""
    found, seen = [], 0
    try:
        with os.scandir(folder) as it:
            for e in it:
                seen += 1
                if NAME.match(e.name) and e.is_file():
                    found.append(e.name)
                elif limit is not None and not found and seen >= limit:
                    return []
    except OSError:
        return []
    return found


def _small_dirs(folder: Path, most: int = 200) -> list[Path]:
    """The folders inside a folder of at most `most` entries (a folder of thousands of files
    is no analysis folder; it is not listed in full to find that out)."""
    dirs, seen = [], 0
    try:
        with os.scandir(folder) as it:
            for e in it:
                seen += 1
                if seen > most:
                    return []
                if e.is_dir() and not e.name.startswith("."):
                    dirs.append(Path(e.path))
    except OSError:
        return []
    return sorted(dirs)


def _confirmed(folder: Path, names: list[str]) -> bool:
    return bool(names) and is_final(folder / sorted(names)[0])


def versions(path: Path) -> dict[Path, dict]:
    """Every folder of final spots at `path` (the folder itself, or one or two levels in):
    {folder: {files, sets: {K: {fields, groups}}, newest}}. Only names are listed, and one
    file per folder is opened."""
    path = Path(path)
    out: dict[Path, dict] = {}
    candidates = [path]
    try:
        top = sorted(d for d in path.iterdir() if d.is_dir() and not d.name.startswith("."))
    except OSError:
        top = []
    candidates += top
    for d in top:      # a run root → its analysis folder → the versions (two levels)
        inner = _small_dirs(d)
        if inner and not _named(d, 50):
            candidates += inner
    for d in candidates:
        names = _named(d)
        if not _confirmed(d, names):
            continue
        names = _named(d, None)
        sets: dict[str, dict] = {}
        for n in names:
            m = NAME.match(n)
            s = sets.setdefault(str(int(m["set"])), {"fields": set(), "groups": set()})
            s["fields"].add(m["field"])
            s["groups"].add(m["group"])
        newest = max((d / n).stat().st_mtime for n in names[:: max(1, len(names) // 50)])
        out[d] = {"files": len(names), "newest": newest,
                  "sets": {k: {"fields": len(v["fields"]), "groups": sorted(v["groups"])}
                           for k, v in sorted(sets.items(), key=lambda kv: int(kv[0]))}}
    return out


def looks_like(path: Path) -> bool:
    """Cheap: does `path` (or a folder one level in) hold final spots? (prepare.recognise)"""
    path = Path(path)
    if not path.is_dir():
        return False
    if _confirmed(path, _named(path)):
        return True
    try:
        for d in sorted(path.iterdir()):
            if d.is_dir() and not d.name.startswith(".") and _confirmed(d, _named(d)):
                return True
    except OSError:
        pass
    return False


def pick(path: Path, answer: str | None, found: dict[Path, dict] | None = None
         ) -> tuple[Path | None, dict[Path, dict], str | None]:
    """The version to convert: the one named (a folder's name or path), else the only one.
    Returns (folder or None, every version, the question when it is the person's to answer)."""
    found = versions(path) if found is None else found
    if not found:
        raise NotFinal(f"{path} holds no folder of final spots (files <tag>--<group>--<field>--_set<K>.npz"
                       f" whose header names {', '.join(PLACED)})")
    if answer:
        a = Path(answer)
        hit = [d for d in found if d == a.expanduser().resolve() or d.name == answer
               or str(d.relative_to(path) if d.is_relative_to(path) else d) == answer]
        if not hit:
            raise NotFinal(f"no version {answer!r} of the final spots (versions: {', '.join(_rel(d, path) for d in found)})")
        return hit[0], found, None
    if len(found) == 1:
        return next(iter(found)), found, None
    most = max(v["files"] for v in found.values())
    listed = "; ".join(f"{_rel(d, path)} ({v['files']:,} files, sets {', '.join(v['sets'])},"
                       f" newest {time.strftime('%Y-%m-%d', time.localtime(v['newest']))}"
                       f"{', partial: a test?' if v['files'] < most / 2 else ''})"
                       for d, v in sorted(found.items(), key=lambda kv: -kv[1]["newest"]))
    return None, found, f"which version of the final spots to convert: {listed}"


def _rel(d: Path, root: Path) -> str:
    try:
        return str(d.relative_to(root)) if d != root else d.name
    except ValueError:
        return str(d)


def _field_number(field: str) -> tuple:
    nums = re.findall(r"\d+", field)
    return (int(nums[-1]) if nums else 0, field)


def index_set(folder: Path, sid: str) -> tuple[list[str], dict[str, dict[str, Path]], list[str]]:
    """A set's fields in order, each field's files by group, and every group seen."""
    by: dict[str, dict[str, Path]] = {}
    groups: set[str] = set()
    for n in _named(folder, None):
        m = NAME.match(n)
        if str(int(m["set"])) != sid:
            continue
        by.setdefault(m["field"], {})[m["group"]] = folder / n
        groups.add(m["group"])
    fields = sorted(by, key=_field_number)
    return fields, by, sorted(groups)


def scale(path: Path) -> dict:
    """The decoder's pixel → µm scale from one file (x_um = px · x + corner), and its z step.
    Without pixel columns, 1 µm is a pixel; a fit that is not a plain scale (a rotation) is
    refused: the corners would not hold."""
    with np.load(path, allow_pickle=False) as d:
        h = [str(x) for x in d["header"]]
        xf = np.asarray(d["XF"], np.float64)
    col = {n: i for i, n in enumerate(h)}
    out = {"px": 1.0, "z_step": 1.0, "pixels": False}
    if len(xf) < 3:
        return out
    if COL_X_PX in col and COL_Y_PX in col:
        a = np.c_[xf[:, col[COL_X_PX]], xf[:, col[COL_Y_PX]], np.ones(len(xf))]
        fx = np.linalg.lstsq(a, xf[:, col["x_um_abs"]], rcond=None)[0]
        fy = np.linalg.lstsq(a, xf[:, col["y_um_abs"]], rcond=None)[0]
        resid = max(np.abs(a @ fx - xf[:, col["x_um_abs"]]).max(), np.abs(a @ fy - xf[:, col["y_um_abs"]]).max())
        if abs(fx[1]) > 1e-4 or abs(fy[0]) > 1e-4 or resid > FIT_UM or abs(fx[0] - fy[1]) > 1e-4 * abs(fx[0]):
            raise NotFinal(f"{path.name}: pixels are not a plain scale of µm (x_um = {fx[0]:.5f}·x + {fx[1]:.5f}·y,"
                           f" y_um = {fy[0]:.5f}·x + {fy[1]:.5f}·y, off by up to {resid:.2f} µm)")
        out.update(px=float(fx[0]), pixels=True)
    if COL_Z_PLANE in col and COL_Z_UM in col and np.ptp(xf[:, col[COL_Z_PLANE]]) > 0:
        fz = np.polyfit(xf[:, col[COL_Z_PLANE]], xf[:, col[COL_Z_UM]], 1)
        if fz[0] > 0:
            out["z_step"] = float(fz[0])
    return out


def do_field(task: dict) -> dict:
    """One field: its groups' molecules (z plane, x µm, y µm, score, field), their genes, and
    per cell: counts per gene, the molecules' summed position (where it is), the decoder's own
    cell rows (its volume)."""
    xfs, genes, cells, cgenes, sums, info = [], [], [], [], [], []
    corner, extent, missing = [], [], []
    for group, f in sorted(task["files"].items()):
        try:
            with np.load(f, allow_pickle=False) as d:
                h = [str(x) for x in d["header"]]
                xf = np.asarray(d["XF"], np.float64)
                g = np.asarray(d["genes"]).astype(str)
                ci = np.asarray(d["cellinfo"], np.float64) if "cellinfo" in d.files else None
                hc = [str(x) for x in d["header_cells"]] if "header_cells" in d.files else []
        except Exception as e:  # noqa: BLE001 — a file that cannot be read: the field without this group
            missing.append(f"{group}: {type(e).__name__}: {e}")
            continue
        col = {n: i for i, n in enumerate(h)}
        if task.get("cut") is not None and COL_SCORE in col:
            keep = xf[:, col[COL_SCORE]] >= task["cut"]
            xf, g = xf[keep], g[keep]
        if len(xf) == 0:
            continue
        x, y = xf[:, col["x_um_abs"]], xf[:, col["y_um_abs"]]
        z = xf[:, col[COL_Z_UM]] if COL_Z_UM in col else np.zeros(len(xf))
        s = xf[:, col[COL_SCORE]] if COL_SCORE in col else np.zeros(len(xf))
        c = xf[:, col[COL_CELL]].astype(np.int64) if COL_CELL in col else np.zeros(len(xf), np.int64)
        xfs.append(np.c_[z / task["z_step"], x, y, s, np.full(len(xf), task["index"], float)].astype(np.float32))
        genes.append(g)
        cells.append(c)
        if task["pixels"]:
            lx, ly = xf[:, col[COL_X_PX]], xf[:, col[COL_Y_PX]]
            corner.append([np.median(x - task["px"] * lx), np.median(y - task["px"] * ly)])
            extent.append(np.percentile(np.r_[lx, ly], 99.9))
        else:
            corner.append([x.min(), y.min()])
            extent.append(max(np.ptp(x), np.ptp(y)))
        inside = c > 0
        cgenes.append((c[inside], g[inside]))
        sums.append(np.c_[c[inside], z[inside], x[inside], y[inside]])
        if ci is not None and ci.size and CELL_ID in hc and "x_um_abs" in hc:
            want = [CELL_ID, "z_um_abs", "x_um_abs", "y_um_abs", CELL_VOLUME, NUC_VOLUME]
            rows = np.full((len(ci), len(want)), np.nan)
            for k, n in enumerate(want):
                if n in hc:
                    rows[:, k] = ci[:, hc.index(n)]
            info.append(rows[rows[:, 0] > 0])
    n = sum(len(a) for a in xfs)
    if n:
        np.save(task["out_spots"], np.concatenate(xfs))
        np.save(task["out_genes"], np.concatenate(genes).astype(bytes))
    # counts: (cell, gene) pairs → unique with their number
    cc = np.concatenate([a for a, _ in cgenes]) if cgenes else np.zeros(0, np.int64)
    gg = np.concatenate([b for _, b in cgenes]) if cgenes else np.zeros(0, str)
    pairs = {}
    if len(cc):
        keys, nums = np.unique(np.rec.fromarrays([cc, gg.astype(str)]), return_counts=True)
        pairs = {"cell": keys.f0.astype(np.int64), "gene": keys.f1.astype(str), "n": nums.astype(np.int64)}
    pos = np.concatenate(sums) if sums else np.zeros((0, 4))
    if len(pos):
        ids, inv = np.unique(pos[:, 0].astype(np.int64), return_inverse=True)
        tot = np.zeros((len(ids), 3))
        np.add.at(tot, inv, pos[:, 1:])
        mol = {"cell": ids, "sum": tot, "n": np.bincount(inv)}
    else:
        mol = {"cell": np.zeros(0, np.int64), "sum": np.zeros((0, 3)), "n": np.zeros(0, np.int64)}
    rows = np.concatenate(info) if info else np.zeros((0, 6))
    if len(rows):   # the same cells in every group's file: one row per cell
        rows = rows[np.unique(rows[:, 0], return_index=True)[1]]
    return {"field": task["field"], "index": task["index"], "n": n, "pairs": pairs, "mol": mol, "info": rows,
            "corner": np.median(np.array(corner), 0).tolist() if corner else None,
            "extent": float(max(extent)) if extent else 0.0, "groups": len(xfs), "missing": missing}


def _write_member(z: zipfile.ZipFile, name: str, arrays, dtype, cols: int | None, n: int):
    from raw_merfish_fields import _write_member as w

    w(z, name, arrays, dtype, cols, n)


def build(folder: Path, work: Path, *, sets: list[str] | None = None, workers: int = 8,
          strict: bool = False, cut: float | None = None, log=print) -> dict:
    """The baseline shape of the chosen sets of one version of final spots, in WORK
    (resumable: a set written before from the same folder is kept). Never stops to ask: a
    field file that cannot be read leaves that field without that group (said); a set with
    no molecule is left out. `strict`: stop at the first such problem instead. `cut`: keep only
    molecules whose score is at least this (None: the decoder's own cutoff, as written)."""
    import raw_merfish as rm

    folder, work = Path(folder), Path(work)
    for d in ("final_spots", "final_mats", ".final"):
        (work / d).mkdir(parents=True, exist_ok=True)
    report_file = work / "final_report.json"
    cut = None if cut is None else float(cut)
    report = json.loads(report_file.read_text()) if report_file.exists() else \
        {"version": str(folder), "cut": cut, "sets": {}}
    if report.get("version") != str(folder) or report.get("cut") != cut:
        was = (report.get("version"), report.get("cut"))
        log(f"the work folder was built from {was[0]} (score cutoff {was[1]}); now {folder}"
            f" (score cutoff {cut}): built again")
        for d in ("final_spots", "final_mats", ".final"):
            shutil.rmtree(work / d, ignore_errors=True)
            (work / d).mkdir(parents=True)
        report = {"version": str(folder), "cut": cut, "sets": {}}
    report.setdefault("left_out", {})
    have = sorted({str(int(NAME.match(n)["set"])) for n in _named(folder, None)}, key=int)
    chosen = [s for s in have if not sets or s in [str(int(x)) for x in sets]]
    unknown = [str(x) for x in (sets or []) if str(int(x)) not in have]
    if unknown:
        raise NotFinal(f"no set {', '.join(unknown)} in {folder.name} (sets: {', '.join(have)})")
    for sid in chosen:
        out = work / "final_spots" / f"spots_final_set{sid}.npz"
        cells_file = work / ".final" / f"cells_set{sid}.npz"
        if out.exists() and cells_file.exists() and sid in report["sets"]:
            log(f"set {sid}: written before")
            continue
        t0 = time.time()
        try:
            fields, files, groups = index_set(folder, sid)
            if not fields:
                raise NotFinal(f"set {sid}: no field")
            sc = scale(next(iter(files[fields[0]].values())))
            short = {f: sorted(set(groups) - set(files[f])) for f in fields if set(files[f]) != set(groups)}
            if short and strict:
                f, g = next(iter(short.items()))
                raise NotFinal(f"set {sid}: field {f} has no file for group {', '.join(g)}")
            log(f"set {sid}: {len(fields)} fields × {len(groups)} groups from {folder.name}"
                f" ({sc['px']:.5f} µm a pixel, {sc['z_step']:.3f} µm a plane)"
                + (f"; {len(short)} field(s) lack a group (their molecules of it are missing)" if short else ""))
            tmp = work / ".final" / f"set{sid}"
            shutil.rmtree(tmp, ignore_errors=True)
            tmp.mkdir(parents=True)
            tasks = [{"field": f, "index": i, "files": files[f], "cut": cut, **sc,
                      "out_spots": str(tmp / f"{i}.xf.npy"), "out_genes": str(tmp / f"{i}.genes.npy")}
                     for i, f in enumerate(fields)]
            reps = []
            with ProcessPoolExecutor(max(1, workers)) as pool:
                for k, r in enumerate(pool.map(do_field, tasks, chunksize=1), 1):
                    reps.append(r)
                    if k % 25 == 0 or k == len(tasks):
                        log(f"set {sid}: {k}/{len(tasks)} fields ({time.time() - t0:.0f} s)")
            unread = {r["field"]: r["missing"] for r in reps if r["missing"]}
            if unread and strict:
                f, why = next(iter(unread.items()))
                raise NotFinal(f"set {sid}: field {f}: {why[0]}")
            for f, why in list(unread.items())[:10]:
                log(f"set {sid}: field {f}: a file cannot be read, its group left out — {why[0]}")
            n = sum(r["n"] for r in reps)
            if n == 0:
                raise NotFinal(f"set {sid}: no molecule in any of its {len(fields)} fields")
            placed = [r for r in reps if r["corner"] is not None]
            corner_um = np.array([r["corner"] if r["corner"] is not None else [np.nan, np.nan] for r in reps])
            origin = np.nanmin(corner_um, 0)
            corner_um = np.where(np.isnan(corner_um), origin, corner_um)
            px = sc["px"]
            # a field's width in the decoder's pixels, rounded up to a hundred (3,000 on the lab's scopes)
            w = float(np.ceil(max(r["extent"] for r in placed) / 100.0) * 100) if sc["pixels"] else \
                float(np.ceil(max(r["extent"] for r in placed)))
            pos = ((corner_um - origin) / px).astype(np.float32)
            built = [t for t, r in zip(tasks, reps) if r["n"]]
            width = max(np.load(t["out_genes"], mmap_mode="r").dtype.itemsize for t in built)

            def spots():
                for t in built:
                    a = np.load(t["out_spots"])
                    a[:, 1] = (a[:, 1] - origin[0]) / px
                    a[:, 2] = (a[:, 2] - origin[1]) / px
                    yield a

            part = work / "final_spots" / f".spots_final_set{sid}.npz"
            with zipfile.ZipFile(part, "w", zipfile.ZIP_STORED, allowZip64=True) as z:
                _write_member(z, "XF", spots(), np.float32, 5, n)
                _write_member(z, "genes", (np.load(t["out_genes"]) for t in built), f"S{width}", None, n)
                planes = 1.0 + max(float(np.load(t["out_spots"], mmap_mode="r")[:, 0].max()) for t in built)
                for key, val in {"pix_size": np.array([sc["z_step"], px, px]),
                                 "fov_size": np.array([np.ceil(planes), w, w], float),
                                 "pos_fovs_pix": pos,
                                 "fovs": np.array([f"set{sid}--{f}" for f in fields])}.items():
                    with z.open(f"{key}.npy", "w") as fh:
                        np.lib.format.write_array(fh, val, allow_pickle=False)
            # cells: every field's parts joined by id
            cell_ids = np.unique(np.concatenate([r["pairs"]["cell"] for r in reps if r["pairs"]] +
                                                [r["mol"]["cell"] for r in reps] +
                                                [r["info"][:, 0].astype(np.int64) for r in reps if len(r["info"])]
                                                or [np.zeros(0, np.int64)]))
            panel = sorted({g for r in reps if r["pairs"] for g in np.unique(r["pairs"]["gene"])},
                           key=lambda g: (g.lower().startswith(rm.BLANK_PREFIX), g))
            gi = {g: k for k, g in enumerate(panel)}
            counts = np.zeros((len(cell_ids), len(panel)), np.uint32)
            msum, mnum = np.zeros((len(cell_ids), 3)), np.zeros(len(cell_ids))
            wsum, wnum = np.zeros((len(cell_ids), 3)), np.zeros(len(cell_ids))
            vol, nuc = np.zeros(len(cell_ids)), np.full(len(cell_ids), np.nan)
            for r in reps:
                if r["pairs"]:
                    rows = np.searchsorted(cell_ids, r["pairs"]["cell"])
                    np.add.at(counts, (rows, np.array([gi[g] for g in r["pairs"]["gene"]], np.int64)),
                              r["pairs"]["n"].astype(np.uint32))
                if len(r["mol"]["cell"]):
                    rows = np.searchsorted(cell_ids, r["mol"]["cell"])
                    np.add.at(msum, rows, r["mol"]["sum"])
                    np.add.at(mnum, rows, r["mol"]["n"])
                if len(r["info"]):
                    rows = np.searchsorted(cell_ids, r["info"][:, 0].astype(np.int64))
                    v = np.nan_to_num(r["info"][:, 4], nan=1.0)
                    v = np.where(v > 0, v, 1.0)
                    np.add.at(wsum, rows, r["info"][:, 1:4] * v[:, None])
                    np.add.at(wnum, rows, v)
                    np.add.at(vol, rows, np.nan_to_num(r["info"][:, 4]))
                    nv = r["info"][:, 5]
                    ok = ~np.isnan(nv)
                    nuc[rows[ok]] = np.nan_to_num(nuc[rows[ok]]) + nv[ok]
            # a cell is where its molecules are, over every group and field: the decoder's own cell
            # rows place one cell differently in each group (Sonia, set 1: up to 7 µm apart, none on
            # the molecules, which agree across groups within a µm) — they are the fallback only
            xum = np.where((mnum > 0)[:, None], msum / np.maximum(mnum, 1)[:, None],
                           wsum / np.maximum(wnum, 1e-12)[:, None])
            xum[:, 1:] -= origin
            np.savez(cells_file, ids=cell_ids, counts=counts, panel=np.array(panel), xum=xum,
                     volume=vol, nucleus_volume=nuc, from_decoder=wnum > 0)
            part.replace(out)
            shutil.rmtree(tmp, ignore_errors=True)
            report["sets"][sid] = {"fields": len(fields), "groups": groups, "molecules": int(n),
                                   "cells": int(len(cell_ids)), "panel": len(panel),
                                   "in_cells": float(sum(r["pairs"]["n"].sum() for r in reps if r["pairs"]) / n),
                                   "px": px, "z_step": sc["z_step"], "field_px": w,
                                   "fields_short": short, "files_unread": unread,
                                   "seconds": round(time.time() - t0)}
            report["left_out"].pop(sid, None)
            report_file.write_text(json.dumps(report, indent=1, default=float) + "\n")
            log(f"set {sid}: {n:,} molecules, {len(cell_ids):,} cells, {len(panel):,} genes and blanks;"
                f" {time.time() - t0:.0f} s")
        except Exception as e:  # noqa: BLE001 — one set's trouble is not the run's
            from raw_merfish_fields import fatal

            if strict or fatal(e):
                raise
            why = str(e) if isinstance(e, NotFinal) else f"{type(e).__name__}: {e}"
            report["left_out"][sid] = why
            report_file.write_text(json.dumps(report, indent=1, default=float) + "\n")
            shutil.rmtree(work / ".final" / f"set{sid}", ignore_errors=True)
            log(f"set {sid}: left out — {why}")
    write_mats(work, [s for s in chosen if s in report["sets"]], log)
    return report


def write_mats(work: Path, sids: list[str], log=print) -> None:
    """Each set's cells into the mats of the fields whose centres are nearest (the overlap
    rule the baseline's reader applies, so each cell is read once), on one panel — every
    chosen set's genes — and the cells' volumes as a CSV for the table."""
    import raw_merfish as rm

    mats = work / "final_mats"
    shutil.rmtree(mats, ignore_errors=True)
    mats.mkdir()
    loaded = {s: dict(np.load(work / ".final" / f"cells_set{s}.npz", allow_pickle=False)) for s in sids}
    panel = sorted({str(g) for d in loaded.values() for g in d["panel"]},
                   key=lambda g: (g.lower().startswith(rm.BLANK_PREFIX), g))
    gi = {g: k for k, g in enumerate(panel)}
    extra = []
    for sid, d in loaded.items():
        with np.load(work / "final_spots" / f"spots_final_set{sid}.npz", allow_pickle=False) as z:
            pix, fov, pos, fovs = z["pix_size"], z["fov_size"], z["pos_fovs_pix"], z["fovs"].astype(str)
        centres = (pos.astype(np.float64) + fov[1:3] / 2.0) * float(pix[1])
        ids, xum = d["ids"], d["xum"]
        cols = np.array([gi[str(g)] for g in d["panel"]], np.int64)
        counts = np.zeros((len(ids), len(panel)), np.uint32)
        counts[:, cols] = d["counts"]
        field = rm.nearest_field(xum[:, 1:3], centres) if len(ids) else np.zeros(0, int)
        names = np.array([f"set{sid}--{i}" for i in ids])
        for k in np.unique(field):
            m = field == k
            np.savez(mats / f"{fovs[k]}{rm.MAT_SUFFIX}", Mcells=names[m], Mgenes=np.array(panel),
                     Mcounts=counts[m], Xum=xum[m].astype(np.float64))
        extra.append({"cell_id": names, "volume_voxels": d["volume"], "nucleus_volume_voxels": d["nucleus_volume"]})
    if extra:
        import pandas as pd

        df = pd.concat([pd.DataFrame(e) for e in extra], ignore_index=True)
        df = df.loc[:, [c for c in df.columns if c == "cell_id" or (df[c].notna().any() and (df[c] > 0).any())]]
        df.to_csv(work / EXTRA_CSV, index=False)
    log(f"cells: {sum(len(d['ids']) for d in loaded.values()):,} in {len(loaded)} set(s), {len(panel):,} genes and blanks")


# ── cell masks: the outlines ─────────────────────────────────────────────
#
# The final spots carry each molecule's cell, not the cell's shape. The decoder's segmentation is
# elsewhere in the run: one 3-D label mask per field (`segm`, z × x × y at a fraction of the field's
# pixels, `shape` the field's full size: the lab's Segmentation2d format, raw_merfish.read_mask). A
# cell's id names its mask: field number × 10^k + label (Sonia: 5200005 is field 052, label 5), so
# a cell split between fields' files has one outline, its own field's. Several segmentations may sit
# in a run (hers: fine3dsegm, fine3dsegmV2, nuclei): the one whose labels the molecules were counted
# in is the one whose own-field molecules lie in or near their label (the lab's rule counts a
# molecule within 2.5 µm of a cell's voxels). Masks are read, never changed; molecules are never
# assigned again.

# Placing one round's mosaic under one field, wall time with --workers auto, writing the image
# included: 0.68 s (HttHuman's full run, 5 rounds × 1,090 fields, 62 min, 2026-12-12) to 1.9 s (its
# set 1 beside another conversion on the same server, 25 min, 2026-12-11). A range, said as one: the
# computer's load decides, and the first estimate (one set alone, 3 min a round) promised 20 min.
SECONDS_PER_MOSAIC_FIELD = (0.7, 2.0)
NEAR_UM = 2.5            # the lab's assignment distance (raw_merfish.ASSIGN_UM)
MASKS_OK = 0.5           # a segmentation is the molecules' when at least this share lie near their label
MASKS_CLOSE = 0.10       # another within this share of the best fits too: the person chooses


def id_base(field_number: int, ids: np.ndarray, numbers=None) -> int | None:
    """10^k such that most of a field's cell ids are field_number · 10^k + label, and nearly all
    name one of the set's fields (`numbers`) — None: not so. Field 0 cannot tell (any k fits)."""
    ids = ids[ids > 0]
    if not len(ids) or field_number == 0:
        return None
    for k in range(3, 8):
        b = 10 ** k
        if np.mean(ids // b == field_number) > 0.5 and (
                numbers is None or np.mean(np.isin(ids // b, list(numbers))) > 0.95):
            return b
    return None


def _mask_kinds(root: Path, fields: list[str], sid: str, skip: set[Path]) -> dict[str, dict[str, Path]]:
    """Folders of per-field files named for this set's fields: {kind: {field: path}}, a kind being
    the name with its field and set taken out (…set1_fine3dsegmV2.npz → …set{K}_fine3dsegmV2.npz)."""
    names = set(fields)
    out: dict[str, dict[str, Path]] = {}
    try:
        dirs = [d for d in sorted(root.iterdir()) if d.is_dir() and not d.name.startswith(".") and d not in skip]
    except OSError:
        return out
    set_re = re.compile(rf"set{sid}(?!\d)")
    for d in dirs:
        peek = _named_any(d, PEEK)
        if not any(n.split("--", 1)[0] in names for n in peek):
            continue
        for n in _named_any(d, None):
            head, _, rest = n.partition("--")
            if head in names and n.endswith(".npz") and set_re.search(rest):
                kind = f"{d.name}/{{field}}--" + set_re.sub("set{K}", rest)
                out.setdefault(kind, {})[head] = d / n
    return out


def _named_any(folder: Path, limit: int | None) -> list[str]:
    out = []
    try:
        with os.scandir(folder) as it:
            for e in it:
                out.append(e.name)
                if limit and len(out) >= limit:
                    break
    except OSError:
        pass
    return out


def _is_mask(path: Path) -> bool:
    try:
        with zipfile.ZipFile(path) as z:
            if "segm.npy" not in z.namelist():
                return False
        with np.load(path, allow_pickle=False) as d:
            m = d["segm"]
            return m.ndim in (2, 3) and m.dtype.kind in "iu"
    except Exception:  # noqa: BLE001 — not a mask
        return False


def _near_share(mask: Path, xf_px: np.ndarray, labels: np.ndarray, px_um: float) -> float:
    """The share of molecules (field pixels x, y) in or within NEAR_UM of their label, in 2-D."""
    from scipy import ndimage

    import raw_merfish as rm

    segm, resc = rm.read_mask(mask)
    flat = segm if segm.ndim == 2 else np.zeros(segm.shape[1:], segm.dtype)
    if segm.ndim == 3:
        for plane in segm:               # the first label met through the planes (labels do not overlap in 2-D much)
            flat = np.where(flat == 0, plane, flat)
    step = float(resc[-1]) * px_um       # µm a mask pixel
    dist, (ii, jj) = ndimage.distance_transform_edt(flat == 0, return_indices=True)
    near = flat[ii, jj]
    near[dist * step > NEAR_UM] = 0
    i = np.clip((xf_px[:, 0] / resc[-2]).astype(int), 0, flat.shape[0] - 1)
    j = np.clip((xf_px[:, 1] / resc[-1]).astype(int), 0, flat.shape[1] - 1)
    return float(np.mean(near[i, j] == labels))


def find_masks(folder: Path, sid: str, log=print, want: str | None = None) -> dict | None:
    """The segmentation the set's molecules were counted in: {"kind", "masks": {field: path},
    "base", "near", "others": {kind: near}} — or None (said why). Read from the run's folders
    beside the version's; one sample field (the set's largest) is read whole. `want`: the one the
    person chose (masks=<kind>) when more than one fits; used if it fits at all."""
    import raw_merfish as rm

    folder = Path(folder)
    fields, files, groups = index_set(folder, sid)
    if not fields:
        return None
    numbered = [f for f in fields if _field_number(f)[0] > 0] or fields     # field 0's ids cannot tell the scheme
    sample = max(numbered, key=lambda f: sum(p.stat().st_size for p in files[f].values()))
    number = _field_number(sample)[0]
    xs, cs = [], []
    for p in files[sample].values():
        with np.load(p, allow_pickle=False) as d:
            h = [str(x) for x in d["header"]]
            if not {COL_X_PX, COL_Y_PX, COL_CELL} <= set(h):
                log(f"set {sid}: no outlines — the molecules carry no field pixels or cell")
                return None
            xf = np.asarray(d["XF"], np.float64)
        xs.append(xf[:, [h.index(COL_X_PX), h.index(COL_Y_PX)]])
        cs.append(xf[:, h.index(COL_CELL)].astype(np.int64))
    xy, cell = np.concatenate(xs), np.concatenate(cs)
    base = id_base(number, cell, {_field_number(f)[0] for f in fields})
    if base is None:
        log(f"set {sid}: no outlines — cell ids do not name a field and a label (field {sample})")
        return None
    own = (cell > 0) & (cell // base == number)
    px = scale(next(iter(files[sample].values())))["px"]
    roots = [folder.parent] + ([folder.parent.parent] if folder.parent.parent != folder.parent else [])
    seen, kinds = set(), {}
    for r in roots:
        for k, m in _mask_kinds(r, fields, sid, {folder}).items():
            if k not in seen and sample in m and _is_mask(m[sample]):
                seen.add(k)
                kinds[k] = m
    if not kinds:
        log(f"set {sid}: no cell masks found beside {folder.name} (per-field files named <field>--…set{sid}… holding"
            " segm): cells without outlines")
        return None
    scores = {k: _near_share(m[sample], xy[own], cell[own] % base, px) for k, m in kinds.items()}
    best = want if want in scores and scores[want] >= MASKS_OK else max(scores, key=scores.get)
    if scores[best] < MASKS_OK:
        log(f"set {sid}: no outlines — no segmentation matches the molecules' cells ("
            + ", ".join(f"{k}: {v:.0%}" for k, v in scores.items()) + f" within {NEAR_UM} µm, field {sample})")
        return None
    m = kinds[best]
    log(f"set {sid}: outlines from {best} ({scores[best]:.0%} of field {sample}'s molecules in or within {NEAR_UM} µm"
        f" of their cell; {len(m)} of {len(fields)} fields have a mask)")
    return {"kind": best, "masks": {f: str(p) for f, p in m.items()}, "base": base, "near": scores[best],
            "others": {k: v for k, v in scores.items() if k != best}, "fields": {f: _field_number(f)[0] for f in fields}}


def cell_masks(folder: Path, work: Path, sids: list[str], log=print,
               want: str | None = None) -> dict[str, tuple[str, int, str]]:
    """Every built cell's mask: {cell name: (mask file, label, its field's name in the baseline)}.
    Kept in the work folder's report (a set's masks are found once; again when `want` — the
    segmentation the person chose — differs from the one found)."""
    work = Path(work)
    report_file = work / "final_report.json"
    report = json.loads(report_file.read_text())
    out: dict[str, tuple[str, int, str]] = {}
    for sid in sids:
        info = report["sets"].get(sid, {})
        if "masks" not in info or (want and (info["masks"] or {}).get("kind") not in (want, None)):
            info["masks"] = find_masks(folder, sid, log, want)
            report_file.write_text(json.dumps(report, indent=1, default=float) + "\n")
        found = info["masks"]
        if not found:
            continue
        by_number = {n: f for f, n in found["fields"].items()}
        with np.load(work / ".final" / f"cells_set{sid}.npz") as d:
            ids = d["ids"]
        b = found["base"]
        for c in ids.tolist():
            f = by_number.get(c // b)
            if f is not None and f in found["masks"]:
                out[f"set{sid}--{c}"] = (found["masks"][f], c % b, f"set{sid}--{f}")
    return out


# ── the check, before converting ─────────────────────────────────────────

SAMPLE_FIELDS = 6           # the sample set's largest fields (where the tissue is), every group read
CELL_CUTS = (5, 10, 20, 40)
# Measured on Sonia's set 1 (156 fields × 6 groups, 21.9 GB of FinalDecodedSpotsFineSegmCorrect read
# over SMB, 538 M molecules, 36,590 cells, 8 workers; RAW-MERFISH 4f): 286 s to the baseline shape,
# 708 s more to the store; 16 GB of work files, a 6.7 GB store, 5.5 GB peak memory. No images, no
# outlines: the field-by-field rates (raw_merfish_fields.RATES) would say three times as long.
RATES = {
    "build_s_per_gb": 13.0,         # the baseline shape, per GB of final-spot files, 8 workers
    "convert_s_per_mmol": 1.35,     # the store from it (molecules' pyramid, table, clusters)
    "work_bytes_per_mol": 32,
    "store_bytes_per_mol": 14,
    "ram_gb_base": 4.0,
    "ram_bytes_per_mol": 4,         # a floor and a little per molecule: the molecules are streamed
}


def _stat_sizes(paths: list[Path]) -> dict[Path, int]:
    """Sizes of many files on a network share: stats in threads (each a round trip)."""
    from concurrent.futures import ThreadPoolExecutor

    def size(p):
        try:
            return p.stat().st_size
        except OSError:
            return 0
    with ThreadPoolExecutor(16) as pool:
        return dict(zip(paths, pool.map(size, paths)))


def _cuts(scores: np.ndarray) -> list[float]:
    """The decoder's own floor and stricter cutoffs, at round values through the scores' range."""
    floor = float(scores.min())
    qs = np.quantile(scores, [0.2, 0.4, 0.6, 0.8])
    out = [floor] + sorted({round(float(np.round(q / 0.05) * 0.05), 2) for q in qs if q > floor + 0.025})
    return out


def find_images(sets: list[str], roots: list[Path], fields: dict[str, int] | None = None) -> list[dict]:
    """The mosaics of these sets in the run's locations (raw_merfish_images.find_mosaics), as
    the check lists them: what each adds to the store, and how long placing takes — `minutes` the
    most it should take, `minutes_low` the least, from the fields of the sets it covers (`fields`:
    set → fields; 156 a set when not known)."""
    from types import SimpleNamespace

    import raw_merfish as rm
    import raw_merfish_images as rmi

    run = SimpleNamespace(root=roots[0], sets=[SimpleNamespace(id=str(k)) for k in sets])
    return [{"folder": m.name, "location": str(next((r for r in roots if m.folder.is_relative_to(r)), m.folder)),
             "path": str(m.folder), "sets": len(m.files), "channels": m.channels, "gb": round(m.gb, 1),
             "store_gb": round(m.gb * rm.MOSAIC_STORE_RATIO, 1),
             **_mosaic_minutes(sum((fields or {}).get(k, 156) for k in m.files))}
            for m in rmi.find_mosaics(run, roots)]


def _mosaic_minutes(fields: int) -> dict:
    lo, hi = SECONDS_PER_MOSAIC_FIELD
    return {"minutes_low": max(1, round(fields * lo / 60)), "minutes": max(1, round(fields * hi / 60))}


def check(path: Path, work: Path, opts: dict | None = None, progress=print) -> dict:
    """What the person hears before a conversion of final spots: the versions (the question
    when there are several), each set's fields and groups, the panel, the score and blank
    codewords at the decoder's cutoff and stricter ones, molecules per cell, and the hours,
    disk and memory converting needs — from the largest fields of one set, read whole, and
    every file's size. Reads only."""
    import raw_merfish as rm
    import raw_merfish_fields as rf

    t0 = time.time()
    opts = opts or {}
    path = Path(path).expanduser().resolve()
    progress(f"{path}: looking for final spots (two levels in)")
    found = versions(path)
    folder, found, ask = pick(path, opts.get("final_spots"), found)
    # not chosen yet: the most complete version (then the newest) stands for the run's size
    look = folder or max(found, key=lambda d: (found[d]["files"], found[d]["newest"]))
    flags: list[str] = []
    questions: list[dict] = []
    vers = [{"version": _rel(d, path), "path": str(d), "files": v["files"],
             "sets": {k: {"fields": s["fields"], "groups": len(s["groups"])} for k, s in v["sets"].items()},
             "newest": time.strftime("%Y-%m-%d", time.localtime(v["newest"]))}
            for d, v in sorted(found.items(), key=lambda kv: -kv[1]["newest"])]
    have = list(found[look]["sets"])
    want = rf._sets_spec(opts.get("sets"), have)
    if not want:
        flags.append(f"no set {opts.get('sets')} in {look.name} (sets: {', '.join(have)})")
        want = have
    elif not opts.get("sets") and opts.get("converted_sets"):
        # a store converted before: the estimate is of the sets it lacks
        want = [k for k in have if k not in [str(x) for x in opts["converted_sets"]]] or have
    sample_set = str(opts.get("set") or want[0])
    if sample_set not in have:
        sample_set = want[0]

    # every file of the chosen sets: its size (the estimate), and which fields lack a group
    progress(f"{look.name}: sizes of sets {', '.join(want)}")
    per_set, files_of = [], {}
    for k in want:
        fields, files, groups = index_set(look, k)
        files_of[k] = (fields, files, groups)
        short = sum(1 for f in fields if len(files[f]) != len(groups))
        per_set.append({"set": k, "fields": len(fields), "groups": len(groups), "fields_short_of_a_group": short})
        if short:
            flags.append(f"set {k}: {short} of {len(fields)} fields lack a group's file (those molecules are missing)")
    sizes = _stat_sizes([p for k in want for f in files_of[k][0] for p in files_of[k][1][f].values()])
    for row in per_set:
        fields, files, _ = files_of[row["set"]]
        row["bytes"] = sum(sizes[p] for f in fields for p in files[f].values())

    # the same field and group in every version: how the versions differ
    if len(found) > 1:
        f0 = files_of[sample_set][0][0]
        g0 = sorted(files_of[sample_set][1][f0])[0]
        for v in vers:
            hit = [n for n in _named(Path(v["path"]), None)
                   if (m := NAME.match(n)) and m["group"] == g0 and m["field"] == f0 and str(int(m["set"])) == sample_set]
            v["molecules_in_one_file"] = int(rm.Member(Path(v["path"]) / hit[0], "XF").shape[0]) if hit else None
        probe = f"set {sample_set}, {f0}, {g0}"
        if ask:
            questions.append(rf.question(
                "final_spots", f"{ask[0].upper()}{ask[1:]}. They are not the same molecules: the file of {probe} holds "
                + "; ".join(f"{v['molecules_in_one_file']:,} in {v['version']}" if v["molecules_in_one_file"] is not None
                            else f"none in {v['version']}" for v in vers)
                + f". The person who decoded the run knows which is final (the sizes below are {_rel(look, path)}'s).",
                {v["version"]: v["files"] for v in vers}, None))

    # the sample: the set's largest fields, every group read
    fields, files, groups = files_of[sample_set]
    by_size = sorted(fields, key=lambda f: -sum(sizes[p] for p in files[f].values()))[:SAMPLE_FIELDS]
    progress(f"set {sample_set}: reading its {len(by_size)} largest fields, {len(groups)} groups each")
    sc_, bl_, cid_, per_group = [], [], [], {}
    read_bytes = 0
    sc0 = scale(next(iter(files[fields[0]].values())))
    has_cells = False
    for f in by_size:
        for grp, p in files[f].items():
            with np.load(p, allow_pickle=False) as d:
                h = [str(x) for x in d["header"]]
                xf = np.asarray(d["XF"], np.float64)
                g = np.asarray(d["genes"]).astype(str)
                has_cells |= "cellinfo" in d.files
            col = {n: i for i, n in enumerate(h)}
            read_bytes += sizes[p]
            blank = np.char.startswith(np.char.lower(g), rm.BLANK_PREFIX)
            sc_.append(xf[:, col[COL_SCORE]] if COL_SCORE in col else np.zeros(len(xf)))
            bl_.append(blank)
            cid_.append(xf[:, col[COL_CELL]].astype(np.int64) if COL_CELL in col else np.zeros(len(xf), np.int64))
            pg = per_group.setdefault(grp, {"genes": set(), "blanks": set()})
            pg["genes"].update(np.unique(g[~blank]).tolist())
            pg["blanks"].update(np.unique(g[blank]).tolist())
    sc = np.concatenate(sc_) if sc_ else np.zeros(0)
    bl = np.concatenate(bl_) if bl_ else np.zeros(0, bool)
    cid = np.concatenate(cid_) if cid_ else np.zeros(0, np.int64)
    if not len(sc):
        raise NotFinal(f"set {sample_set}: its largest fields hold no molecule")
    genes = set().union(*(v["genes"] for v in per_group.values()))
    blanks = set().union(*(v["blanks"] for v in per_group.values()))
    scored = COL_SCORE in h and np.ptp(sc) > 0
    cut = opts.get("score")
    rows = []
    if scored:
        for c in _cuts(sc):
            k = sc >= c
            rows.append({"cutoff": round(c, 3), "molecules_kept": float(k.mean()),
                         "blank_share_of_kept": float(bl[k].mean()) if k.any() else 0.0})
        questions.append(rf.question(
            "score", f"Score cutoff: the decoder kept molecules scoring ≥ {sc.min():.2f} (its own cutoff; nothing below"
            f" is in the files, so it cannot be loosened). Blank codewords, which only noise decodes to, are"
            f" {bl.mean():.1%} of them. Stricter: "
            + "; ".join(f"≥ {r['cutoff']:.2f} keeps {r['molecules_kept']:.0%}, {r['blank_share_of_kept']:.1%} blanks"
                        for r in rows[1:])
            + ". Suggested: keep the decoder's (its author chose it; a stricter cut drops real molecules too).",
            [str(r["cutoff"]) for r in rows], "keep"))
    kept = float((sc >= cut).mean()) if (scored and cut is not None) else 1.0

    # molecules per cell (ids are the set's own: a cell's parts in the sample fields are joined)
    cells = {"segmented": bool((cid > 0).any()), "in_cells": float((cid > 0).mean())}
    if cells["segmented"]:
        per = np.bincount(np.unique(cid[cid > 0], return_inverse=True)[1])
        cells.update(sampled=int(len(per)), median=float(np.median(per)),
                     cutoffs=[{"cutoff": c, "cells_left_out": float((per < c).mean()),
                               "molecules_left_out": float(per[per < c].sum() / per.sum())} for c in CELL_CUTS],
                     note="cells reaching beyond the sampled fields count only their molecules inside them")
        if cells["in_cells"] < 0.3:
            flags.append(f"only {cells['in_cells']:.0%} of molecules are in a cell (set {sample_set}'s largest fields)")
    else:
        flags.append("the molecules are not assigned to cells (no cell_id): molecules only, no cell table")
    if bl.mean() > 0.10:
        flags.append(f"blank codewords are {bl.mean():.0%} of the molecules at the decoder's cutoff (set {sample_set}'s"
                     " largest fields): a noisy decode, or a loose cutoff")

    # the cells' outlines: the run's own segmentation, the one the molecules were counted in
    outlines = None
    if cells["segmented"] and opts.get("masks") != "none":
        progress(f"set {sample_set}: looking for the cells' masks beside {look.name}")
        said = []
        found_masks = find_masks(look, sample_set, said.append, opts.get("masks"))
        if found_masks:
            outlines = {"from": found_masks["kind"], "near": found_masks["near"], "others": found_masks["others"],
                        "fields_with_mask": len(found_masks["masks"]), "fields": len(files_of[sample_set][0])}
            # two segmentations both fit the molecules (hers: nuclei and whole cells): the person says
            close = sorted((k for k, v in found_masks["others"].items()
                            if v >= MASKS_OK and v >= found_masks["near"] - MASKS_CLOSE), key=found_masks["others"].get,
                           reverse=True)
            if close and not opts.get("masks"):
                kinds = [found_masks["kind"], *close]
                questions.append(rf.question(
                    "masks", "Cell outlines: more than one segmentation in the run fits the molecules — "
                    + "; ".join(f"{k} ({(found_masks['near'] if k == kinds[0] else found_masks['others'][k]):.0%} of the"
                                f" sampled molecules in or within {NEAR_UM} µm of their cell)" for k in kinds)
                    + f". The first fits best, so is likely the one they were counted in. Which draws the outlines"
                    " (masks=<name>; \"none\" for no outlines)?", kinds, kinds[0]))
        else:
            flags.append(f"cells without outlines: {said[-1].split(' — ', 1)[-1] if said else 'no masks found'}")

    # the run's other locations (the same folder on the shares beside it, and any named) and
    # the mosaics in all of them: placed under the cells like any run's (raw_merfish_images)
    progress(f"{path.name}: looking for the run's other locations and its mosaics")
    silent: list[str] = []
    where = rm.locations(path, opts.get("also") or (), silent=silent)
    if silent:
        flags.append(f"{len(silent)} share(s) beside {path.parent} did not answer, so were not searched for"
                     f" this run's other folders: {', '.join(silent[:6])}")
    mosaics = find_images(want, where, {r["set"]: r["fields"] for r in per_set})
    images = {"locations": [str(p) for p in where], "mosaics": mosaics}
    if mosaics:
        n_ch = sum(len(m["channels"]) for m in mosaics)
        questions.append(rf.question(
            "mosaics", f"Images: {len(mosaics)} round(s) of mosaics (stitched images) in "
            f"{len({m['location'] for m in mosaics})} location(s) — "
            + "; ".join(f"{m['folder']} ({m['sets']} sets, {', '.join(m['channels'])}, {m['gb']} GB)" for m in mosaics)
            + f". By default all are placed under the cells, field by field ({n_ch} channels; the viewer shows up to 8"
            " at once) — about " + f"{sum(m['store_gb'] for m in mosaics):.0f} GB more in the store. Which to place"
            " (mosaics=[…]; none: mosaics=[])?", [m["folder"] for m in mosaics], "all"))
    else:
        images["note"] = f"no mosaics in {', '.join(str(p) for p in where)}"

    res = rf.resources(Path(opts.get("output") or work))
    per_byte = len(sc) / max(read_bytes, 1)

    def cost(sel: list[str]) -> dict:
        b = sum(r["bytes"] for r in per_set if r["set"] in sel)
        mol = b * per_byte * kept
        # reading over the network stops paying past 8 workers: counted at most 8
        build_s = RATES["build_s_per_gb"] * b / 2**30 * 8 / max(1, min(res["workers"], 8))
        conv_s = RATES["convert_s_per_mmol"] * mol / 1e6
        return {"molecules": int(mol), "hours": round((build_s + conv_s) / 3600, 1), "gb_read": round(b / 2**30, 1),
                "work_gb": round(mol * RATES["work_bytes_per_mol"] / 2**30, 1),
                "store_gb": round(mol * RATES["store_bytes_per_mol"] / 2**30, 1),
                "memory_gb": round(RATES["ram_gb_base"] + mol * RATES["ram_bytes_per_mol"] / 2**30, 1),
                "workers": res["workers"]}
    est = cost(want)
    if est["memory_gb"] > (res["memory_free_gb"] or 1e9):
        flags.append(f"the conversion may need about {est['memory_gb']} GB of memory; {res['memory_free_gb']} GB is free now")
    if est["work_gb"] + est["store_gb"] > res["disk_free_gb"]:
        flags.append(f"about {est['work_gb'] + est['store_gb']:.0f} GB is needed and {res['disk_free_gb']} GB is free"
                     " where the output goes")
    for r in per_set:
        r["molecules_estimated"] = int(r["bytes"] * per_byte * kept)
    return {
        "layout": "final_spots", "run": str(path), "version": _rel(look, path), "version_path": str(look),
        "version_chosen": folder is not None, "versions": vers, "per_set": per_set, "sets_estimated": want,
        "flags": flags, "questions": questions,
        "panel": {"genes": len(genes), "blanks": len(blanks), "groups": len(per_group),
                  "per_group": {k: {"genes": len(v["genes"]), "blanks": len(v["blanks"])} for k, v in sorted(per_group.items())}},
        "sample": {"set": sample_set, "fields": by_size, "molecules": int(len(sc)), "blank_share": float(bl.mean())},
        "score": {"floor": float(sc.min()), "cutoffs": rows, "cut": cut, "scored": bool(scored)},
        "cells": cells, "outlines": outlines, "frame": {"um_per_px": sc0["px"], "z_step_um": sc0["z_step"], "pixels": sc0["pixels"]},
        "images": images,
        "estimate": est, "estimate_first_two": cost(want[:2]) if len(want) > 2 else None,
        "resources": res, "plots": {}, "seconds": round(time.time() - t0),
    }


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("path", type=Path)
    ap.add_argument("--work", type=Path, help="build the baseline shape here")
    ap.add_argument("--version", help="which folder of final spots")
    ap.add_argument("--sets")
    ap.add_argument("--workers", default="auto")
    a = ap.parse_args()
    if not a.work:
        print(json.dumps({str(k): v for k, v in versions(a.path).items()}, indent=1, default=str))
        sys.exit(0)
    import meyes_common

    chosen, found, ask = pick(a.path, a.version)
    if ask:
        print(f"error: unanswered: {ask}")
        sys.exit(3)
    build(chosen, a.work, sets=a.sets.split(",") if a.sets else None, workers=meyes_common.resolve_workers(a.workers))

"""scripts/raw_merfish_final.py (through scripts/prepare.py): a decoder's final spots — one
file per field, decode group and set, molecules already placed in µm, de-duplicated and
assigned to cells — become one store, on a small run shaped like Sonia's
(HttHuman_Snonia__08_03_2023: FinalDecodedSpots…/saveDecodedFinalV2--MERFISH_Analysis_group<g>--
Conv_zscan__<field>--_set<K>.npz)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import prepare  # noqa: E402
import raw_merfish_final as rmf  # noqa: E402

PX, Z_STEP, W_PX = 0.10833, 0.4, 1000          # µm a pixel, µm a plane, a field's width in pixels
STEP_UM = 90.0                                  # fields 108 µm wide, 90 µm apart: 18 µm overlaps
GROUPS = {"MERFISH_Analysis_group1": ["ACTB", "GAD1", "NRGN"], "MERFISH_Analysis_group2": ["HTT", "SST", "APOE"]}
BLANKS = ["blank0000", "blank0001"]             # the same names in every group, as hers
HEADER = ["z", "x", "y", "abs_brightness", "score", "cell_id", "ifov", "iset", "z_um_abs", "x_um_abs", "y_um_abs"]
HEADER_CELLS = ["cell_id", "volm", "zc", "xc", "yc", "z_um_abs", "x_um_abs", "y_um_abs"]


def quiet(*_):
    pass


def make_final(root: Path, version: str = "FinalDecodedSpotsFineSegmCorrect", sets=("1", "2"),
               seed: int = 3, drop: tuple | None = None, masks: bool = False) -> dict:
    """A run of final spots: per set a 2 × 2 grid of overlapping fields, each molecule kept in
    the field whose centre is nearest (as the decoder leaves them), cells of a few µm whose
    molecules carry their id — field number × 100000 + label, as hers — some cells straddle two
    fields. `masks`: the run's segmentation beside it (her FineSegmentation/…_fine3dsegmV2.npz:
    each cell a disk in its own field's mask) and a decoy (…_fine3dsegm.npz, labels shuffled).
    Returns the truth."""
    from scipy.spatial import cKDTree

    rng = np.random.default_rng(seed)
    out = root / version
    out.mkdir(parents=True, exist_ok=True)
    truth = {"cells": {}, "counts": {}, "centre": {}, "molecules": 0, "non_blank": 0, "origin": {}}
    w_um = W_PX * PX
    for k, sid in enumerate(sets):
        origin = np.array([3000.0 + 50 * k, 600.0 + 20 * k])
        corners = origin + np.array([[0, 0], [STEP_UM, 0], [0, STEP_UM], [STEP_UM, STEP_UM]])
        centres = corners + w_um / 2
        truth["origin"][sid] = origin
        # cells: some at the seams between fields
        where = [origin + [20, 20], origin + [STEP_UM + 5, 40], origin + [100, STEP_UM + 4], origin + [60, 150],
                 origin + [150, 150], origin + [STEP_UM + 1, STEP_UM + 1]]
        owner = cKDTree(centres).query(np.array(where), p=np.inf)[1]
        cells = {int(o) * 100000 + lab: c for lab, (o, c) in enumerate(zip(owner, where), 1)}
        cid = np.array(list(cells))
        truth.setdefault("where", {}).update({f"set{sid}--{i}": c for i, c in cells.items()})
        if masks:
            seg = root / "FineSegmentation"
            seg.mkdir(parents=True, exist_ok=True)
            yy, xx = np.mgrid[0:W_PX // 3, 0:W_PX // 3]
            for f, corner in enumerate(corners):
                m = np.zeros((4, W_PX // 3, W_PX // 3), np.uint16)
                for i, c in cells.items():
                    if i // 100000 == f:
                        ci, cj = (c - corner) / PX / 3          # mask axis 1 is x, axis 2 is y
                        m[:, (xx - cj) ** 2 + (yy - ci) ** 2 <= (3.0 / PX / 3) ** 2] = i % 100000
                shape = np.array([4, W_PX, W_PX], np.int32)
                np.savez_compressed(seg / f"Conv_zscan__{f:03d}--P1__HTT__set{sid}_fine3dsegmV2.npz", segm=m, shape=shape)
                decoy = np.where(m > 0, (m % 6) + 1, 0).astype(np.uint16)
                np.savez_compressed(seg / f"Conv_zscan__{f:03d}--P1__HTT__set{sid}_fine3dsegm.npz", segm=decoy, shape=shape)
        cxy = np.array(list(cells.values()))
        tree = cKDTree(cxy)
        for f, corner in enumerate(corners):
            for g, (group, panel) in enumerate(GROUPS.items()):
                if drop == (sid, f, group):
                    continue
                n = 2500
                local = rng.uniform(0, W_PX, (n, 2))
                xy = corner + local * PX
                # the decoder's overlap rule: a molecule stays with its nearest field centre
                own = cKDTree(centres).query(xy, p=np.inf)[1] == f
                # and molecules near a cell centre are made dense, so every cell holds some
                local, xy = local[own], xy[own]
                extra = cxy[rng.integers(0, len(cxy), 300)] + rng.normal(0, 1.2, (300, 2))
                extra = extra[cKDTree(centres).query(extra, p=np.inf)[1] == f]
                xy = np.r_[xy, extra]
                local = np.r_[local, (extra - corner) / PX]
                m = len(xy)
                z = rng.uniform(0, 30, m)
                d, j = tree.query(xy)
                cell = np.where(d < 3.0, cid[j], 0)
                names = np.array(panel + BLANKS)
                genes = names[rng.integers(0, len(names), m)]
                score = rng.uniform(-0.7, -0.01, m)
                XF = np.c_[z, local, rng.uniform(1e3, 5e4, m), score, cell, np.full(m, f), np.full(m, int(sid)),
                           z * Z_STEP, xy].astype(np.float32)
                # its cells: every cell with molecules here, its volume its molecules; placed, as hers,
                # a few µm off and differently in each group (so never read for where a cell is)
                ids, nums = np.unique(cell[cell > 0], return_counts=True)
                info = np.array([[i, v, 10, 0, 0, 5.0, *(cells[i] + [6.0 * g, -3.0])] for i, v in zip(ids, nums)],
                                np.float32).reshape(-1, len(HEADER_CELLS))
                np.savez_compressed(out / f"saveDecodedFinalV2--{group}--Conv_zscan__{f:03d}--_set{sid}.npz",
                                    XF=XF, genes=genes, header=np.array(HEADER), cellinfo=info,
                                    header_cells=np.array(HEADER_CELLS))
                truth["molecules"] += m
                truth["non_blank"] += int((~np.char.startswith(genes.astype(str), "blank")).sum())
                for i, gname, p in zip(cell[cell > 0], genes[cell > 0], XF[cell > 0][:, 9:11].astype(float)):
                    key = f"set{sid}--{int(i)}"
                    truth["counts"].setdefault(key, {}).setdefault(str(gname), 0)
                    truth["counts"][key][str(gname)] += 1
                    s = truth["centre"].setdefault(key, np.zeros(3))
                    s += [p[0], p[1], 1]
        truth["cells"][sid] = sorted(k for k in truth["counts"] if k.startswith(f"set{sid}--"))
    # a cell is where its molecules are (every group, every field)
    truth["centre"] = {k: v[:2] / v[2] for k, v in truth["centre"].items()}
    return truth


def table(store: Path):
    import anndata as ad

    return ad.read_zarr(store / "tables" / "table")


def test_recognised_by_what_the_files_hold(tmp_path):
    make_final(tmp_path / "run", sets=("1",))
    assert prepare.recognise(tmp_path / "run") == "merfish_final"
    assert prepare.recognise(tmp_path / "run" / "FinalDecodedSpotsFineSegmCorrect") == "merfish_final"
    # a file named like one but holding something else is not
    other = tmp_path / "other"
    other.mkdir()
    np.savez(other / "saveDecodedFinalV2--g1--Conv_zscan__000--_set1.npz", XF=np.zeros((3, 3)),
             genes=np.array(["a", "b", "c"]), header=np.array(["z", "x", "y"]))
    assert not rmf.looks_like(other)
    sc = rmf.scale(next((tmp_path / "run" / "FinalDecodedSpotsFineSegmCorrect").glob("*.npz")))
    assert sc["pixels"] and abs(sc["px"] - PX) < 1e-5 and abs(sc["z_step"] - Z_STEP) < 1e-5


def test_final_spots_become_one_store(tmp_path):
    truth = make_final(tmp_path / "run")
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=lines.append) == 0
    store = tmp_path / "out" / "run.zarr"
    t = table(store)
    # one row per cell, its parts joined over fields and groups
    expected = sorted(truth["counts"])
    assert sorted(t.obs_names) == expected
    assert sorted(t.var_names) == sorted(g for p in GROUPS.values() for g in p)    # blanks out of X
    X = t[expected].X.toarray() if hasattr(t.X, "toarray") else np.asarray(t[expected].X)
    for r, name in enumerate(expected):
        for c, gname in enumerate(t.var_names):
            assert X[r, c] == truth["counts"][name].get(gname, 0), (name, gname)
        blanks = sum(v for g, v in truth["counts"][name].items() if g.startswith("blank"))
        assert t.obs.loc[name, "n_blank"] == blanks
    # every molecule but the blanks drawn
    import zarr

    assert int(zarr.open_group(store / "points" / "molecules", mode="r").attrs["points:n_points"]) == truth["non_blank"]
    # each cell at its molecules' mean (not the files' cell rows, set off per group), in its set's frame (origin: the lowest field corner), y flipped onto the grid
    shifts = {s["section"]: s for s in json.loads(t.uns["merfisheyes_sections"])}
    for name, (x, y), sec in zip(t.obs_names, t.obsm["spatial"], t.obs["section"]):
        cx, cy = truth["centre"][name] - truth["origin"][str(sec)]
        sh = shifts[str(sec)]
        assert abs(x - (cx + sh["dx"])) < 0.01 and abs(y - (sh["dy"] - cy)) < 0.01, name
    # the cells' volumes, summed over their parts
    assert "volume_voxels" in t.obs and (t.obs["volume_voxels"] > 0).all()
    rec = json.loads((tmp_path / "out" / ".merfisheyes-source.json").read_text()) \
        if (tmp_path / "out" / ".merfisheyes-source.json").exists() else None
    stats = json.loads((tmp_path / "out" / "stats.json").read_text())
    assert stats["input"] == "merfish_final" and stats["cells"] == len(expected)
    assert rec is None or rec.get("layout") == "final_spots"


def test_several_versions_are_asked(tmp_path):
    make_final(tmp_path / "run", sets=("1",))
    make_final(tmp_path / "run", version="final_spots4", sets=("1",), seed=9)
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=lines.append) == 3
    asked = " ".join(str(m) for m in lines)
    assert "unanswered" in asked and "FinalDecodedSpotsFineSegmCorrect" in asked and "final_spots4" in asked
    assert prepare.prepare(tmp_path / "run", tmp_path / "out2", name="run", log=quiet,
                           fields={"final_spots": "final_spots4"}) == 0


def test_a_field_without_a_group_still_converts(tmp_path):
    """Never stops to ask: a field lacking one group's file keeps its other groups (said)."""
    make_final(tmp_path / "run", sets=("1",), drop=("1", 2, "MERFISH_Analysis_group2"))
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=lines.append) == 0
    assert any("lack a group" in str(m) for m in lines)


def test_a_set_built_before_is_kept(tmp_path):
    make_final(tmp_path / "run", sets=("1", "2"))
    work = tmp_path / "work"
    folder = tmp_path / "run" / "FinalDecodedSpotsFineSegmCorrect"
    rmf.build(folder, work, sets=["1"], workers=1, log=quiet)
    lines = []
    rep = rmf.build(folder, work, sets=["1", "2"], workers=1, log=lines.append)
    assert "set 1: written before" in lines and set(rep["sets"]) == {"1", "2"}
    # the cells of both sets, each once, on one panel
    import raw_merfish as rm

    run = rm.detect(work)
    panel, fields, problems = rm.read_cells(run, progress=quiet)
    assert not problems
    kept = [n for f in fields for n, k in zip(f.cells, f.keep) if k]
    assert len(kept) == len(set(kept))
    assert set(panel) == {g for p in GROUPS.values() for g in p} | set(BLANKS)


@pytest.mark.parametrize("bad", ["rotated"])
def test_pixels_that_are_not_a_scale_are_refused(tmp_path, bad):
    out = tmp_path / "v"
    out.mkdir()
    n = 50
    rng = np.random.default_rng(0)
    local = rng.uniform(0, 1000, (n, 2))
    xy = np.c_[local[:, 1], local[:, 0]] * PX     # x_um follows y: turned
    XF = np.c_[np.zeros(n), local, np.zeros((n, 5)), np.zeros(n), xy].astype(np.float32)
    f = out / "saveDecodedFinalV2--g1--Conv_zscan__000--_set1.npz"
    np.savez(f, XF=XF, genes=np.array(["A"] * n), header=np.array(HEADER))
    with pytest.raises(rmf.NotFinal, match="not a plain scale"):
        rmf.scale(f)


def test_a_stricter_score_cutoff_is_applied_and_rebuilds(tmp_path):
    make_final(tmp_path / "run", sets=("1",))
    folder = tmp_path / "run" / "FinalDecodedSpotsFineSegmCorrect"
    work = tmp_path / "work"
    every = rmf.build(folder, work, workers=1, log=quiet)["sets"]["1"]["molecules"]
    lines = []
    strict = rmf.build(folder, work, workers=1, cut=-0.3, log=lines.append)["sets"]["1"]["molecules"]
    assert any("built again" in l for l in lines)          # another cutoff: not the set built before
    with np.load(work / "final_spots" / "spots_final_set1.npz") as d:
        assert d["XF"][:, 3].min() >= -0.3 and len(d["XF"]) == strict
    assert 0.3 * every < strict < 0.6 * every              # scores uniform in [-0.7, -0.01]


def check(path, **opts):
    import raw_merfish as rm

    out = path.parent / "check.json"
    args = path.parent / "args.json"
    args.write_text(json.dumps(opts))
    assert rm.main(["check", "--run", str(path), "--work", str(path.parent / "chk"), "--args", str(args),
                    "--out", str(out)]) == 0
    return json.loads(out.read_text())


def test_the_check_reads_final_spots(tmp_path):
    make_final(tmp_path / "run", sets=("1", "2"))
    make_final(tmp_path / "run", version="final_spots4", sets=("1",), seed=9)
    r = check(tmp_path / "run")
    assert r["layout"] == "final_spots" and not r["version_chosen"]
    # two versions: which one is the person's question, with the same file's molecules in each
    q = {x["key"]: x for x in r["questions"]}
    assert "final_spots" in q and "FinalDecodedSpotsFineSegmCorrect" in q["final_spots"]["text"]
    assert all(v["molecules_in_one_file"] for v in r["versions"])
    # the most complete version stands for the run's size
    assert r["version"] == "FinalDecodedSpotsFineSegmCorrect" and [p["set"] for p in r["per_set"]] == ["1", "2"]
    assert r["panel"]["genes"] == 6 and r["panel"]["blanks"] == 2 and r["panel"]["groups"] == 2
    # the decoder's cutoff is the floor; stricter ones keep less, the suggestion keeps the decoder's
    rows = r["score"]["cutoffs"]
    assert rows[0]["molecules_kept"] == 1.0 and all(a["molecules_kept"] > b["molecules_kept"] for a, b in zip(rows, rows[1:]))
    assert q["score"]["suggest"] == "keep"
    assert r["cells"]["segmented"] and r["estimate"]["molecules"] > 0
    # chosen: no version question, and its own sets
    r = check(tmp_path / "run", final_spots="final_spots4", sets="1")
    assert r["version_chosen"] and r["version"] == "final_spots4"
    assert "final_spots" not in {x["key"] for x in r["questions"]} and [p["set"] for p in r["per_set"]] == ["1"]


def test_the_check_reads_a_version_named_final_spots(tmp_path):
    # Sonia's HttHuman_Snonia__09_07_2023 holds final_spots/ beside final_spots2–4: a version of
    # final spots, not the baseline's folder of placed spots — the run is checked as final spots
    make_final(tmp_path / "run", version="final_spots", sets=("1",))
    make_final(tmp_path / "run", version="final_spots4", sets=("1",), seed=9)
    r = check(tmp_path / "run")
    assert r["layout"] == "final_spots"
    assert {v["version"] for v in r["versions"]} == {"final_spots", "final_spots4"}


def test_the_check_of_a_store_converted_from_final_spots(tmp_path):
    make_final(tmp_path / "run", sets=("1", "2"))
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", sets=["1"], log=quiet) == 0
    r = check(tmp_path / "out" / "run.zarr")
    assert r["layout"] == "final_spots" and r["converted"]["sets"] == ["1"] and r["new_sets"] == ["2"]
    assert [p["set"] for p in r["per_set"]] == ["2"]           # the estimate is of the set it lacks
    assert r["converted"]["answers"]["work"]


def test_outlines_come_from_the_runs_own_segmentation(tmp_path):
    truth = make_final(tmp_path / "run", sets=("1", "2"), masks=True)
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=lines.append) == 0
    said = "\n".join(lines)
    assert "outlines from FineSegmentation/{field}--P1__HTT__set{K}_fine3dsegmV2.npz" in said, said
    import geopandas as gpd
    import spatialdata as sd

    # the outlines are tiled (RFC 4 draft), which spatialdata 0.8 cannot read: read them as GeoParquet
    store = tmp_path / "out" / "run.zarr"
    t = sd.read_zarr(store, selection=("tables",)).tables["table"]
    shapes = gpd.read_parquet(store / "shapes" / "cell_boundaries" / "spatial" / "shapes.parquet")
    assert isinstance(shapes, gpd.GeoDataFrame) and sorted(shapes.index) == sorted(truth["counts"])
    # each outline a disk around its cell, the cell (its molecules' mean) inside it
    for name in shapes.index:
        poly = shapes.geometry[name]
        assert 20 < poly.area < 36, (name, poly.area)           # π · 3² ≈ 28 µm²
        x, y = t[name].obsm["spatial"][0][:2]
        assert poly.distance(gpd.points_from_xy([x], [y])[0]) < 1.0, name
    # her counts kept: no molecule assigned again by the masks
    X = t[sorted(truth["counts"])].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    for r, name in enumerate(sorted(truth["counts"])):
        for c, g in enumerate(t.var_names):
            assert X[r, c] == truth["counts"][name].get(g, 0)
    rec = json.loads((tmp_path / "out" / "run.zarr" / "zarr.json").read_text())["attributes"]
    assert any("fine3dsegmV2" in k for k in json.dumps(rec).split('"'))


def test_without_masks_there_are_no_outlines(tmp_path):
    make_final(tmp_path / "run", sets=("1",))
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=lines.append) == 0
    assert any("no cell masks found" in l for l in lines)
    assert not (tmp_path / "out" / "run.zarr" / "shapes").exists()


def test_the_check_says_where_the_outlines_come_from(tmp_path):
    make_final(tmp_path / "run", sets=("1",), masks=True)
    r = check(tmp_path / "run")
    assert r["outlines"]["from"].endswith("_fine3dsegmV2.npz") and r["outlines"]["near"] > 0.9
    assert r["outlines"]["fields_with_mask"] == 4
    make_final(tmp_path / "bare", sets=("1",))
    r = check(tmp_path / "bare")
    assert r["outlines"] is None and any("cells without outlines" in f for f in r["flags"])


def test_the_check_lists_mosaics_in_every_location_of_the_run(tmp_path):
    """Her run: spots on one share, mosaics on others (<round>__set<K>_col<c>.tiff) — each round
    listed, and asked about; the default is all."""
    make_final(tmp_path / "Papaya2" / "run", sets=("1",))
    other = tmp_path / "Papaya1" / "run" / "mosaics"
    other.mkdir(parents=True)
    for n in ("A1_Htt_Nup98__set1_col0.tiff", "A1_Htt_Nup98__set1_col1.tiff", "A1_Htt_Nup98__set1_col0_annot.png",
              "H24_MER2col__set1_col0.tiff", "H24_MER2col__set3_col0.tiff"):
        (other / n).write_bytes(b"x")
    r = rmf.check(tmp_path / "Papaya2" / "run", tmp_path / "work", {"also": [str(other.parent)]}, progress=lambda *_: None)
    assert r["images"]["locations"] == [str(tmp_path / "Papaya2" / "run"), str(other.parent)]
    got = {m["folder"]: m for m in r["images"]["mosaics"]}
    assert sorted(got) == ["A1_Htt_Nup98", "H24_MER2col"] and got["A1_Htt_Nup98"]["channels"] == ["col0", "col1"]
    q = next(q for q in r["questions"] if q["key"] == "mosaics")
    assert q["suggest"] == "all" and "A1_Htt_Nup98" in q["text"]
    bare = rmf.check(tmp_path / "Papaya2" / "run", tmp_path / "work", {}, progress=lambda *_: None)
    assert bare["images"]["mosaics"] == [] and "no mosaics" in bare["images"]["note"]


def test_keep_z_gives_every_molecule_its_depth(tmp_path):
    """--keep-z: the molecules are 3-D, each at its z_um_abs (the decoder's plane × its z step)."""
    import points_zarr as pz

    make_final(tmp_path / "run", sets=("1",))
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", keep_z=True, log=lambda *_: None) == 0
    el = tmp_path / "out" / "run.zarr" / "points" / "molecules"
    _, attrs = pz.open_element(el)
    assert attrs["axes"] == ["x", "y", "z"]
    gene = next(iter(GROUPS.values()))[0]
    want = []
    for f in sorted((tmp_path / "run" / "FinalDecodedSpotsFineSegmCorrect").glob("*.npz")):
        with np.load(f) as d:
            h = list(d["header"])
            want.append(d["XF"][d["genes"].astype(str) == gene][:, h.index("z_um_abs")])
    got = pz.feature_points(el, gene, level=0)
    assert np.allclose(np.sort(got["z"]), np.sort(np.concatenate(want)), atol=0.01)
    rec = json.loads((tmp_path / "out" / "run.zarr" / "zarr.json").read_text())["attributes"]["meyes_conversion"]
    assert rec["keep_z"] is True
    assert json.loads((tmp_path / "out" / "stats.json").read_text())["dims"] == 3


def test_images_added_to_a_store_converted_without_them(tmp_path):
    """The images-only step: everything it needs read from the store's record (the run, its work
    folder, its locations); the store's cells and molecules untouched; the record says so."""
    import tifffile

    import raw_merfish_images as rmi

    make_final(tmp_path / "run", sets=("1",))
    out = tmp_path / "out"
    assert prepare.prepare(tmp_path / "run", out, name="run", images=False, log=lambda *_: None) == 0
    store = out / "run.zarr"
    assert not (store / "images").exists()
    molecules_before = (store / "points" / "molecules" / "zarr.json").read_text()
    other = tmp_path / "share2" / "run" / "mosaics"
    other.mkdir(parents=True)
    tifffile.imwrite(other / "A1_Htt__set1_col0.tiff", np.random.default_rng(1).uniform(0, 1000, (60, 60)).astype(np.float32))
    said = []
    with pytest.raises(SystemExit, match="no mosaics"):
        rmi.add_images(out, log=said.append)                      # not in the run's own folder …
    reports = rmi.add_images(out, also=[other.parent], log=said.append)   # … but in another of its folders
    assert [r["set"] for r in reports] == ["1"]
    assert (store / "images" / "A1_Htt" / "zarr.json").exists()
    assert (store / "points" / "molecules" / "zarr.json").read_text() == molecules_before
    rec = json.loads((store / "zarr.json").read_text())["attributes"]["meyes_conversion"]
    assert rec["images"] == "all" and "images_added_at" in rec
    assert json.loads((out / "stats.json").read_text())["images"] == ["A1_Htt"]
    # its work folder gone: said, nothing written
    import shutil

    shutil.rmtree(rec["work"])
    with pytest.raises(SystemExit, match="work folder .* is gone"):
        rmi.add_images(out, also=[other.parent], log=said.append)


def test_two_segmentations_that_fit_are_the_persons_choice(tmp_path):
    """Hers has nuclei and whole cells: when two fit the molecules, the check asks which draws the
    outlines (the better fit suggested), and the answer is what the conversion uses."""
    import shutil

    make_final(tmp_path / "run", sets=("1",), masks=True)
    for f in list((tmp_path / "run").rglob("*_fine3dsegmV2.npz")):
        shutil.copy(f, f.with_name(f.name.replace("_fine3dsegmV2", "_nuclei")))
    r = check(tmp_path / "run")
    q = {x["key"]: x for x in r["questions"]}
    assert "masks" in q and len(q["masks"]["options"]) == 2, r["questions"]
    other = next(k for k in q["masks"]["options"] if k.endswith("_nuclei.npz"))
    r = check(tmp_path / "run", masks=other)
    assert r["outlines"]["from"] == other and "masks" not in {x["key"] for x in r["questions"]}
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", fields={"masks": other},
                           log=lines.append) == 0
    assert any(l.startswith("set 1: outlines from") and l.split(" (")[0].endswith("_nuclei.npz") for l in lines), lines

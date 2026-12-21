"""scripts/raw_merfish_fields.py: a raw run saved field by field (Sam's layout) brought into the
baseline shape from its raw output — on a run made here from a known truth: fields whose
content is turned ("swap+flipY"), a camera turned 0.4° against the stage, every molecule
decoded three times, low-score noise, and per-field masks."""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

import raw_merfish_fields as rmf  # noqa: E402

W = 200            # pixels across a field
PX = 0.5           # µm per pixel: a field is 100 µm
STEP = 90.0        # µm between neighbouring fields: they overlap by 10 µm
PLANES, COLOURS, Z_STEP = 8, 2, 0.5
TURN = "swap+flipY"
ANGLE = np.radians(0.4)
GENES = [f"Gene{i}" for i in range(20)] + [f"blank{i:04d}" for i in range(1, 6)]
MASK_RESC = 2


def inverse(name: str) -> str:
    p = np.array([[3.0, 7.0], [11.0, 2.0]])
    return next(n for n in rmf.ORIENT if np.allclose(rmf.orient_points(rmf.orient_points(p, name, W), n, W), p))


def xml_text(stage) -> str:
    return f"""<?xml version="1.0" encoding="ISO-8859-1"?>
<settings>
  <acquisition><number_frames type="int">{PLANES * COLOURS}</number_frames>
    <stage_position type="custom">{stage[0]:.2f},{stage[1]:.2f}</stage_position></acquisition>
  <camera1><flip_horizontal type="boolean">True</flip_horizontal><flip_vertical type="boolean">False</flip_vertical>
    <transpose type="boolean">False</transpose><x_pixels type="int">{W}</x_pixels><y_pixels type="int">{W}</y_pixels></camera1>
  <focuslock><z_offsets type="string">0:-4:-{Z_STEP}:{COLOURS}</z_offsets></focuslock>
  <mosaic><obj1 type="custom">40x,1.0,0.0,0.0</obj1><obj3 type="custom">60x,{PX},0,0</obj3></mosaic>
</settings>
"""


def make_fields_run(root: Path, seed=3, stacks: bool = False) -> dict:
    """The truth (global µm in the stage's frame, g) and the run's files: a field at stage S
    holds what lies at local = turn⁻¹(C⁻¹(g + S) / px) within its W × W pixels."""
    rng = np.random.default_rng(seed)
    stage = np.array([(1000 + i * STEP, -2000 + j * STEP) for j in range(3) for i in range(3)])
    lo, hi = (-stage).min(0) - (W - 1) * PX, (-stage).max(0) + (W - 1) * PX   # wide enough
    c, s = np.cos(ANGLE), np.sin(ANGLE)
    C = np.array([[c, -s], [s, c]])
    n = 60_000
    g = rng.uniform(lo, hi, (n, 2))
    z = rng.uniform(0, PLANES - 1, n)
    gene = rng.choice(len(GENES), n, p=np.r_[np.full(20, 0.99 / 20), np.full(5, 0.002)])
    cells = rng.uniform(lo, hi, (400, 2))
    inv = inverse(TURN)
    image = root / "image" / "LIB" / "H1" / "H1_LIB_set1"
    dec = root / "analysis" / "decode_LIB_run" / "decode_LIB_run_set1"
    seg = root / "analysis" / "preprocessing" / "SegmentationCellpose4"
    for d in (image, dec, seg):
        d.mkdir(parents=True)
    (root / "analysis" / "decode_LIB_run_set1").mkdir()   # a stray fragment, as Sam's runs have
    covered = np.zeros(n, bool)
    seen = np.zeros(len(cells), bool)     # a cell in some field's mask
    for f, S in enumerate(stage):
        name = f"Conv_zscan1_{f:03d}"
        (image / f"{name}.xml").write_text(xml_text(S))
        cam = (g + S) @ np.linalg.inv(C).T / PX                   # the camera's view, px
        local = rmf.orient_points(cam, inv, W)
        inside = (local >= 0).all(1) & (local <= W - 1).all(1)
        covered |= inside
        k = np.flatnonzero(inside)
        reps = np.repeat(k, 3)                                     # every molecule decoded three times
        X = np.c_[z[reps], local[reps] + rng.normal(0, 0.03 / PX, (len(reps), 2))]
        score = rng.uniform(-0.3, -0.05, len(reps))
        noise = rng.uniform(0, W - 1, (2000, 2))
        X = np.r_[X, np.c_[rng.uniform(0, PLANES - 1, 2000), noise]]
        codes = np.r_[gene[reps], rng.integers(0, len(GENES), 2000)]
        score = np.r_[score, np.full(2000, -2.0)]
        np.savez(dec / f"decodedNew_{name}.npz", X3d=X, icodesN=codes, gns_names=np.array(GENES),
                 scoreA=score, dist_best=np.zeros(len(score), np.float32))
        # masks: each cell a 2.5 µm disc through every plane, labelled from 1 in this field
        cl = rmf.orient_points((cells + S) @ np.linalg.inv(C).T / PX, inv, W)
        segm = np.zeros((PLANES // 2, W // MASK_RESC, W // MASK_RESC), np.uint16)
        ii, jj = np.mgrid[0:W // MASK_RESC, 0:W // MASK_RESC] * MASK_RESC
        lab = 0
        for k_cell, p in enumerate(cl):
            if (p > 6).all() and (p < W - 7).all():
                lab += 1
                seen[k_cell] = True
                segm[:, np.hypot(ii - p[0], jj - p[1]) * PX <= 2.5] = lab
        np.savez_compressed(seg / f"{name}--H1_set1--dapi_segm.npz", segm=segm,
                            shape=np.array([PLANES, W, W]), z_downsample=2, xy_downsample=MASK_RESC)
        if stacks:   # the raw stack: colours interleaved per plane, the last (DAPI) bright on the cells
            import zarr

            ii, jj = np.mgrid[0:W, 0:W]
            dapi = np.full((W, W), 20, np.uint8)
            for p in cl:
                dapi[np.hypot(ii - p[0], jj - p[1]) * PX <= 2.5] = 120
            a = zarr.open_array(str(image / f"{name}.zarr"), mode="w", shape=(PLANES * COLOURS, W, W),
                                chunks=(1, W, W), dtype="u1", zarr_format=2)
            for z_ in range(PLANES):
                a[z_ * COLOURS] = 40
                a[z_ * COLOURS + 1] = dapi
    return {"g": g[covered], "z": z[covered], "gene": gene[covered], "stage": stage, "C": C,
            "cells": int(seen.sum())}


def test_a_field_by_field_run_is_found_with_its_choices(tmp_path):
    make_fields_run(tmp_path / "run")
    run = rmf.detect(tmp_path / "run")
    assert run.library == "LIB" and [s.id for s in run.sets] == ["1"]
    fs = run.sets[0]
    assert fs.decode_dir.name == "decode_LIB_run_set1" and fs.decode_dir.parent.name == "decode_LIB_run"
    assert fs.mask_dir.name == "SegmentationCellpose4"
    assert run.questions == []          # the 0-file fragment is no choice
    assert len(fs.fields()) == 9


def test_raw_fields_become_the_baseline_and_a_store(tmp_path):
    truth = make_fields_run(tmp_path / "run")
    run = rmf.detect(tmp_path / "run")
    rep = rmf.build(run, tmp_path / "work", cut=-0.5, workers=2, log=lambda *_: None)["sets"]["1"]
    # the orientation, pixel size and camera, found from the overlaps alone
    assert rep["orientation"] == TURN and rep["um_per_px"] == PX
    assert abs(np.degrees(rep["angle_rad"]) - 0.4) < 0.1 and abs(rep["scale"] - 1) < 0.005
    # each molecule once: repeats merged, noise below the cutoff, overlaps to the nearest field
    # (two real molecules of a gene within 0.25 µm merge too: a few in 30,000 here)
    assert 0 <= len(truth["g"]) - rep["molecules_kept"] < 0.001 * len(truth["g"])
    with np.load(tmp_path / "work" / "final_spots" / "spots_final_set1.npz") as z:
        xf, genes, pix = z["XF"], z["genes"], z["pix_size"]
    um = xf[:, 1:3] * pix[1]
    # where they land: the truth turned by the camera's angle (the frame keeps fields upright)
    c, s = np.cos(-ANGLE), np.sin(-ANGLE)
    expect = truth["g"] @ np.array([[c, -s], [s, c]]).T
    from scipy.spatial import cKDTree

    d, i = cKDTree(np.c_[truth["z"] * Z_STEP, expect - expect.min(0)]).query(
        np.c_[xf[:, 0] * pix[0], um - um.min(0)])
    assert np.median(d) < 0.1 and np.percentile(d, 99) < 0.3
    assert (genes == np.array(GENES, dtype="S13")[truth["gene"][i]]).mean() > 0.999
    # the store, through the one converter
    import prepare

    assert prepare.prepare(tmp_path / "work", tmp_path / "out", name="fields", log=lambda *_: None) == 0
    stats = json.loads((tmp_path / "out" / "stats.json").read_text())
    assert stats["input"] == "merfish_run" and stats["molecules"] == rep["molecules_kept"] - int(
        sum(np.char.startswith(genes.astype(str), "blank")))
    # every cell in a mask once: those in two fields' masks kept by the nearest centre
    assert abs(stats["cells"] - truth["cells"]) <= 2, (stats["cells"], truth["cells"])


def test_a_known_orientation_is_only_confirmed(tmp_path):
    """The sets of one run share a scope: after the first, the orientation is confirmed on the
    next set's pairs (one orientation, not eight) and only the camera is fitted again."""
    make_fields_run(tmp_path / "run")
    fs = rmf.detect(tmp_path / "run").sets[0]
    xml = {f: rmf.read_xml(fs.xml_dir / f"Conv_zscan1_{f}.xml") for f in fs.fields()}
    full = rmf.fit_frame(fs, xml, -0.5, log=lambda *_: None)
    said = []
    quick = rmf.fit_frame(fs, xml, -0.5, log=said.append, known=(PX, TURN))
    assert any("(the run's, or the camera flags') lines up" in m for m in said)
    assert (quick["orientation"], quick["um_per_px"]) == (full["orientation"], full["um_per_px"])
    assert abs(quick["angle_rad"] - full["angle_rad"]) < 1e-9
    # a wrong one is not taken on trust
    said.clear()
    again = rmf.fit_frame(fs, xml, -0.5, log=said.append, known=(PX, "id"))
    assert again["orientation"] == TURN and any("trying them all" in m for m in said)


def test_names_are_read_loosely():
    """Every lab names its files its own way: the set and the field are found anywhere."""
    assert rmf.field_key("decodedNew_Conv_zscan11_000.npz") == ("11", "000")
    assert rmf.field_key("Conv_zscan10_000--H1_set10--dapi_segm.npz") == ("10", "000")
    assert rmf.field_key("set3_fov012_decoded.npz") == ("3", "012")
    assert rmf.field_key("field_7_set2.xml") == ("2", "7")
    assert rmf.field_key("notes.txt") is None
    assert rmf.is_decoded("Conv_zscan1_000.npz", "decode_BRBB_set1") and not rmf.is_decoded("driftNew_Conv_zscan1_000.npz", "decode")
    assert rmf.is_mask("Conv_zscan1_000--H1_set1--dapi_segm.npz") and rmf.is_mask("fov_000_set1_masks.npz")
    for name in ("H1", "hyb2", "round_3", "R4"):
        assert rmf.ROUND_DIR.match(name)


def test_the_cutoff_separates_fragments_from_cells():
    rng = np.random.default_rng(0)
    fragments_and_cells = np.r_[np.zeros(9_700), rng.integers(1, 50, 18_000), np.exp(rng.normal(np.log(330), 0.6, 34_000))]
    k = rmf.knee(fragments_and_cells)
    assert 15 <= k <= 50
    one_population = np.exp(rng.normal(np.log(450), 0.7, 30_000))
    assert rmf.knee(one_population) is None
    # one broad population with a long left tail and a few empty labels (Mahsa's ABI run): its
    # tail is small cells, not fragments — no cutoff suggested
    tail = np.r_[np.zeros(300), np.exp(rng.normal(np.log(300), 0.6, 14_000)), np.exp(rng.normal(np.log(40), 0.6, 3_000))]
    assert rmf.knee(tail) is None


def test_images_come_from_the_raw_stacks_placed_exactly(tmp_path):
    import tifffile

    make_fields_run(tmp_path / "run", stacks=True)
    run = rmf.detect(tmp_path / "run")
    rep = rmf.build(run, tmp_path / "work", cut=-0.5, workers=2, colours=[-1], log=lambda *_: None)["sets"]["1"]
    assert rep["images"]["stacks"] == 9
    folder = tmp_path / "work" / "H1" / "mosaics"
    im = tifffile.imread(folder / "H1_set1_frameall_col1.tiff")
    placed = json.loads((folder / "placement.json").read_text())["1"]
    assert placed["labels"] == {"col1": "DAPI"} and abs(placed["um_per_px"] - rep["um_per_px"] * rep["scale"] * 5) < 1e-6
    # bright where the cells are: their centres (the masks' labels, as the baseline places them)
    import raw_merfish as rm

    _, fields, _ = rm.read_cells(rm.detect(tmp_path / "work"), progress=lambda *_: None)
    xy = np.concatenate([f.xum[f.keep][:, 1:3] for f in fields])
    v = im[np.clip((xy[:, 0] / placed["um_per_px"]).astype(int), 0, im.shape[0] - 1),
           np.clip((xy[:, 1] / placed["um_per_px"]).astype(int), 0, im.shape[1] - 1)]
    assert np.median(v) > 3 * np.median(im[im > 0])
    # and the converter takes it as placed: one image, DAPI, no registration
    import prepare
    import zarr

    assert prepare.prepare(tmp_path / "work", tmp_path / "out", name="fields", log=lambda *_: None) == 0
    el = zarr.open_group(tmp_path / "out" / "fields.zarr" / "images" / "H1", mode="r")
    assert [c["label"] for c in el.attrs["ome"]["omero"]["channels"]] == ["H1 DAPI"]
    assert json.loads(el.attrs["merfisheyes_placement"])[0]["placed_as"] == "the raw stacks (exact)"


def test_the_camera_flags_predict_the_orientation(tmp_path):
    """Two scopes, found from their overlaps: Sam's (flip_horizontal) swap+flipY, Mahsa's
    (flip_vertical) swap+flipX — both a plain swap once the flags are undone. The flags are the
    first guess; the overlaps confirm it."""
    pred = lambda h, v, t=False: rmf.predicted({"flips": {"horizontal": h, "vertical": v, "transpose": t}})
    assert pred(True, False) == "swap+flipY" and pred(False, True) == "swap+flipX"
    assert pred(False, False) == "swap" and pred(True, True) == "swap+rot180"
    assert pred(False, False, True) is None          # transpose: not seen yet, every orientation tried
    make_fields_run(tmp_path / "run")                # its xml says flip_horizontal, its fields are swap+flipY
    said = []
    rep = rmf.build(rmf.detect(tmp_path / "run"), tmp_path / "work", cut=-0.5, workers=2, log=said.append)["sets"]["1"]
    assert rep["orientation"] == TURN and rep["next_best"] is None          # confirmed, not searched
    assert any("camera flags') lines up" in m for m in said)


def add_set(root: Path, k: int = 2) -> None:
    """A second set of the same fields (its files named for set k), as a run's next section."""
    import shutil

    src = root / "image" / "LIB" / "H1" / "H1_LIB_set1"
    dst = root / "image" / "LIB" / "H1" / f"H1_LIB_set{k}"
    dst.mkdir()
    for p in src.glob("*.xml"):
        shutil.copy(p, dst / p.name.replace("zscan1_", f"zscan{k}_"))
    dec = root / "analysis" / "decode_LIB_run"
    (dec / f"decode_LIB_run_set{k}").mkdir()
    for p in (dec / "decode_LIB_run_set1").glob("*.npz"):
        shutil.copy(p, dec / f"decode_LIB_run_set{k}" / p.name.replace("zscan1_", f"zscan{k}_"))
    seg = root / "analysis" / "preprocessing" / "SegmentationCellpose4"
    for p in list(seg.glob("Conv_zscan1_*")):
        shutil.copy(p, seg / p.name.replace("zscan1_", f"zscan{k}_").replace("_set1", f"_set{k}"))


def test_a_folder_inside_the_run_converts_the_run_and_the_store_remembers(tmp_path):
    """People point at the folder they work in (Sam's decode folder): the run above it is
    found, converted, and the store records the run and every answer."""
    import prepare

    make_fields_run(tmp_path / "run")
    inside = tmp_path / "run" / "analysis" / "decode_LIB_run"
    root, pointed = rmf.find_root(inside)
    assert root == (tmp_path / "run").resolve() and pointed == inside.resolve()
    assert prepare.recognise(inside) == "merfish_fields"
    lines = []
    assert prepare.prepare(inside, tmp_path / "out", fields={"score": -0.5}, workers=2, log=lines.append) == 0, lines
    store = tmp_path / "out" / "run.zarr"            # named for the run, not the folder pointed at
    conv = rmf.read_conversion(tmp_path / "out")[1]
    assert conv["run"] == str(root) and conv["sets"] == ["1"] and conv["score"] == -0.5
    assert conv["decoded"] == {"1": "decode_LIB_run/decode_LIB_run_set1"}
    assert conv["masks"] == "preprocessing/SegmentationCellpose4" and conv["layout"] == "fields"
    assert Path(conv["work"]) == (tmp_path / "out" / "run.work").resolve()   # beside the store, named for it
    # the output holds the dataset and, in sight, its work folder; reading it, that folder is skipped
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == ["mapping.json", "run.report", "run.work", "run.zarr", "stats.json"]
    assert json.loads((tmp_path / "out" / "stats.json").read_text())["input"] == "merfish_fields"
    # the run as the person knows it, not the work folder its baseline shape was built in
    meta = json.loads((store / "zarr.json").read_text())["attributes"]["meyes_metadata"]
    assert meta["sample_id"] == "run"


def test_a_second_decode_is_a_question_and_the_answer_needs_no_new_walk(tmp_path, monkeypatch):
    import shutil

    import prepare

    make_fields_run(tmp_path / "run")
    dec = tmp_path / "run" / "analysis" / "decode_LIB_run"
    shutil.copytree(dec / "decode_LIB_run_set1", dec / "XXXXdecode_LIB_run_set1old")
    work = tmp_path / "out.work"
    run = rmf.detect_cached(tmp_path / "run", work)
    q = next(q for q in run.questions if q["key"] == "decoded:1")
    assert set(q["options"]) == {"decode_LIB_run/decode_LIB_run_set1", "decode_LIB_run/XXXXdecode_LIB_run_set1old"}
    assert q["suggest"] == "decode_LIB_run/decode_LIB_run_set1"         # the old one marked so is not suggested
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", fields={"score": -0.5}, log=lines.append) == 3
    assert any("unanswered" in l and "decoded more than once" in l for l in lines)
    # answering decides again on what was found: the run is not walked a second time
    monkeypatch.setattr(rmf, "walk", lambda *a, **k: (_ for _ in ()).throw(AssertionError("walked again")))
    run = rmf.detect_cached(tmp_path / "run", work, decoded={"1": q["suggest"]})
    assert run.questions == [] and run.sets[0].decode_dir.name == "decode_LIB_run_set1"


def test_the_check_asks_and_estimates_and_a_store_asks_only_for_the_rest(tmp_path):
    """Use case B: "process the remaining sets" — the store says what it holds and how it was
    made; the check offers the rest with the same answers; converting again builds only the
    new set's baseline."""
    import prepare

    make_fields_run(tmp_path / "run")
    add_set(tmp_path / "run")
    res = rmf.check(tmp_path / "run", tmp_path / "check", {}, progress=lambda *_: None)
    assert res["layout"] == "fields" and [p["set"] for p in res["per_set"]] == ["1", "2"]
    assert res["score"]["suggested"] in rmf.SCORE_CUTS and res["score"]["blank_share"] > 0
    assert res["frame"]["orientation"] == TURN and res["images"]["raw_stacks"] is False
    assert res["estimate"]["molecules"] > 0 and res["estimate"]["hours"] >= 0
    assert Path(res["plots"]["scores"]).exists() and res["questions"] == []

    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", sets="1", fields={"score": -0.5}, workers=2,
                           log=lines.append) == 0, lines
    later = rmf.check(tmp_path / "out", tmp_path / "check2", {}, progress=lambda *_: None)
    assert later["converted"]["sets"] == ["1"] and later["new_sets"] == ["2"]
    assert later["sets_estimated"] == ["2"] and later["score"]["cut"] == -0.5      # the answer given before

    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out2", sets="1-2", workers=2, log=lines.append,
                           fields={"score": -0.5, "work": str(tmp_path / "out" / "{name}.work")}) == 0, lines
    assert any(l == "set 1: written before" for l in lines)
    assert rmf.read_conversion(tmp_path / "out2")[1]["sets"] == ["1", "2"]
    one, two = (json.loads((tmp_path / o / "stats.json").read_text())["cells"] for o in ("out", "out2"))
    assert two == 2 * one                       # set 2 is set 1's fields again: twice the cells


def test_a_redo_beside_the_folder_named_is_suggested_over_the_one_inside_it():
    """Sam's run: the person names the folder holding every set's decodes; set 11 was decoded
    again beside it (`…_set11new`). Naming the umbrella says nothing about set 11 — the redo
    is suggested; naming one decode exactly still wins."""
    opts = {"decode_X/decode_X_set11": 431, "decode_X_set11new": 431}
    assert rmf._suggest(opts, "decode_X") == "decode_X_set11new"
    assert rmf._suggest(opts, "decode_X/decode_X_set11") == "decode_X/decode_X_set11"
    old = {"decode_X/XXXXdecode_X_set20old": 313, "decode_X/decode_X_set20": 392}
    assert rmf._suggest(old, "decode_X") == "decode_X/decode_X_set20"


def test_decodes_of_another_library_are_not_offered():
    """Sam's PVT3_7: BRBB and Thalamost decodes of the same sets. Choosing (or defaulting to)
    BRBB offers only BRBB's decodes — two panels in one store would mix their genes."""
    inv = {"root": "/r", "analysis": "/r/analysis", "libs": ["BRBB", "Thalamost"], "library": "BRBB",
           "xml_dirs": {"1": "/r/image/BRBB/H1/H1_BRBB_set1"}, "positions": {"1": 10},
           "decoded": {"1": {"Thalamost_decoding/decode_Thalamost_set1new": 10, "decode_BRBB/decode_BRBB_set1": 10}},
           "masks": {"1": {}}}
    run = rmf.decide(inv)
    assert [q["key"] for q in run.questions] == ["library"]
    assert run.sets[0].decode_dir.name == "decode_BRBB_set1"
    run = rmf.decide(inv, library="Thalamost")
    assert run.sets[0].decode_dir.name == "decode_Thalamost_set1new"


def test_whole_cell_masks_are_suggested_over_nuclear_ones():
    opts = {"preprocessing/SegmentationCellpose4": 501, "preprocessing/WeiSegm/NuclearSegmV2_fitfovSpark": 501}
    assert rmf._suggest(opts, None, masks=True) == "preprocessing/SegmentationCellpose4"


def test_a_run_converted_before_suggests_the_answers_given_then(tmp_path, monkeypatch):
    """Checking the run itself again (not its store) — a new session, from any folder — suggests
    the cutoffs the earlier conversion used, not ones worked out again (Sam's: −0.5 and 27,
    where the blanks rule says −1.0)."""
    import prepare

    monkeypatch.setenv("MERFISHEYES_RUN_CACHE", str(tmp_path / "runs"))
    make_fields_run(tmp_path / "run")
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", sets="1", fields={"score": -0.75}, workers=2,
                           min_molecules=3, log=lines.append) == 0, lines
    assert any(l.startswith("progress: 1 of 1 sets done; about") for l in lines)    # measured as it goes
    res = rmf.check(tmp_path / "run", tmp_path / "check", {}, progress=lambda *_: None)
    assert res["previous"]["store"].endswith(".zarr") and res["previous"]["sets"] == ["1"]
    assert res["score"]["cut"] == -0.75 and res["score"]["previous"] == -0.75
    assert res["cells"]["previous_cutoff"] == 3
    shutil.rmtree(tmp_path / "out")             # a store deleted since: nothing suggested from it
    assert rmf.check(tmp_path / "run", tmp_path / "check3", {}, progress=lambda *_: None)["previous"] is None


def _set_files(root: Path, k: int) -> list[Path]:
    return sorted((root / "analysis" / "decode_LIB_run" / f"decode_LIB_run_set{k}").glob("*.npz"))


def test_a_field_that_cannot_be_read_is_skipped_and_built_again_once_decoded(tmp_path):
    """Sam's set 7 field 210 holds no scoreA: 0.5.0 stopped the whole conversion there. Now the
    field is skipped, the set built, the record says so — and once it is decoded again, the
    same conversion rebuilds that set alone."""
    import prepare

    run = tmp_path / "run"
    make_fields_run(run)
    add_set(run, 2)
    bad = _set_files(run, 2)[4]
    good = bad.read_bytes()
    with np.load(bad) as z:
        np.savez(bad, X3d=z["X3d"], icodesN=z["icodesN"], gns_names=z["gns_names"])   # no scoreA
    lines = []
    work = tmp_path / "work"
    assert prepare.prepare(run, tmp_path / "out", fields={"score": -0.5, "work": work}, workers=2,
                           log=lines.append) == 0, lines[-5:]
    conv = rmf.read_conversion(tmp_path / "out")[1]
    assert conv["sets"] == ["1", "2"] and conv["left_out"] == {}
    assert conv["fields_skipped"] == {"2": ["004"]}
    assert any("field(s) skipped" in l and "no scoreA" in l for l in lines)
    report = json.loads((work / "fields_report.json").read_text())
    assert report["sets"]["2"]["fields"] == 8 and report["sets"]["1"]["fields"] == 9
    # decoded again: the same conversion rebuilds set 2 only
    bad.write_bytes(good)
    lines.clear()
    assert prepare.prepare(run, tmp_path / "out2", fields={"score": -0.5, "work": work}, workers=2,
                           log=lines.append) == 0, lines[-5:]
    assert any(l.startswith("set 1: written before") for l in lines)
    assert any("set 2: a field skipped before has a new decoded file: built again" in l for l in lines)
    conv = rmf.read_conversion(tmp_path / "out2")[1]
    assert conv["fields_skipped"] == {} and json.loads((work / "fields_report.json").read_text())["sets"]["2"]["fields"] == 9


def test_a_set_that_cannot_be_placed_is_left_out_and_the_rest_converted(tmp_path):
    """A set whose fields cannot be placed (here: nothing scores over the cutoff) is left out, the
    others converted; strict stops instead; the same conversion again tries only that set."""
    import prepare

    run = tmp_path / "run"
    make_fields_run(run)
    add_set(run, 2)
    kept = {}
    for f in _set_files(run, 2):
        kept[f] = f.read_bytes()
        with np.load(f) as z:
            d = dict(z)
        d["scoreA"] = np.full(len(d["scoreA"]), -3.0)
        np.savez(f, **d)
    work = tmp_path / "work"
    lines = []
    assert prepare.prepare(run, tmp_path / "strict", fields={"score": -0.5, "work": tmp_path / "w0", "strict": True},
                           workers=2, log=lines.append) != 0
    lines.clear()
    assert prepare.prepare(run, tmp_path / "out", fields={"score": -0.5, "work": work}, workers=2,
                           log=lines.append) == 0, lines[-5:]
    conv = rmf.read_conversion(tmp_path / "out")[1]
    assert conv["sets"] == ["1"] and list(conv["left_out"]) == ["2"]
    assert "nothing to place its fields by" in conv["left_out"]["2"]
    assert conv["decoded"]["2"] == "decode_LIB_run/decode_LIB_run_set2"     # its answers kept, to try again
    assert any(l.startswith("left out: set 2") for l in lines)
    assert any("progress: 2 of 2 sets done (1 left out: set 2)" in l for l in lines)
    # put right, the same conversion builds set 2 and reuses set 1
    for f, b in kept.items():
        f.write_bytes(b)
    lines.clear()
    assert prepare.prepare(run, tmp_path / "out2", fields={"score": -0.5, "work": work}, workers=2,
                           log=lines.append) == 0, lines[-5:]
    conv = rmf.read_conversion(tmp_path / "out2")[1]
    assert conv["sets"] == ["1", "2"] and conv["left_out"] == {}
    assert any(l.startswith("set 1: written before") for l in lines)


def test_a_decode_folder_outside_the_run_is_checked(tmp_path):
    """A decode folder the person keeps elsewhere (an absolute path): checked like one inside
    analysis/ (0.5.0 failed on it with relative_to)."""
    run = tmp_path / "run"
    make_fields_run(run)
    elsewhere = tmp_path / "mine" / "decode_set1"
    shutil.copytree(run / "analysis" / "decode_LIB_run" / "decode_LIB_run_set1", elsewhere)
    r = rmf.check(run, tmp_path / "work", {"decoded": {"1": str(elsewhere)}, "score": -0.5}, progress=lambda *_: None)
    assert r["per_set"][0]["decode_dir"] == str(elsewhere) and r["per_set"][0]["decoded"] == 9


def test_the_runs_orientation_is_taken_when_it_leads_clearly(tmp_path, monkeypatch):
    """Sam's sets 10 and 19: the run's orientation lined up 62 % of pairs, the next 31 % — a
    75 % bar left them out. Trusted (other sets settled it), it is taken and flagged; the
    camera flags' guess is not."""
    make_fields_run(tmp_path / "run")
    fs = rmf.detect(tmp_path / "run").sets[0]
    xml = {f: rmf.read_xml(fs.xml_dir / f"Conv_zscan1_{f}.xml") for f in fs.fields()}
    real = rmf._peak
    order: dict = {}

    def weak(p0, g0, p1, g1):           # every third pair has no clear peak, whatever the orientation
        r = real(p0, g0, p1, g1)
        k = order.setdefault((len(p0), len(p1)), len(order))
        return (1.0 if k % 3 == 0 else r[0]), r[1]
    said = []
    monkeypatch.setattr(rmf, "_peak", weak)
    fr = rmf.fit_frame(fs, xml, -0.5, log=said.append, known=(PX, TURN), trusted=True)
    assert fr["orientation"] == TURN and fr.get("settled_by_run") and any("check its seams" in m for m in said)
    import pytest

    with pytest.raises(rmf.NotFields):           # the flags' guess is not trusted that far
        rmf.fit_frame(fs, xml, -0.5, log=said.append, known=(PX, TURN), trusted=False)

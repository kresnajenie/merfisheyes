"""scripts/raw_merfish_images.py (RAW-MERFISH step 3d): a lab mosaic placed under its set's
cells field by field — on a mosaic drawn here from known cells, with a flip, a scale and
an offset per field that the placement must find."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import raw_merfish as rm  # noqa: E402
import raw_merfish_images as rmi  # noqa: E402

PIX = np.array([0.4, 0.108333, 0.108333])
FOV = np.array([50, 3000, 3000])
STEP = 2850          # fields overlap by 150 pixels (16 µm)
UM_PER_PX = 0.55     # the mosaic's true scale (the notebook's guess: 5 × 0.108)


def synthetic_set(tmp_path: Path, seed=1, um_per_px=UM_PER_PX, transpose=False, name="set1_frameall_col0.tiff"):
    """A 3 × 3 field set, cells in an uneven tissue, and its mosaic: each field's tile drawn
    where its stage put it (an offset of a few µm per field), y flipped, at 0.55 µm/px
    (`um_per_px`; `transpose`: rows are x, as another decoder writes them)."""
    UM_PER_PX = um_per_px
    import tifffile
    from scipy import ndimage

    rng = np.random.default_rng(seed)
    pos = np.array([(i * STEP, j * STEP) for j in range(3) for i in range(3)], float)
    s = rm.SpotSet("1", tmp_path / "set1.npz", 0, [f"Conv_zscan1_{i:02d}" for i in range(9)], pos, PIX, FOV, True)
    ext = (pos.max(0) + FOV[1:]) * PIX[1]
    xy = rng.uniform(0, ext, (9000, 2))
    c = ext / 2
    tissue = (((xy - c) / (c * 0.95)) ** 2).sum(1) < 1           # an ellipse …
    tissue &= ~((xy[:, 0] < ext[0] * 0.35) & (xy[:, 1] < ext[1] * 0.3))   # … with a notch: no symmetry
    xy = xy[tissue]
    centres = s.centres_um()
    owner = rm.nearest_field(xy, centres)
    offsets = rng.uniform(-6, 6, (9, 2))
    origin = np.array([-10.0, -8.0])  # every tile inside the mosaic
    shape = np.ceil((ext + 30) / UM_PER_PX).astype(int)
    mosaic = np.zeros(shape, np.float32)
    lo_um, fov_um = pos * PIX[1], FOV[1:] * PIX[1]
    for f in range(9):   # later tiles over earlier ones, as compose_mosaic
        inside = np.all((xy >= lo_um[f]) & (xy < lo_um[f] + fov_um), 1)
        uv = (xy[inside] + offsets[f] - origin) / UM_PER_PX
        a = np.floor((lo_um[f] + offsets[f] - origin) / UM_PER_PX).astype(int)
        b = a + np.ceil(fov_um / UM_PER_PX).astype(int)
        h, _, _ = np.histogram2d(uv[:, 0], uv[:, 1], bins=[b[0] - a[0], b[1] - a[1]],
                                 range=[[a[0], b[0]], [a[1], b[1]]])
        # as bright per µm² at any pixel size (a camera image, not counts per pixel)
        mosaic[a[0]:b[0], a[1]:b[1]] = 400 + 30_000 * (0.55 / UM_PER_PX) ** 2 * ndimage.gaussian_filter(h, 2.5 / UM_PER_PX)
    mosaic += rng.normal(0, 20, mosaic.shape).astype(np.float32)
    mosaic = mosaic[:, ::-1]   # this microscope's mosaics come out flipped in y
    if transpose:
        mosaic = np.ascontiguousarray(mosaic.T)
    folder = tmp_path / "Cre_mk" / "mosaics"
    folder.mkdir(parents=True)
    tifffile.imwrite(folder / name, mosaic)
    return s, xy, owner, offsets, folder / name


def test_a_mosaic_is_placed_field_by_field(tmp_path):
    s, xy, owner, offsets, tiff = synthetic_set(tmp_path)
    ext = (s.pos_px.max(0) + s.fov_size[1:]) * s.xy_um
    step = round(s.xy_um * rmi.RESC_GUESS, 4)
    grid = {"x0": 0.0, "y0": 0.0, "step": step, "nx": int(ext[0] / step) + 1, "ny": int(ext[1] / step) + 1}
    shift = {"dx": 0.0, "dy": float(ext[1])}       # the store's frame: y flipped
    out = rmi.place_set({"set": s, "folder": "Cre_mk", "first": 0, "files": {"col0": tiff}, "all_channels": ["col0"],
                         "xy": xy, "w": np.ones(len(xy)), "field": owner, "grid": grid, "shift": shift})
    rep = out["report"]
    assert rep["flip"] == [0, 1]
    assert abs(np.mean(rep["um_per_px"]) - UM_PER_PX) < 0.03          # the coarse search …
    assert np.allclose(rep["affine_um_per_px"], UM_PER_PX, atol=0.011)   # … through 9 fields (their offsets look like scale)
    assert rep["reliable"] >= 7
    assert rep["shift_before_um"][0] > 3        # one transform would leave each field this far off
    assert rep["shift_after_um"][0] < 0.6 and rep["shift_after_um"][1] < 1.5
    # every field's measures, for the conversion report: the ones moved by their own measure are
    # the reliable ones, and each measured field has its shift before and after
    f = out["fields"]
    assert f["fields"] == s.fovs and f["channel"] == "col0"
    assert sum(f["corrected"]) == rep["reliable"]
    assert sum(v is not None for v in f["before"]) == rep["measured"]
    after = [np.hypot(v[0], v[1]) for v in f["after"] if v is not None and v[2] >= rmi.RELIABLE]
    assert after and np.median(after) < 0.6
    # the image is bright where the cells are, in the store's frame
    block = out["block"][0].astype(float)
    col = xy[:, 0] / step - 0.5 - out["cols"][0]
    row = (shift["dy"] - xy[:, 1]) / step - 0.5 - out["rows"][0]
    ok = (col >= 0) & (row >= 0) & (col < block.shape[1] - 1) & (row < block.shape[0] - 1)
    at_cells = block[np.rint(row[ok]).astype(int), np.rint(col[ok]).astype(int)]
    between = block[np.rint(row[ok] + 3 / step).astype(int).clip(0, block.shape[0] - 1),
                    np.rint(col[ok] + 3 / step).astype(int).clip(0, block.shape[1] - 1)]
    assert np.median(at_cells) - 400 > 2 * (np.median(between) - 400)   # above the tiles' 400 baseline


def test_mosaics_are_found_by_name_and_set(tmp_path):
    from test_raw_merfish import make_run

    make_run(tmp_path / "run", sets=("1", "2"))
    for folder, names in {"H0_final": ["set1_frameall_col0.tiff", "set1_frameall_col3.tiff",
                                       "set2_frameall_col0.tiff", "set1_frameall_col0_annot.png",
                                       "set9_frameall_col0.tiff", "set1_frame20_col0.tiff"],
                          "xfit": []}.items():
        (tmp_path / "run" / folder / "mosaics").mkdir(parents=True)
        for n in names:
            (tmp_path / "run" / folder / "mosaics" / n).write_bytes(b"x")
    found = rmi.find_mosaics(rm.detect(tmp_path / "run"))
    assert [m.name for m in found] == ["H0_final"]
    m = found[0]
    assert m.channels == ["col0", "col3"]                       # by number
    assert sorted(m.files) == ["1", "2"] and sorted(m.files["1"]) == ["col0", "col3"]   # no set 9, no frame 20


def test_a_run_with_mosaics_gets_one_image(tmp_path):
    """Every folder chosen goes into ONE image element (the viewer draws one), a channel per
    folder and colour, placed on the cells' section grid; how each set was placed is kept
    beside it."""
    import tifffile
    import zarr

    import prepare
    from test_raw_merfish import make_run

    make_run(tmp_path / "run", sets=("1", "2"), grid=3)
    for folder, cols in (("H0_final", (0, 3)), ("Cre_mk", (1,))):
        (tmp_path / "run" / folder / "mosaics").mkdir(parents=True)
        for sid in ("1", "2"):
            for c in cols:
                tifffile.imwrite(tmp_path / "run" / folder / "mosaics" / f"set{sid}_frameall_col{c}.tiff",
                                 np.random.default_rng(c).uniform(0, 1000, (60, 60)).astype(np.float32))
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", mosaics=["H0_final", "Cre_mk"],
                           log=lambda *_: None) == 0
    store = tmp_path / "out" / "run.zarr"
    images = zarr.open_group(store / "images", mode="r")
    assert list(images.group_keys()) == ["mosaics"]
    el = images["mosaics"]
    labels = [c["label"] for c in el.attrs["omero"]["channels"]] if "omero" in el.attrs else \
        [c["label"] for c in el.attrs["ome"]["omero"]["channels"]]
    assert labels == ["Cre_mk col1", "H0_final col0", "H0_final col3"]
    placed = json.loads(el.attrs[rmi.PLACEMENT_KEY])
    assert sorted((p["folder"], p["set"]) for p in placed) == [("Cre_mk", "1"), ("Cre_mk", "2"),
                                                               ("H0_final", "1"), ("H0_final", "2")]
    stats = json.loads((tmp_path / "out" / "stats.json").read_text())
    assert stats["images"] == ["mosaics"]
    said = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out3", name="run", mosaics=["Nope"], log=said.append) == 3
    assert any("no mosaics folder Nope" in str(m) and "Cre_mk, H0_final" in str(m) for m in said)
    assert not (tmp_path / "out3" / "run.zarr").exists()   # refused before anything was written


def test_mosaics_added_to_a_finished_conversion(tmp_path):
    """Images processed after the spots: placed into the store already written, its
    stats.json and metadata brought up to date, the person's answers kept."""
    import tifffile
    import zarr

    import prepare
    from test_raw_merfish import make_run

    make_run(tmp_path / "run", sets=("1", "2"), grid=3)
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", images=False,
                           metadata={"organism": "mouse", "doi": "N/A"}, log=lambda *_: None) == 0
    assert json.loads((tmp_path / "out" / "stats.json").read_text())["images"] == []
    (tmp_path / "run" / "H0" / "mosaics").mkdir(parents=True)
    for sid in ("1", "2"):
        tifffile.imwrite(tmp_path / "run" / "H0" / "mosaics" / f"H0_set{sid}_frameall_col0.tiff",
                         np.random.default_rng(1).uniform(0, 1000, (60, 60)).astype(np.float32))
    reports = rmi.add_to_store(tmp_path / "run", tmp_path / "out", log=lambda *_: None)
    assert sorted(r["set"] for r in reports) == ["1", "2"]
    store = tmp_path / "out" / "run.zarr"
    assert json.loads((tmp_path / "out" / "stats.json").read_text())["images"] == ["H0"]
    attrs = zarr.open_group(store, mode="r").attrs
    m, prov = attrs["meyes_metadata"], attrs["meyes_provenance"]
    assert m["organism"] == "mouse" and prov["not_given"] == {"doi": "n/a"} and m["if_image"] is True
    import validate_store

    assert not [x for x in validate_store.validate(store).lines if x[0] == "FAIL"]


def test_a_folder_without_cells_in_it_is_placed_as_one_with(tmp_path):
    """A marker stain may show no cells to place it by; on the same canvas (the same field
    positions) it takes the mapping of a folder that was placed."""
    s, xy, owner, offsets, tiff = synthetic_set(tmp_path)
    ext = (s.pos_px.max(0) + s.fov_size[1:]) * s.xy_um
    step = round(s.xy_um * rmi.RESC_GUESS, 4)
    task = {"set": s, "folder": "H0_final", "first": 0, "files": {"col0": tiff}, "all_channels": ["col0"],
            "xy": xy, "w": np.ones(len(xy)), "field": owner, "shift": {"dx": 0.0, "dy": float(ext[1])},
            "grid": {"x0": 0.0, "y0": 0.0, "step": step, "nx": int(ext[0] / step) + 1, "ny": int(ext[1] / step) + 1}}
    placed = rmi.place_set(task)
    assert placed["mapping"]["own"]
    borrowed = rmi.place_set({**task, "folder": "Cre_mk", "mapping": placed["mapping"]})
    assert borrowed["report"]["placed_as"] == "H0_final" and borrowed["canvas"] == placed["canvas"]
    assert np.array_equal(borrowed["block"], placed["block"])


def test_a_borrowed_round_offset_as_a_whole_is_measured_and_corrected(tmp_path):
    """Sonia's 08_03 polyA: on the same canvas as LamA/B but 10–17 px off as a whole, in every
    set. A round that borrows another's mapping has its own offset to that round's mosaic
    measured at every field and folded in, so it lands where the donor does."""
    import tifffile

    s, xy, owner, offsets, tiff = synthetic_set(tmp_path)
    ext = (s.pos_px.max(0) + s.fov_size[1:]) * s.xy_um
    step = round(s.xy_um * rmi.RESC_GUESS, 4)
    task = {"set": s, "folder": "H0_final", "first": 0, "files": {"col0": tiff}, "all_channels": ["col0"],
            "xy": xy, "w": np.ones(len(xy)), "field": owner, "shift": {"dx": 0.0, "dy": float(ext[1])},
            "grid": {"x0": 0.0, "y0": 0.0, "step": step, "nx": int(ext[0] / step) + 1, "ny": int(ext[1] / step) + 1}}
    placed = rmi.place_set(task)
    m = tifffile.imread(tiff)
    dr, dc = 9, -12                       # the other round sits 9 rows down, 12 columns left
    moved = np.zeros_like(m)
    moved[dr:, :dc] = m[:-dr, -dc:]
    other = tmp_path / "polyA_set1_frameall_col0.tiff"
    tifffile.imwrite(other, moved)
    plain = {**placed["mapping"], "files": {}}   # borrowed as before: no correction
    uncorrected = rmi.place_set({**task, "folder": "polyA", "files": {"col0": other}, "mapping": plain})
    borrowed = rmi.place_set({**task, "folder": "polyA", "files": {"col0": other}, "mapping": placed["mapping"]})
    rep = borrowed["report"]
    assert rep["placed_as"] == "H0_final" and "warning" not in rep
    assert abs(np.hypot(*rep["round_offset_um"]) - np.hypot(dr, dc) * UM_PER_PX) < 0.3
    assert "shift_after_um" not in rep    # a borrowed round is checked against its donor, not cells

    def match(b):   # how alike two blocks are, where both have signal
        x, y = b.astype(float).ravel(), placed["block"][0].astype(float).ravel()
        keep = (x > 0) & (y > 0)
        return np.corrcoef(x[keep], y[keep])[0, 1]

    assert match(borrowed["block"][0]) > 0.95 > match(uncorrected["block"][0]) + 0.1


def test_a_folder_that_matches_no_cells_waits_for_another_on_its_canvas(tmp_path):
    """A round whose mosaic did not match the cells at all is placed as another round on the same
    canvas, like one that matched but measured no fields; left out only when nothing can lend."""
    s, xy, owner, offsets, tiff = synthetic_set(tmp_path)
    ext = (s.pos_px.max(0) + s.fov_size[1:]) * s.xy_um
    step = round(s.xy_um * rmi.RESC_GUESS, 4)
    task = {"set": s, "folder": "H0_final", "first": 0, "files": {"col0": tiff}, "all_channels": ["col0"],
            "xy": xy, "w": np.ones(len(xy)), "field": owner, "shift": {"dx": 0.0, "dy": float(ext[1])},
            "grid": {"x0": 0.0, "y0": 0.0, "step": step, "nx": int(ext[0] / step) + 1, "ny": int(ext[1] / step) + 1}}
    placed = rmi.place_set(task)
    skipped = {"report": {"skipped": "the mosaic does not match the set's cells (peak 0.13)"}, "canvas": placed["canvas"]}
    assert rmi.borrows(skipped, others=True) and not rmi.borrows(skipped, others=False)
    assert not rmi.borrows(placed, others=True)           # its own mapping: written as it comes
    lent = {**placed, "mapping": {**placed["mapping"], "own": False}}
    assert rmi.borrows(lent, others=True)


def test_another_decoders_mosaic_transposed_at_its_own_scale(tmp_path):
    """Sonia's mosaics: rows are the set's y, every 3rd pixel (0.325 µm/px, not the notebook's
    0.54). The fit tries the transpose, and the scale the mosaic's size says."""
    s, xy, owner, offsets, tiff = synthetic_set(tmp_path, um_per_px=0.325, transpose=True,
                                                name="P1__HTT__set1_col0.tiff")
    assert rmi._guesses(s, rmi.tifffile_shape(tiff))[-1] == pytest.approx(0.325, rel=0.04)
    ext = (s.pos_px.max(0) + s.fov_size[1:]) * s.xy_um
    step = 0.325
    grid = {"x0": 0.0, "y0": 0.0, "step": step, "nx": int(ext[0] / step) + 1, "ny": int(ext[1] / step) + 1}
    out = rmi.place_set({"set": s, "folder": "P1", "first": 0, "files": {"col0": tiff}, "all_channels": ["col0"],
                         "xy": xy, "w": np.ones(len(xy)), "field": owner, "grid": grid,
                         "shift": {"dx": 0.0, "dy": float(ext[1])}})
    rep = out["report"]
    assert rep.get("transposed") and out["mapping"]["transpose"] == 1
    assert np.allclose(rep["affine_um_per_px"], 0.325, atol=0.01)
    assert rep["reliable"] >= 7 and rep["shift_after_um"][0] < 0.6


def test_rounds_in_one_folder_and_runs_over_several_locations(tmp_path):
    """Names with no frame tag (<round>__set1_col0.tiff); several rounds in one folder, each its
    own mosaic named by the round; a run's mosaics in each of its locations."""
    from test_raw_merfish import make_run

    make_run(tmp_path / "A" / "run", sets=("1", "2"))
    papaya1 = tmp_path / "B" / "run" / "mosaics"
    bbfish = tmp_path / "C" / "run" / "mosaics"
    for folder, names in {tmp_path / "A" / "run" / "mosaics": ["P1__polyA__set1_col0.tiff", "P1__polyA__set2_col0.tiff",
                                                                "P1__polyA__set1_col0_annot.png"],
                          papaya1: ["A1_Htt__set1_col0.tiff", "A1_Htt__set1_col1.tiff", "A1_Htt__set2_col0.tiff",
                                    "A2_LamA__set1_col0.tiff", "P1__polyA__set1_col-1.png", "Thumbs.db"],
                          bbfish: ["H24__set1_col0.tiff", "H24__set9_col0.tiff"]}.items():
        folder.mkdir(parents=True)
        for n in names:
            (folder / n).write_bytes(b"x")
    run = rm.detect(tmp_path / "A" / "run")
    found = {m.name: m for m in rmi.find_mosaics(run, [tmp_path / "A" / "run", papaya1.parent, bbfish.parent])}
    assert sorted(found) == ["A1_Htt", "A2_LamA", "H24", "P1__polyA"]
    assert found["A1_Htt"].channels == ["col0", "col1"] and sorted(found["A1_Htt"].files) == ["1", "2"]
    assert sorted(found["H24"].files) == ["1"]                     # no set 9
    assert [m.name for m in rmi.find_mosaics(run)] == ["P1__polyA"]   # the run's own folder alone by default


def test_a_runs_other_locations_are_the_same_folder_on_the_shares_beside_it(tmp_path, monkeypatch):
    shares = tmp_path / "media"
    for share in ("Papaya1", "Papaya2", "bbfish124", "empty"):
        (shares / share).mkdir(parents=True)
    for share in ("Papaya1", "Papaya2", "bbfish124"):
        (shares / share / "Htt_run").mkdir()
    monkeypatch.setattr(rm, "_mount_points", lambda: ["/", str(tmp_path)] + sorted(str(p) for p in shares.iterdir()))
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    got = rm.locations(shares / "Papaya2" / "Htt_run", also=[elsewhere])
    assert got == [shares / "Papaya2" / "Htt_run", shares / "Papaya1" / "Htt_run", shares / "bbfish124" / "Htt_run",
                   elsewhere]
    assert rm.locations(shares / "Papaya2") == [shares / "Papaya2"]     # a share itself: not every other share

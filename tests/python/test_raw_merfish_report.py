"""The conversion report of a raw MERFISH run (scripts/raw_merfish_report.py, RAW-MERFISH 5h):
written by every conversion beside the store, summarised in it, and right where the answer is
known — molecules in their cells, a field placed 2 µm wrong, cells moved off their outlines."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import meyes_common  # noqa: E402
import prepare  # noqa: E402
import raw_merfish as rm  # noqa: E402
import raw_merfish_report as rr  # noqa: E402
from test_raw_merfish_final import make_final  # noqa: E402

PIX = np.array([0.5, 0.1, 0.1])          # µm a plane, a pixel
RESC = (1, 3, 3)                          # mask voxels: every plane, every 3rd pixel (as hers)


def write_mask(path: Path, segm: np.ndarray) -> Path:
    shape = np.array([segm.shape[0], segm.shape[1] * RESC[1], segm.shape[2] * RESC[2]], np.int32)
    np.savez_compressed(path, segm=segm, shape=shape)
    return path


def a_set(pos_px, fov_px=3000, planes=6) -> rm.SpotSet:
    pos = np.asarray(pos_px, float)
    return rm.SpotSet("1", Path("set1.npz"), 0, [f"Conv_zscan__{i:03d}" for i in range(len(pos))], pos, PIX,
                      np.array([planes, fov_px, fov_px]), True)


def disk(shape2, centre_vox, r_vox):
    yy, xx = np.mgrid[0:shape2[0], 0:shape2[1]]
    return (yy - centre_vox[0]) ** 2 + (xx - centre_vox[1]) ** 2 <= r_vox ** 2


def test_the_report_is_written_by_every_conversion(tmp_path):
    make_final(tmp_path / "run", sets=("1", "2"), masks=True)
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=lines.append) == 0
    d = tmp_path / "out" / f"run{meyes_common.REPORT_SUFFIX}"
    assert (d / rr.REPORT_HTML).is_file() and (d / rr.REPORT_JSON).is_file()
    assert meyes_common.not_dataset(d.name)                 # never part of the dataset
    assert any(l.startswith("report: ") for l in lines)
    rep = json.loads((d / rr.REPORT_JSON).read_text())
    assert set(rep["sets"]) == {"1", "2"}
    for s in rep["sets"].values():
        # every cell against its outline: the fixture's cells sit at their disks' centres
        assert s["outlines"]["inside_outline"] == 1.0 and s["outlines"]["offset_um"]["median"] < 0.5
        # the work folder is there: fields sampled, molecules read against their masks
        assert s["sampled"]["fields"] and s["sampled"]["fields"][0]["molecules"] > 0
        assert s["decoder"]["masks"]["kind"]
    assert rep["thresholds"]["images"]["reliable_peak"]["value"] == 0.3
    assert rep["conversion"]["record"]["layout"] == "final_spots"
    # summarised in the store (with its metadata) and in stats.json
    attrs = json.loads((tmp_path / "out" / "run.zarr" / "zarr.json").read_text())["attributes"]
    assert attrs[rr.REPORT_KEY]["verdict"] == rep["verdict"]
    assert attrs[rr.REPORT_KEY]["sets"]["1"]["inside_outline"] == 1.0
    stats = json.loads((tmp_path / "out" / "stats.json").read_text())
    assert stats["report"]["file"] == f"{d.name}/{rr.REPORT_HTML}"
    html = (d / rr.REPORT_HTML).read_text()
    assert "Conversion report" in html and "Thresholds used" in html


def test_cells_moved_off_their_outlines_are_warned(tmp_path):
    import zarr

    make_final(tmp_path / "run", sets=("1",), masks=True)
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=lambda *_: None) == 0
    a = zarr.open_array(str(tmp_path / "out" / "run.zarr" / "tables" / "table" / "obsm" / "spatial"), mode="r+")
    xy = a[:]
    xy[:, 0] += 5.0                                          # every cell 5 µm off its outline
    a[:] = xy
    rep = rr.write(tmp_path / "out", log=lambda *_: None)
    assert rep["verdict"] == "check"
    hit = [w for w in rep["warnings"] if w["measure"] == "outline_offset_um"]
    assert hit and hit[0]["set"] == "1" and abs(hit[0]["value"] - 5.0) < 0.5
    assert any(w["measure"] == "inside_outline" for w in rep["warnings"])


def test_molecules_against_their_mask_known_answer(tmp_path):
    """Molecules all inside one cell: inside, near, and at its depth; moved 2 planes deeper they
    read +1 µm (planes of 0.5 µm)."""
    s = a_set([[1000, 2000]])
    segm = np.zeros((6, 100, 100), np.uint16)
    cell = disk((100, 100), (50, 50), 10)
    segm[1:4][:, cell] = 7                                   # planes 1–3: depth centroid at plane 2
    mask = write_mask(tmp_path / "m.npz", segm)
    rng = np.random.default_rng(0)
    inner = np.argwhere(disk((100, 100), (50, 50), 7))
    vox = inner[rng.integers(0, len(inner), 3000)]
    z = rng.integers(1, 4, 3000).astype(float)
    rows = np.c_[z, s.pos_px[0][0] + vox[:, 0] * 3, s.pos_px[0][1] + vox[:, 1] * 3, np.zeros(3000), np.zeros(3000)]
    r = rr.molecules_vs_mask(s, 0, rows, mask)
    assert r["inside_3d"] == 1.0 and r["inside_2d"] == 1.0 and r["near_cells"] == 1.0
    assert abs(r["z_offset_um"]) < 0.1 and r["cells"] == 1
    rows[:, 0] += 2                                          # two planes deeper
    r = rr.molecules_vs_mask(s, 0, rows, mask)
    assert r["inside_2d"] == 1.0 and r["inside_3d"] < 0.5
    assert abs(r["z_offset_um"] - 1.0) < 0.1


def test_a_field_placed_wrong_shows_at_its_seam(tmp_path):
    """Two fields overlapping by 30 µm see the same cells; the second's are 2 µm off in x (the
    field placed 2 µm wrong): the seam says so."""
    s = a_set([[0, 0], [2700, 0]])                          # 3000 px fields 2700 px apart: 30 µm overlap
    world = [(275.0 + 2 * k, 20.0 + 25 * k) for k in range(10)]   # cells in the overlap, 270–300 µm
    vox_um = PIX[1] * RESC[1]
    masks = []
    for i, shift in ((0, 0.0), (1, 2.0)):
        segm = np.zeros((2, 1000, 1000), np.uint16)
        for lab, (x, y) in enumerate(world, 1):
            cx = (x + shift - s.pos_px[i][0] * PIX[1]) / vox_um
            cy = (y - s.pos_px[i][1] * PIX[1]) / vox_um
            segm[:, disk((1000, 1000), (cx, cy), 2.0 / vox_um)] = lab
        masks.append(write_mask(tmp_path / f"f{i}.npz", segm))
    assert rr.neighbours(s, 0) == [1]
    a, b = rr.mask_centroids(s, 0, masks[0]), rr.mask_centroids(s, 1, masks[1])
    sm = rr.seam(s, 0, 1, a, b)
    assert sm["matched"] >= 8
    assert abs(sm["dx_um"] - 2.0) < 0.15 and abs(sm["dy_um"]) < 0.15


def test_a_merged_stores_placement_names_rounds_by_section(tmp_path):
    """A merge of converted stores records {"merge": [sections], "from": {source: [rows]}}:
    each round is named by the section its set became, and a set not merged is left out."""
    store = tmp_path / "m.zarr"
    el = store / "images" / "mosaics"
    el.mkdir(parents=True)
    placed = {
        "merge": [{"section": "Aug-s1-H2"}, {"section": "Sep-s3-C5"}, {"images_from": {}}],
        "from": {
            "Aug": [{"folder": "P1", "set": "1", "placed_as": "A2"}],
            "Sep": [{"folder": "P1", "set": "2"}, {"folder": "P1", "set": "3"}],
        },
    }
    (el / "zarr.json").write_text(json.dumps({"attributes": {"merfisheyes_placement": json.dumps(placed)}}))
    rows, _ = rr.images(store)
    assert [(r["folder"], r["set"]) for r in rows] == [("P1", "Aug-s1-H2"), ("P1", "Sep-s3-C5")]
    rounds = rr.image_rounds(rows, {})
    assert [r["placed"] for r in rounds] == ["borrowed", "own"]

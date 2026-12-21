"""scripts/prepare_merfish_run.py (through scripts/prepare.py): a raw MERFISH
run becomes one store — cells after the overlap rule, molecules without
blanks, sets as sections side by side — on a small run made here."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import prepare  # noqa: E402
import prepare_merfish_run as pmr  # noqa: E402
import zarr  # noqa: E402
from test_raw_merfish import PANEL, make_run  # noqa: E402


def quiet(*_):
    pass


def table(store: Path):
    import anndata as ad

    return ad.read_zarr(store / "tables" / "table")


def molecules(store: Path) -> int:
    return int(zarr.open_group(store / "points" / "molecules", mode="r").attrs["points:n_points"])


def labels_file(path: Path, names: list[str]) -> Path:
    import anndata as ad
    import pandas as pd

    obs = pd.DataFrame(index=pd.Index(names))
    obs["subclass_name"] = pd.Categorical(["Astro" if i % 2 else "Oligo" for i in range(len(names))])
    obs["score"] = np.arange(len(names), dtype=float)
    a = ad.AnnData(obs=obs, obsm={"X_umap": np.c_[np.arange(len(names)), -np.arange(len(names))].astype(float),
                                  "X_spatial": np.zeros((len(names), 2)),
                                  "X_shifted": np.zeros((len(names), 2))})
    a.write_h5ad(path)
    return path


def test_a_run_becomes_one_store(tmp_path):
    truth = make_run(tmp_path / "run", grid=3)
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=quiet) == 0
    store = tmp_path / "out" / "run.zarr"
    t = table(store)
    assert t.n_obs == truth["cells"]
    assert list(t.var_names) == PANEL[:5]  # blanks out of X, counted per cell
    assert t.obs["n_blank"].sum() > 0 and "gfp_count" not in t.obs
    assert list(t.obs["section"].cat.categories) == ["1", "2"]
    # side by side: set 2's cells start right of set 1's, each in its own frame too
    s1 = t.obsm["spatial"][t.obs["section"] == "1"]
    s2 = t.obsm["spatial"][t.obs["section"] == "2"]
    assert s2[:, 0].min() > s1[:, 0].max() + pmr.PADDING_UM
    assert "spatial_section" not in t.obsm  # one spatial frame only
    non_blank = sum(v for sid in truth["per_gene"] for g, v in truth["per_gene"][sid].items() if not g.startswith("blank"))
    assert molecules(store) == non_blank
    sec = json.loads(t.uns["merfisheyes_sections"])
    assert [s["section"] for s in sec] == ["1", "2"]
    stats = json.loads((tmp_path / "out" / "stats.json").read_text())
    assert stats["input"] == "merfish_run" and stats["molecules"] == non_blank and stats["cells"] == truth["cells"]
    assert "section" in stats["de_stats"]


def test_sections_read_top_down_each_flipped(tmp_path):
    """y is flipped (the viewer draws +y upwards) so a section reads as in
    the lab's plots; rows of sections go down, the first set top-left."""
    import raw_merfish as rm

    make_run(tmp_path / "run", sets=("1", "2", "3"), grid=3)
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=quiet) == 0
    t = table(tmp_path / "out" / "run.zarr")
    shifts = {s["section"]: s for s in json.loads(t.uns["merfisheyes_sections"])}
    ys = {k: t.obsm["spatial"][(t.obs["section"] == k).to_numpy(), 1] for k in "123"}
    assert ys["3"].max() < ys["1"].min() - pmr.PADDING_UM + 5  # set 3 starts the second row, below set 1
    # every cell: x = x_set + dx, y = dy - y_set, from its own mat
    run = rm.detect(tmp_path / "run")
    _, fields, _ = rm.read_cells(run, progress=quiet)
    raw = {n: xum for f in fields for n, xum, k in zip(f.cells, f.xum, f.keep) if k}
    for name, (x, y), sec in zip(t.obs_names[:200], t.obsm["spatial"][:200], t.obs["section"][:200]):
        sh = shifts[str(sec)]
        assert np.isclose(x, raw[name][1] + sh["dx"]) and np.isclose(y, sh["dy"] - raw[name][2])
    # the molecules follow the same rule: their extent sits inside the cells' slots
    import points_zarr as pz

    m = pz.read_dataframe(tmp_path / "out" / "run.zarr" / "points" / "molecules", level=0, columns=["x", "y"])
    assert m["y"].max() <= max(v.max() for v in ys.values()) + 5
    assert m["y"].min() >= min(v.min() for v in ys.values()) - 5


def test_outlines_from_the_masks(tmp_path):
    import geopandas as gpd
    import shapely

    truth = make_run(tmp_path / "run", sets=("1", "2"), grid=3, masks=True)
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", log=quiet) == 0
    store = tmp_path / "out" / "run.zarr"
    t = table(store)
    attrs = zarr.open_group(store / "tables" / "table", mode="r").attrs
    assert (attrs["region"], attrs["region_key"], attrs["instance_key"]) == ("cell_boundaries", "region", "cell_id")
    shapes = gpd.read_parquet(store / "shapes" / "cell_boundaries" / "spatial" / "shapes.parquet")
    assert len(shapes) == truth["cells"] == t.n_obs
    assert set(shapes.index) == set(t.obs["cell_id"])
    import pyarrow.parquet as pq

    meta = pq.ParquetFile(store / "shapes" / "cell_boundaries" / "spatial" / "shapes.parquet").metadata
    assert b"geo" in meta.metadata
    index = zarr.open_group(store / "shapes" / "cell_boundaries", mode="r").attrs["spatial_index"]
    assert index["version"] == "0.1.0-draft+parquet" and len(index["levels"]) == 1
    # each outline sits on its cell, in the store's (flipped, shifted) frame
    centre = np.array([g.centroid.coords[0] for g in shapes.loc[t.obs_names].geometry])
    assert np.median(np.hypot(*(centre - t.obsm["spatial"]).T)) < 1.0
    # every molecule says whether it is in or near a cell
    import points_zarr as pz

    m = pz.read_dataframe(store / "points" / "molecules", level=0, columns=["unassigned"])
    assert 0 < m["unassigned"].mean() < 0.5  # the test run's cells are 3.5 µm apart: nearly all are near one
    # and nothing without masks
    make_run(tmp_path / "plain", sets=("1",))
    assert prepare.prepare(tmp_path / "plain", tmp_path / "out2", name="p", log=quiet) == 0
    assert not (tmp_path / "out2" / "p.zarr" / "shapes").exists()


def test_some_sets_and_labels_by_name(tmp_path):
    make_run(tmp_path / "run", grid=3)
    one = make_run(tmp_path / "ref", sets=("2",), grid=3)  # the same set 2, to count it
    names = [f"Conv_zscan2_0{i}--{k}" for i in range(3) for k in range(1, 6)]
    h5ad = labels_file(tmp_path / "labels.h5ad", names)
    code = prepare.prepare(tmp_path / "run", tmp_path / "out", name="two", sets=["2"],
                           labels_from=h5ad, log=quiet)
    assert code == 0
    t = table(tmp_path / "out" / "two.zarr")
    assert t.n_obs == one["cells"] and list(t.obs["section"].cat.categories) == ["2"]
    have = t.obs["subclass_name"].astype(str)
    assert set(have[have != ""]) == {"Astro", "Oligo"} and (have == "").sum() > 0
    assert "X_umap" in t.obsm and "X_spatial" not in t.obsm
    assert "X_shifted" not in t.obsm  # a layout of its own, not an embedding
    assert np.isnan(t.obsm["X_umap"][have.to_numpy() == ""]).all()


def test_an_interrupted_conversion_resumes(tmp_path, monkeypatch):
    truth = make_run(tmp_path / "run", grid=3)
    real = pmr._spill_set

    def fail_on_set_2(job):
        if job["set"].id == "2":
            raise RuntimeError("the computer went to sleep")
        return real(job)

    monkeypatch.setattr(pmr, "_spill_set", fail_on_set_2)
    with pytest.raises(RuntimeError):
        pmr.prepare_merfish_run(tmp_path / "run", tmp_path / "out", name="run", workers=1, log=quiet)
    progress = json.loads((tmp_path / "out" / ".molecules.tmp" / pmr.PROGRESS).read_text())
    assert list(progress) == ["1"]

    calls = []
    monkeypatch.setattr(pmr, "_spill_set", lambda job: calls.append(job["set"].id) or real(job))
    lines = []
    r = pmr.prepare_merfish_run(tmp_path / "run", tmp_path / "out", name="run", workers=1,
                                resume=True, log=lines.append)
    assert not r.failed and calls == ["2"]  # set 1 was not read again
    assert any("resuming" in str(m) for m in lines)
    store = tmp_path / "out" / "run.zarr"
    non_blank = sum(v for sid in truth["per_gene"] for g, v in truth["per_gene"][sid].items() if not g.startswith("blank"))
    assert molecules(store) == non_blank
    assert not (tmp_path / "out" / ".molecules.tmp").exists()


def mmc_reference(tmp_path: Path, script: str) -> tuple[Path, Path]:
    """A reference folder with its files kept flat (as /data/allen-brain-cell-atlas) and a
    stand-in for MapMyCells' Python running `script`."""
    import map_my_cell

    ref = tmp_path / "ref"
    ref.mkdir()
    for k in map_my_cell.REFERENCE_FILES:
        (ref / Path(map_my_cell.TAXONOMY_CONFIG["mouse"][k]).name).write_text("x")
    fake = tmp_path / "mmc_python"
    fake.write_text(f"#!{sys.executable}\n{script}\n")
    fake.chmod(0o755)
    return ref, fake


def test_a_missing_reference_is_said_before_anything_runs(tmp_path):
    """A conversion asked to map cell types checks the reference first: a folder without the
    taxonomy's files stops it at once (exit 2), not hours later."""
    make_run(tmp_path / "run", grid=3)
    ref, _ = mmc_reference(tmp_path, "")
    (ref / "gene.csv").unlink()
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", mapmycells=ref,
                           log=lines.append) == 2
    assert any("MapMyCells" in str(m) and "gene.csv" in str(m) for m in lines)
    assert not (tmp_path / "out" / "run.zarr").exists()


@pytest.mark.skipif(sys.platform == "win32", reason="the stand-in Python is a shebang script")
def test_mapmycells_failing_at_the_end_keeps_the_store(tmp_path, monkeypatch):
    """MapMyCells that fails after the store is written (here its Python crashes) does not
    fail the conversion: the store is kept without cell types, the failure is noted in the
    conversion record (not_done), and nothing of MapMyCells is left beside the store."""
    import raw_merfish_fields as rmf

    truth = make_run(tmp_path / "run", grid=3)
    ref, fake = mmc_reference(tmp_path, "import sys; print('out of memory', file=sys.stderr); sys.exit(1)")
    monkeypatch.setenv("MERFISHEYES_MMC_PYTHON", str(fake))
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", mapmycells=ref,
                           log=lines.append) == 0
    t = table(tmp_path / "out" / "run.zarr")
    assert t.n_obs == truth["cells"] and not any("class" in c for c in t.obs.columns)
    assert any("cell types not mapped" in str(m) for m in lines)
    conv = rmf.read_conversion(tmp_path / "out")[1]
    assert "out of memory" in conv["not_done"]["mapmycells"]
    # beside the store: its sidecars and its conversion report, nothing of MapMyCells
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == ["mapping.json", "run.report", "run.zarr", "stats.json"]


def test_a_resumed_run_keeps_finished_molecules(tmp_path, monkeypatch):
    """A run that failed after its molecules were written (MapMyCells, say) resumes without
    writing them again: a finished element has no .molecules.tmp beside it."""
    truth = make_run(tmp_path / "run", grid=3)
    assert not pmr.prepare_merfish_run(tmp_path / "run", tmp_path / "out", name="run", workers=1,
                                       log=quiet).failed

    def no(job):
        raise AssertionError("molecules written again")

    monkeypatch.setattr(pmr, "_spill_set", no)
    lines = []
    r = pmr.prepare_merfish_run(tmp_path / "run", tmp_path / "out", name="run", workers=1, resume=True,
                                log=lines.append)
    assert not r.failed and any("written before (resuming)" in str(m) for m in lines)
    non_blank = sum(v for sid in truth["per_gene"] for g, v in truth["per_gene"][sid].items() if not g.startswith("blank"))
    assert molecules(tmp_path / "out" / "run.zarr") == non_blank


def test_bands_shrink_for_dense_wide_elements():
    import points_zarr as pz

    assert pz.band_for(1_000_000, 2_000) == 800.0  # sparse: the default
    assert pz.band_for(112_843_931, 2_331) == 500.0  # two sets
    assert pz.band_for(1_709_331_981, 11_243) == 100.0  # 18 side by side: one tile row
    assert pz.band_for(10**11, 1_000) == 100.0  # never below a tile


def test_prepare_recognises_a_run_beside_h5ad_files(tmp_path):
    make_run(tmp_path / "run", sets=("1",))
    labels_file(tmp_path / "run" / "combined.h5ad", ["Conv_zscan1_00--0"])
    assert prepare.recognise(tmp_path / "run") == "merfish_run"
    (tmp_path / "bad" / "final_spots").mkdir(parents=True)
    with pytest.raises(prepare.Unrecognised, match="holds no .npz spot files"):
        prepare.recognise(tmp_path / "bad")


def test_metadata_the_run_says_and_the_person_said(tmp_path):
    """RAW-MERFISH step 4: the store records what the run says (an academic
    MERFISH, the lab's own cells) and what a person said, normalised; what
    no one said stays unknown."""
    make_run(tmp_path / "run", sets=("1",))
    said = {"organism": "Mouse", "tissue": "brain", "timepoint": "P56", "meyes_sex": "Male",
            "doi": "https://doi.org/10.1234/abc.5", "genotype": "Strain_Name='C57BL/6J'"}
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", metadata=said, log=quiet) == 0
    attrs = zarr.open_group(tmp_path / "out" / "run.zarr", mode="r").attrs
    m, sources = attrs["meyes_metadata"], attrs["meyes_provenance"]["sources"]
    assert (m["technology"], m["vendor"], m["assay"]) == ("merfish", "academic", "MERFISH")
    assert m["segmentation_source"] == "depositor"
    assert (m["organism"], m["organism_id"], m["tissue"]) == ("mouse", "NCBITaxon:10090", "brain")
    assert (m["timepoint"], m["timepoint_kind"], m["timepoint_days"]) == ("P56", "age", 56.0)
    assert (m["meyes_sex"], m["doi"], m["genotype"]) == ("male", "10.1234/abc.5", "C57BL/6J")
    assert sources["organism"] == sources["timepoint_days"] == "input" and sources["technology"] == "store"
    assert m["disease"] == "unknown" and "license" not in m
    assert "title" not in sources  # the folder's name, not a person's title
    # what the run itself says: the source's id, its sections, its pixel size
    assert m["sample_id"] == "run" and m["meyes_n_sections"] == 1 and m["meyes_sections"][0]["id"] == "1"
    assert m["mpp"] > 0


def test_unknown_and_na_are_answers_not_values(tmp_path):
    """A person's "unknown" (they do not know) and "N/A" (does not apply, or not to be
    stored) are recorded apart, in the provenance, so no one asks again."""
    sys.path.insert(0, str(ROOT / "scripts" / "metadata"))
    import build_metadata as bm

    cols, not_given = bm.from_person({"organism": "mouse", "tissue": "Unknown", "doi": "N/A",
                                      "license": "not applicable", "timepoint": "", "genotype": "WT"})
    assert cols == {"organism": "mouse", "genotype": "WT", "publication_verify_status": "no_associated_publication"}
    assert not_given == {"tissue": "unknown", "doi": "n/a", "license": "n/a"}
    make_run(tmp_path / "run", sets=("1", "2"), grid=3)
    labels_file(tmp_path / "labels.h5ad", [f"Conv_zscan1_0{i}--{k}" for i in range(3) for k in range(1, 6)])
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", labels_from=tmp_path / "labels.h5ad",
                           metadata={"organism": "mouse", "tissue": "unknown", "doi": "n/a"}, log=quiet) == 0
    attrs = zarr.open_group(tmp_path / "out" / "run.zarr", mode="r").attrs
    m, prov = attrs["meyes_metadata"], attrs["meyes_provenance"]
    assert prov["not_given"] == {"doi": "n/a", "tissue": "unknown"}
    assert "doi" not in m and m["tissue"] == "unknown" and m["publication_verify_status"] == "no_associated_publication"
    assert m["meyes_cell_type_levels"] == ["subclass"]  # the labels' taxonomy level
    assert m["meyes_n_sections"] == 2
    import validate_store

    lines = validate_store.validate(tmp_path / "out" / "run.zarr").lines
    assert not [x for x in lines if x[0] == "FAIL"]


def test_cluster_is_not_skipped_for_layout_columns(tmp_path):
    """`section` and `field` are categorical but say where a cell is, not what it is: asked for
    clusters, a raw run gets them (Sam PVT3_7: they were skipped, so no DEG)."""
    make_run(tmp_path / "run", sets=("1", "2"), grid=3)
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", cluster=True, log=quiet) == 0
    t = table(tmp_path / "out" / "run.zarr")
    assert "leiden" in t.obs
    assert "leiden" in json.loads((tmp_path / "out" / "stats.json").read_text())["de_stats"]


def test_workers_half_the_idle_cores_between_4_and_16():
    """The default on a shared server: half the idle cores, at least 4, at most 16."""
    import meyes_common as mc

    assert mc.idle_workers(64, 33.8) == 15          # the lab server, 2026-12-10
    assert mc.idle_workers(64, 0.0) == 16           # idle: no more than 16
    assert mc.idle_workers(64, 60.0) == 4           # busy: never fewer than 4
    assert mc.idle_workers(64, 70.0) == 4           # over-loaded too
    assert mc.idle_workers(2, 0.0) == 2             # a small computer: its cores at most
    assert mc.resolve_workers(7) == 7 and mc.resolve_workers("3") == 3
    assert mc.workers_arg("auto") == "auto" and mc.workers_arg("12") == 12
    with pytest.raises(Exception):
        mc.workers_arg("0")


@pytest.mark.skipif(sys.platform == "win32", reason="the stand-in Python is a shebang script")
def test_mapmycells_works_its_workers_out_again(tmp_path, monkeypatch):
    """"auto" is worked out when the conversion starts and again before MapMyCells, hours
    later on a real run (Sam PVT3_7 kept 5 for hours after the server freed up)."""
    import meyes_common as mc

    make_run(tmp_path / "run", grid=3)
    seen = tmp_path / "argv.txt"
    ref, fake = mmc_reference(tmp_path, f"import sys; open({str(seen)!r}, 'w').write(' '.join(sys.argv)); sys.exit(1)")
    monkeypatch.setenv("MERFISHEYES_MMC_PYTHON", str(fake))
    answers = iter([5, 13])
    monkeypatch.setattr(mc, "idle_workers", lambda *a, **k: next(answers))
    lines = []
    assert prepare.prepare(tmp_path / "run", tmp_path / "out", name="run", mapmycells=ref, workers="auto",
                           log=lines.append) == 0
    assert any(str(m).startswith("workers: 5") for m in lines)
    assert any("MapMyCells: 13 workers" in str(m) for m in lines)
    assert "--n_processors 13" in seen.read_text()

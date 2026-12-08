"""scripts/meyes_analysis.py: the analysis steps an agent runs on an open
dataset (MCP.md pillar D, tier 2), on the committed tiny store."""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pytest
import zarr

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "scripts"
FIXTURE = ROOT / "tests" / "data" / "tiny" / "zarr" / "spatialdata_v3_de.zarr"
sys.path.insert(0, str(SCRIPTS))

# the analysis runs in the pipeline's Python (scripts/requirements.txt)
pytest.importorskip("scanpy")
pytest.importorskip("leidenalg")

import meyes_analysis as m  # noqa: E402


@pytest.fixture()
def env(tmp_path):
    store = tmp_path / "s.zarr"
    shutil.copytree(FIXTURE, store)
    table = m.Table(store)
    return store, table, m.Workspace(tmp_path / "work", len(table.obs))


def test_profile(env):
    store, table, ws = env
    out = m.profile(table, ws, {"genes": [table.genes[0], "NotAGene"], "breakdown": {"column": "celltype", "by": "region"}})
    assert out["cells"] == 30 and out["genes"] == 8
    kinds = {c["name"]: c["kind"] for c in out["columns"]}
    assert kinds["celltype"] == "categorical" and kinds["area"] == "numeric"
    assert {v["value"]: v["cells"] for v in next(c for c in out["columns"] if c["name"] == "celltype")["values"]} == {
        "astro": 10, "microglia": 10, "neuron": 10}
    assert out["markers"]["not_in_panel"] == ["NotAGene"]
    assert out["markers"]["measured"][0]["gene"] == table.genes[0]
    assert out["stored_de_columns"] == ["celltype"]
    assert out["breakdown"]["counts"]["neuron"]["cell_labels"] == 10
    assert out["coordinates"]["median_nearest_cell"] > 0


def test_niche_is_within_the_radius(env):
    store, table, ws = env
    out = m.niche(table, ws, {"name": "N", "anchors": {"column": "celltype", "values": ["neuron"]}, "radius_um": 10})
    inside = ws.obs("niche_N").to_numpy() == "N"
    assert out["cells"] == int(inside.sum()) and out["anchors"] == 10
    # by hand: every cell within 10 of a neuron, the neurons included
    xy = table.coords()
    anchors = xy[table.obs["celltype"].to_numpy() == "neuron"]
    d = np.sqrt(((xy[:, None, :] - anchors[None]) ** 2).sum(-1)).min(1)
    np.testing.assert_array_equal(inside, d <= 10)
    # an excluded label is in neither the anchors nor the niche
    m.niche(table, ws, {"name": "M", "anchors": {"column": "celltype", "values": ["neuron", "astro"]},
                        "radius_um": 10, "exclude": {"column": "celltype", "values": ["astro"]}})
    inside_m = ws.obs("niche_M").to_numpy() == "M"
    assert not inside_m[table.obs["celltype"].to_numpy() == "astro"].any()


def test_unknown_values_name_the_close_ones(env):
    store, table, ws = env
    with pytest.raises(SystemExit, match="Values containing those words: 'neuron'"):
        m.niche(table, ws, {"name": "X", "anchors": {"column": "celltype", "values": ["neuron cells"]}, "radius_um": 5})


def test_recluster_markers_and_save(env, tmp_path):
    store, table, ws = env
    out = m.recluster(table, ws, {"name": "all", "cells": {"column": "celltype", "values": ["astro", "microglia", "neuron"]},
                                  "resolutions": [0.5, 1.0], "label_column": "celltype", "n_pcs": 5, "n_neighbors": 5})
    assert [c["resolution"] for c in out["clusterings"]] == [0.5, 1.0]
    primary = out["clusterings"][0]
    assert sum(c["cells"] for c in primary["detail"]) == 30
    assert ws.obsm("X_umap_all").shape == (30, 2)
    labels = ws.obs(primary["column"])
    assert labels.str.startswith("C").all()

    stored = m.markers(table, ws, {"column": "celltype", "top_n": 3})
    assert stored["stats"] == "stored" and set(stored["values"]) == {"astro", "microglia", "neuron"}
    heat = tmp_path / "h.png"
    computed = m.markers(table, ws, {"column": primary["column"], "genes": table.genes[:4] + ["Nope"], "heatmap": str(heat)})
    assert computed["stats"] == "computed" and computed["genes_not_in_panel"] == ["Nope"] and heat.exists()

    dest = tmp_path / "copy.zarr"
    saved = m.save(table, ws, {"format": "zarr", "dest": str(dest)})
    assert saved["embeddings"] == ["X_umap_all"]
    copy = ad.read_zarr(dest / "tables" / "table")
    assert primary["column"] in copy.obs and "X_umap_all" in copy.obsm
    # the new labels carry DE stats, and the store's own are kept
    assert {"celltype", primary["column"]} <= set(copy.uns["merfisheyes_de"])
    check = subprocess.run([sys.executable, str(SCRIPTS / "validate_store.py"), str(dest)], capture_output=True, text=True)
    assert check.returncode == 0, check.stdout + check.stderr
    # the original store is untouched
    assert primary["column"] not in ad.read_zarr(store / "tables" / "table").obs

    h5 = tmp_path / "copy.h5ad"
    m.save(table, ws, {"format": "h5ad", "dest": str(h5)})
    back = ad.read_h5ad(h5)
    assert back.n_obs == 30 and primary["column"] in back.obs and back.obsm["X_umap_all"].shape == (30, 2)


def test_the_command_line(env, tmp_path):
    store, _, _ = env
    args = tmp_path / "a.json"
    out = tmp_path / "o.json"
    args.write_text(json.dumps({"genes": ["NotAGene"]}))
    run = subprocess.run([sys.executable, str(SCRIPTS / "meyes_analysis.py"), "profile", "--store", str(store),
                          "--work", str(tmp_path / "w"), "--args", str(args), "--out", str(out)], capture_output=True, text=True)
    assert run.returncode == 0, run.stdout + run.stderr
    assert json.loads(out.read_text())["ok"] is True
    args.write_text(json.dumps({"name": "X", "anchors": {"column": "nope", "values": ["a"]}, "radius_um": 5}))
    run = subprocess.run([sys.executable, str(SCRIPTS / "meyes_analysis.py"), "niche", "--store", str(store),
                          "--work", str(tmp_path / "w"), "--args", str(args), "--out", str(out)], capture_output=True, text=True)
    assert run.returncode != 0 and 'ERROR: No column "nope"' in run.stdout


def fake_mmc(tmp_path):
    """A reference folder and a stand-in for MapMyCells' Python that writes its mapping as
    cell_type_mapper does."""
    ref = tmp_path / "ref"
    (ref / "mouse").mkdir(parents=True)
    for f in ("precomputed_stats_ABC_revision_230821.h5", "mouse_markers_230821.json", "gene.csv"):
        (ref / "mouse" / f).write_text("x")
    fake = tmp_path / "mmc_python"
    fake.write_text(f"""#!{sys.executable}
import sys, anndata as ad, pandas as pd
from pathlib import Path
args = sys.argv[1:]
args = args[1:] if args[0] == "-I" else args
query, out = Path(args[1]), Path(args[2])
names = ad.read_h5ad(query).obs_names
out.mkdir(parents=True, exist_ok=True)
pd.DataFrame({{"cell_id": names, "class_name": ["31 OPC-Oligo" if i % 2 else "30 Astro-Epen" for i in range(len(names))],
               "class_bootstrapping_probability": 0.9, "subclass_name": "327 Oligo NN",
               "subclass_bootstrapping_probability": 0.8}}).to_csv(out / "mapping_output.csv", index=False)
print("Gene overlap: 3/3 (100.0%)")
""")
    fake.chmod(0o755)
    return ref, fake


def test_mapmycells_labels_the_cells(env, tmp_path, monkeypatch):
    """MapMyCells runs in its own Python (MERFISHEYES_MMC_PYTHON) against the reference the
    person points to; a stand-in for that Python writes the mapping as cell_type_mapper does,
    and the levels' names become label columns on the right cells."""
    store, table, ws = env
    ref, fake = fake_mmc(tmp_path)
    monkeypatch.setenv("MERFISHEYES_MMC_PYTHON", str(fake))
    r = m.mapmycells(table, ws, {"reference": str(ref), "species": "mouse"})
    assert {"class_name", "subclass_name", "class_bootstrapping_probability"} <= set(r["columns"])
    labels = ws.obs("class_name") if "class_name" in r["columns"] else ws.obs("mmc_class_name")
    assert set(labels) == {"31 OPC-Oligo", "30 Astro-Epen"} and r["gene_overlap"].startswith("Gene overlap")
    # a reference folder without the taxonomy's files: said, not crashed
    (ref / "mouse" / "gene.csv").unlink()
    with pytest.raises(SystemExit, match="lacks what MapMyCells needs"):
        m.mapmycells(table, ws, {"reference": str(ref), "species": "mouse"})


def test_mapmycells_reference_needs_only_its_species(tmp_path):
    """A lab that keeps only the mouse taxonomy can map mouse cells: the reference check
    looks for the asked species' files, not every species'."""
    import map_my_cell

    for f in map_my_cell.TAXONOMY_CONFIG["mouse"].values():
        if "/" in str(f):
            (tmp_path / f).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / f).write_text("")
    assert map_my_cell.resolve_reference_dir(str(tmp_path), "mouse") == tmp_path
    with pytest.raises(FileNotFoundError):
        map_my_cell.resolve_reference_dir(str(tmp_path), "human")


def test_reference_in_species_folder_or_flat(tmp_path):
    """One place decides how a reference folder is read (map_my_cell.reference_layout): the
    files in <species>/ are read as they are; the same files kept directly in the folder
    (/data/allen-brain-cell-atlas) are linked into the scratch folder, and nothing is written
    in the person's folder; what is missing is said before anything runs."""
    import map_my_cell

    files = [map_my_cell.TAXONOMY_CONFIG["mouse"][k] for k in map_my_cell.REFERENCE_FILES]
    nested, flat = tmp_path / "nested", tmp_path / "flat"
    for f in files:
        (nested / f).parent.mkdir(parents=True, exist_ok=True)
        (nested / f).write_text("n")
        flat.mkdir(exist_ok=True)
        (flat / Path(f).name).write_text("f")
    assert map_my_cell.reference_layout(nested, "mouse", tmp_path / "s1") == nested
    linked = map_my_cell.reference_layout(flat, "mouse", tmp_path / "s2")
    assert linked == tmp_path / "s2" / "reference"
    assert all((linked / f).read_text() == "f" for f in files)
    assert sorted(p.name for p in flat.iterdir()) == sorted(Path(f).name for f in files)   # untouched
    assert map_my_cell.check_reference(flat, "mouse") is None
    (flat / "gene.csv").unlink()
    assert "gene.csv" in map_my_cell.check_reference(flat, "mouse")
    assert "does not exist" in map_my_cell.check_reference(tmp_path / "nowhere", "mouse")
    assert "no taxonomy" in map_my_cell.check_reference(nested, "zebrafish")
    with pytest.raises(FileNotFoundError, match="gene.csv"):
        map_my_cell.reference_layout(flat, "mouse", tmp_path / "s3")


def test_mapmycells_writes_into_our_own_store(env, tmp_path, monkeypatch):
    """The person's own store (MERFISHEYES made it here): the labels go into the store itself,
    the probabilities as numbers, the levels with DE stats, readable by anndata and the viewer."""
    import anndata as ad
    import zarr

    store, table, ws = env
    ref, fake = fake_mmc(tmp_path)
    monkeypatch.setenv("MERFISHEYES_MMC_PYTHON", str(fake))
    r = m.mapmycells(table, ws, {"reference": str(ref), "species": "mouse", "into_store": True})
    cols = r["into_store"]["columns"]
    obs = ad.io.read_elem(zarr.open_group(str(store), mode="r")[f"tables/{table.name}/obs"])
    name = next(c for c in cols if c.endswith("class_name") and "sub" not in c)
    assert set(obs[name]) == {"31 OPC-Oligo", "30 Astro-Epen"}
    prob = next(c for c in cols if c.endswith("class_bootstrapping_probability") and "sub" not in c)
    assert obs[prob].dtype.kind == "f" and np.allclose(obs[prob], 0.9)
    assert name in r["into_store"]["de"] and prob not in r["into_store"]["de"]
    meta = json.loads((store / "zarr.json").read_text())["consolidated_metadata"]["metadata"]
    assert f"tables/{table.name}/obs/{name}" in meta          # consolidated: the viewer sees it

"""prepare_folder.write_shapes (SpatialData RFC 4 draft, "tiled
shapes"), judged against the `spatialdata` reference implementation:

- the committed fixture tests/data/tiny/zarr/shapes_rfc4 is what that
  library wrote from tests/data/tiny/zarr/shapes_v1
  (scripts/testdata/make-tiny-tiled-shapes.py); ours, from the same
  polygons, must be the same element: attributes, index arrays, rows, row
  groups;
- where the RFC's branch of the library is installed, its own writer is run
  beside ours on other polygons, and its reader queries ours.

  python -m pytest tests/python/test_tiled_shapes.py -q
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))

gpd = pytest.importorskip("geopandas")
pq = pytest.importorskip("pyarrow.parquet")
zarr = pytest.importorskip("zarr")

import prepare_folder  # noqa: E402

TINY = ROOT / "tests" / "data" / "tiny" / "zarr"
SOURCE = TINY / "shapes_v1" / "cell_boundaries" / "shapes.parquet"
REFERENCE = TINY / "shapes_rfc4" / "cell_boundaries"


def write(tmp_path: Path, gdf, **kw) -> tuple[Path, np.ndarray]:
    store = tmp_path / "s.zarr"
    zarr.open_group(store, mode="w", zarr_format=3)
    order = prepare_folder.write_shapes(store, "cell_boundaries", gdf, lambda _: None, **kw)
    return store / "shapes" / "cell_boundaries", order


def array(element: Path, name: str) -> np.ndarray:
    return zarr.open_array(element / "spatial" / name / "0", mode="r")[...]


def node(path: Path) -> dict:
    return json.loads((path / "zarr.json").read_text())


def same_element(ours: Path, theirs: Path) -> None:
    assert node(ours)["attributes"] == node(theirs)["attributes"]
    for name in ("tile_offsets", "tile_bounds"):
        a, b = node(ours / "spatial" / name / "0"), node(theirs / "spatial" / name / "0")
        assert (a["shape"], a["data_type"], a["chunk_grid"]) == (b["shape"], b["data_type"], b["chunk_grid"])
        assert np.array_equal(array(ours, name), array(theirs, name), equal_nan=True)
    a = pq.ParquetFile(ours / "spatial" / "shapes.parquet")
    b = pq.ParquetFile(theirs / "spatial" / "shapes.parquet")
    rows = lambda f: [f.metadata.row_group(i).num_rows for i in range(f.metadata.num_row_groups)]  # noqa: E731
    assert rows(a) == rows(b)
    assert a.schema_arrow.names == b.schema_arrow.names
    assert a.schema_arrow.field(0).type == b.schema_arrow.field(0).type
    assert a.read().to_pylist() == b.read().to_pylist()
    geo = lambda f: json.loads(f.schema_arrow.metadata[b"geo"])["columns"]["geometry"]  # noqa: E731
    assert geo(a)["encoding"] == geo(b)["encoding"] and geo(a)["geometry_types"] == geo(b)["geometry_types"]
    pandas = lambda f: json.loads(f.schema_arrow.metadata[b"pandas"])["index_columns"]  # noqa: E731
    assert pandas(a) == pandas(b)


def test_same_element_as_the_reference_wrote(tmp_path):
    ours, order = write(tmp_path, gpd.read_parquet(SOURCE), table="table", row_group_rows=8)
    same_element(ours, REFERENCE)
    assert sorted(order.tolist()) == list(range(30))


def test_every_row_group_starts_a_tile_and_offsets_count_the_rows(tmp_path):
    gdf = gpd.read_parquet(SOURCE)
    gdf.attrs = {"transform": {"global": object()}}  # as a frame parsed by spatialdata carries
    ours, order = write(tmp_path, gdf, row_group_rows=8)
    offsets = array(ours, "tile_offsets")
    f = pq.ParquetFile(ours / "spatial" / "shapes.parquet")
    starts = np.cumsum([0] + [f.metadata.row_group(i).num_rows for i in range(f.metadata.num_row_groups)])
    assert offsets[0] == 0 and offsets[-1] == len(gdf) == starts[-1]
    assert set(starts.tolist()) <= set(offsets.tolist())
    assert "table" not in node(ours)["attributes"]["spatial_index"]
    # Read back as any GeoParquet reader would: the same polygons, in `order`
    back = gpd.read_parquet(ours / "spatial" / "shapes.parquet")
    assert back.index.tolist() == gdf.index[order].tolist()
    assert back.geometry.equals(gdf.geometry.iloc[order])
    # Each tile's box holds exactly its rows' polygons
    boxes = array(ours, "tile_bounds")
    for t in range(len(offsets) - 1):
        part = back.iloc[offsets[t] : offsets[t + 1]]
        if len(part):
            assert np.allclose(boxes[t].ravel(), part.total_bounds)
        else:
            assert np.isnan(boxes[t]).all()


def test_beside_the_reference_writer_and_under_its_reader(tmp_path):
    """Needs the RFC's branch of spatialdata (make-tiny-tiled-shapes.py)."""
    reference = pytest.importorskip("spatialdata._io.spatial_index._shapes")
    import shapely
    from spatialdata.models import ShapesModel

    rng = np.random.default_rng(7)
    centres = rng.uniform([-500, 100], [900, 2100], size=(4000, 2))
    polygons = [shapely.Point(c).buffer(r, quad_segs=3) for c, r in zip(centres, rng.uniform(3, 9, 4000))]
    # some in two parts: the column is then written as MultiPolygon
    polygons[::97] = [shapely.MultiPolygon([p, shapely.affinity.translate(p, 20, 0)]) for p in polygons[::97]]
    gdf = gpd.GeoDataFrame({"geometry": polygons}, index=[f"c{i}" for i in range(4000)])
    gdf.index.name = "cell_id"

    ours, order = write(tmp_path, gdf, table="table", row_group_rows=300)
    theirs = tmp_path / "theirs.zarr" / "shapes" / "cell_boundaries"
    theirs.parent.mkdir(parents=True)
    _, their_order = reference.write_shapes_with_spatial_index(
        ShapesModel.parse(gdf), theirs, row_group_rows=300, table="table"
    )
    assert np.array_equal(order, their_order)
    same_element(ours, theirs)

    box = ([0, 500], [300, 900])
    found = reference.ShapesSpatialIndex(ours).query(*box)
    expected = gdf[gdf.intersects(shapely.box(*box[0], *box[1]))]
    assert sorted(found["cell_id"] if "cell_id" in found else found.index) == sorted(expected.index)

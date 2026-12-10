#!/usr/bin/env python3
"""Build the committed tiny tiled-shapes fixture: the cell polygons of
tests/data/tiny/zarr/shapes_v1 as a shapes element with a tile index
(SpatialData RFC 4, "tiled shapes"), written by the reference
implementation so the viewer is tested on what that library writes.

  python scripts/testdata/make-tiny-tiled-shapes.py

Outputs into tests/data/tiny/zarr/shapes_rfc4/cell_boundaries/:
  zarr.json                     the shapes group, with `spatial_index`
  spatial/shapes.parquet        the 30 polygons sorted by tile, GeoArrow,
                                in row groups of about 8
  spatial/tile_offsets/0        the row at which each tile starts
  spatial/tile_bounds/0         the bounding box of each tile's shapes

Needs the RFC's branch of spatialdata (not on PyPI while the RFC is a draft):
  pip install "spatialdata @ git+https://github.com/LucaMarconato/spatialdata@fbc498c3"
"""

import shutil
from pathlib import Path

import geopandas as gpd
from spatialdata._io.spatial_index._shapes import write_shapes_with_spatial_index
from spatialdata.models import ShapesModel

ROOT = Path(__file__).resolve().parents[2]
TINY = ROOT / "tests" / "data" / "tiny" / "zarr"
SOURCE = TINY / "shapes_v1" / "cell_boundaries" / "shapes.parquet"
OUT = TINY / "shapes_rfc4" / "cell_boundaries"

shapes = ShapesModel.parse(gpd.read_parquet(SOURCE))
if OUT.parent.exists():
    shutil.rmtree(OUT.parent)
OUT.parent.mkdir(parents=True)
metadata, order = write_shapes_with_spatial_index(shapes, OUT, row_group_rows=8, table="table")
print(f"wrote {OUT.relative_to(ROOT)}: {len(shapes)} shapes, grid {metadata.levels[0].grid_shape}")

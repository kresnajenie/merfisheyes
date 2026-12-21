# Store layout

What a folder must look like for MERFISHEYES to open it, wherever it is
served from. The profiles for each element are their own documents:
[table](table-profile.md), [points](../points-zarr-spec.md),
[shapes](shapes-profile.md), [image](image-profile.md); the file beside
the store that links them is [mapping.md](mapping.md). The validator that
checks all of this is `scripts/validate_store.py`.

## The folder

```
<folder>/
  <name>.zarr/            the SpatialData store (Zarr v3)
    zarr.json             root group, with consolidated metadata (required)
    tables/<table>/       the cells (table profile)
    points/<element>/     molecules (points spec)
    shapes/<element>/     cell polygons (shapes profile)
    images/<image>/       a multiscale image (image profile)
    labels/<image>/       (read by nothing yet)
  mapping.json            optional: molecules linked by cell, an image (mapping.md)
  annotations/            optional: cell annotations sidecar
  stats.json              optional: what the store holds (MCP-PROTOCOL)
  <name>.work/            not the dataset: a raw run's work folder (below)
  .merfisheyes/           not the dataset: a conversion's bookkeeping (below)
```

### Beside the store

A folder MERFISHEYES converted may hold three more things. None is part of
the dataset. A dropped folder, an upload and the server's classifier skip
them, and so does `prepare.py` reading an output folder. The rule is one
function, `lib/utils/not-dataset.ts` ≡ `meyes_common.not_dataset`.

| Name | What | Why there |
|---|---|---|
| `<name>.work/` | A raw run's work folder: the run rebuilt per set, every molecule (blanks too) with its score, uncompressed for reading in place. It is often larger than the store (Sonia's run: 92 GB beside a 37 GB store). | It is in sight so the person sees it and can delete it once done reprocessing. Converting again (more sets, other answers, images afterwards) reads it instead of the run. |
| `<name>.report/` | A raw run's conversion report (`scripts/raw_merfish_report.py`): `report.html` to read, `report.json` with every number, `image_fields.json` with every field's image placement. Its summary is also in the store (`meyes_report`) and in `stats.json` (`report`). | Beside the store so the person finds it; outside it so the viewer never downloads it with the store's metadata. It outlives the work folder. |
| `.merfisheyes/` | Bookkeeping: `partial/` (the store while it is written), `job/` (status, log), `source.json` (what it was converted from), `analysis/`. | It is hidden because no one opens it, and because a half-written store must never look finished. |

Any other dot-folder, and `__MACOSX`, is skipped too. A file's own name is
not judged that way: a Zarr v2 `.zattrs` is data.

A folder opened by URL is not listable, so its store is found by name: the
`cells` entry of `mapping.json`, else `<folder>/<folder>.zarr`
(`lib/spatialdata/resolveUrl.ts`). A dataset in the app's bucket has the
store at its root or in one folder under it.

## Requirements

1. **Zarr v3** (`zarr_format: 3`), written by zarr-python ≥ 3 or anything
   zarrita 0.7 reads. Zarr v2 stores are not opened.
2. **Consolidated metadata at the root** (`consolidated_metadata.metadata`
   in the root `zarr.json`, as zarr-python's `consolidate_metadata` writes
   it). A public URL cannot be listed; the consolidated metadata is the
   only way the viewer learns what the store holds, and it is read once
   (`docs/specs/LOADING.md`). Write it last: it must name every node.
3. **Root attributes** `spatialdata_attrs: {version}` (what tells a store
   from an image: `lib/spatialdata/resolveUrl.ts`).
4. **Element names**: `tables/<name>`, `points/<name>`, `shapes/<name>`,
   `images/<name>`; a store may hold any combination. The viewer shows the
   cells' scene when there is a table, else the molecules' (a linked folder
   named by `mapping.json`), else the image alone.
5. **Sharded arrays** are read by byte range: the server must honour
   `Range` requests (S3 does). A server that ignores them still works, at
   the cost of whole objects.
6. **A missing key** answers 404, or 403 from a public bucket that cannot
   be listed; the viewer treats both as "not there". Any other status is an
   error.
7. **CORS** for a public bucket: `GET` and `HEAD` from the viewer's origin,
   with `Range` allowed in `AllowedHeaders` and `Content-Range`,
   `Content-Length` exposed; `Timing-Allow-Origin` lets the byte counts be
   measured. The merfisheyes-bil bucket allows the production origin and
   the standard local ports only.
8. **Transforms**: an element's `coordinateTransformations` is a list of
   alternatives, one per output coordinate system (each entry names its
   `output`), as SpatialData writes it; a list whose entries name no output
   (plain OME-NGFF) is a chain. The viewer chooses one **target** system
   (`lib/spatialdata/coordinates.ts`): `global` when every element reaches
   it, else the system the cells' region (the shapes element the default
   table annotates) is identity into — a Visium store has no `global`,
   one system per image. It draws in the region's own coordinates (the
   table's `obsm/spatial`): each element takes its one entry into the
   target, then the inverse of the region's. The image drawn is the finest
   that reaches the target (a Visium full image, else its hires image).
   Points and other shapes are drawn as written and must sit in the
   region's frame (every SpatialData-DB store's do); one that does not is
   left out and named in `openElements`' `problems`. An image's transform
   may be a scale, translation, identity, affine (its x, y part, rotation
   included: a MALDI optical image) or a sequence of them; the image's
   levels stay in its own frame and the placement is one matrix on the
   layer. A table with no `obsm/spatial` draws its cells at the centres of
   the region's shapes (`table-profile.md`).

## What the validator checks

`python scripts/validate_store.py <store.zarr> [--mapping]` reads the store
from disk and reports, per element, the profile's checks; it exits non-zero
on the first failure of a MUST. It is run in CI on the tiny fixtures
(`tests/python/`) and by hand on the real stores; `--root-json <zarr.json>`
checks a store known only by its root (one read through a URL).

Requirement 8 is checked by the same rule the viewer applies
(`coordinate_systems` there, `lib/spatialdata/coordinates.ts` here): the
target, an image that cannot reach it (WARN), and a points or shapes
element whose transforms put it outside the cells' frame (FAIL: it would
be left out). A store whose molecules were converted to the points format
keeps the source element's transforms (`PointsWriter(transformations=…)`);
declaring identity beside cells that declare a scale is the mistake this
catches.

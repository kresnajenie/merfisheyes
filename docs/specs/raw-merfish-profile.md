# Raw MERFISH run profile

What a raw MERFISH run folder must hold for `scripts/raw_merfish.py` to
check it (`meyes_raw_check`) and convert it into one SpatialData store
([RAW-MERFISH.md](../plans/RAW-MERFISH.md)). The baseline is the lab
pipeline as Jess's runs leave it (decode → stitch per set → drop overlap
duplicates → count per cell): "what the data needs to look like before
conversion". Runs processed another way are refused with what they lack
until an adapter brings them to this shape.

The names below (folders, members, columns) are defined once, at the top of
`scripts/raw_merfish.py`.

## Members

| Requirement | Level |
|---|---|
| `final_spots/` holding one `.npz` per **set** (the set's id is the number after `set` in the file name, else the file's stem) | MUST |
| Each spot file's `XF`: float32 or float64, N × ≥ 5, columns `z` (plane), `x`, `y` (stitched pixels), `score`, field (an index into `fovs`); rows grouped by field | MUST |
| Each spot file's `genes`: N strings, one per molecule — panel genes and `blank…` codewords | MUST |
| Each spot file's `pix_size` (µm per z plane, x pixel, y pixel — x and y equal) and `fov_size` (planes, pixels, pixels) | MUST |
| Each spot file's `fovs` (field names) and `pos_fovs_pix` (each field's x, y corner in the set's stitched pixels; a field spans `pos + [0, fov_size)`) | MUST |
| `.npz` members stored, not deflated, so they are read in place and in pieces | SHOULD (a deflated member is read whole: slower, more memory) |
| `final_matsWithGFP/` or `final_mats/` holding `<field>--mat.npz` for every field of every set, matched by name to `fovs` | MUST for cells |
| Each mat's `Mcells` (cell names, unique across the run), `Mgenes` (the panel, blanks included, the same in every mat), `Mcounts` (cells × genes, molecules per cell), `Xum` (cells × 3: z, x, y in µm, the set's frame) | MUST for cells |
| A mat's `ctsGFP` (GFP spots per cell) | MAY — read as `gfp_count` |
| `POS/pos_<K>.txt`: the stage positions imaged, one line a field, a field's number its line's | MAY — the check flags fields imaged but never decoded (a decode stopped early leaves holes) |
| `Segmentation2d/<field>--<anything>--segm.npz`: `segm`, a 3-D label mask (z, x, y — axis 1 is XF's x) downsampled in x and y; `shape`, the field's full size (`[50, 3000, 3000]`). A label is its cell's number: `Mcells` = `<field>--<label>` | MAY — gives the cells' outlines and which molecules are in a cell |
| `<folder>/mosaics/<…>set<K>_frameall_col<c>.tiff` (or `mosaics/` at the top): a set's stitched image per colour, float32, as the lab's mosaic notebook writes it (max over z, every 5th pixel, fields at their stage positions); also `<round>__set<K>_col<c>.tiff` with no frame tag (another decoder's: every 3rd pixel, transposed); `_annot.png` and single-frame mosaics are not read | MAY — placed under the cells (below) |
| `GFP_xfit/XGFPF_set<K>.npz`, an h5ad of the run | MAY — GFP spots wait (RAW-MERFISH step 3c); an h5ad's labels join by cell name |
| Pickles (`*.pkl`) | never opened: loading one runs code |

## Rules the pipeline has already applied

- **Score**: molecules are kept at `score > -0.5` (`allth3`). No threshold is
  applied again; `score` is kept on each molecule.
- **Overlaps**: neighbouring fields overlap (~14 µm on a 3,000-pixel field).
  A molecule is kept only in the field whose centre is nearest, by Chebyshev
  distance — `KDTree(centres).query(xy, p=inf)` keeps a molecule when the
  nearest centre is its own field's. The **spots are already
  de-duplicated**; the **mats are not**: the same rule is applied to each
  cell's `Xum` x, y against the field centres (`pos_fovs_pix + fov_size/2`,
  in µm) when cells are read.
- **Fields imaged twice**: the lab's runs image a set's first fields (00,
  01) again as its last two, a few pixels apart. A cell goes to the nearer
  copy's centre; an exact tie (Chebyshev distances tie whenever x
  dominates) goes to the lower index. The lab's own runs split such ties by
  sub-pixel stage positions that the saved float32 `pos_fovs_pix` no longer
  hold, so a run's cell count can differ from the lab's h5ad by a cell or
  two: 313,075 vs 313,076 (`20260326_WT_BRBB_Mer`), 296,057 vs 296,058
  (`MouseA56`). Any other pair of fields within 5 % of a field's width is
  flagged.

## Units and frames

- µm = `XF[:, :3] × pix_size` (z, x, y); `Xum` is already in µm, in the
  same frame.
- Each set is its own frame, its origin at the set's lowest field corner.
  Sets do not share coordinates; in a store each set is a `section`,
  shifted onto a grid.
- A set's frame has y going down (stitched image pixels); the viewer draws
  +y upwards. A store flips y so each section reads as in the lab's own
  plots, and lays the sections on a grid read left to right, top to
  bottom: x = x_set + dx, y = dy − y_set, each set's dx, dy in the table's
  `uns['merfisheyes_sections']` (back: x − dx, dy − y). No rotation: the
  fields' own orientation is right as written (cells imaged twice in an
  overlap sit within a micron of their twin only as written).
- **z.** Molecules are flat unless the conversion keeps z (`--keep-z`,
  `keep_z`; the agent suggests it for raw runs): then each molecule's z in µm
  (`XF` z × the plane step; final spots: their `z_um_abs`) — the depth inside
  its own section. Cells (their molecules' mean x, y), outlines (a mask over
  every plane) and images (projections) stay flat; sets are not stacked
  into one volume. The store's conversion record says `keep_z`.

## Identity and blanks

- A field is `fovs[i]` of its set; a cell is its `Mcells` name.
- Molecules carry no cell id.
- A codeword whose name starts with `blank` is a blank: counted for QC (the
  misidentification estimate is the blank fraction), never drawn as a gene.

## Masks, outlines and molecules in cells

- A mask voxel (z, i, j) sits at `((z, i, j) × resc + (0, corner_x,
  corner_y)) × pix_size` µm in the set's frame, `resc` = `shape` / mask
  shape (`[1, 3, 3]`), corner = the field's `pos_fovs_pix`. A label's
  centroid by this rule equals its cell's `Xum` (to 0.0002 µm).
- A cell's outline is the union of its voxels over the planes, traced and
  simplified (0.3 µm); it goes into the store as `cell_boundaries`, placed as
  the cells are.
- A molecule is in a cell when it lies in or within 2.5 µm of a voxel of any
  label of its own field's mask — the lab's rule for counting it (Step5:
  the nearest voxel within 2.5 µm). The store keeps whether, not which:
  each molecule's `unassigned` (0 or 1), as other converters write it.

## Final spots (a decoder's own output, field by field)

A second input shape, read by `scripts/raw_merfish_final.py` and brought to
the baseline above (RAW-MERFISH step 4f):

| Requirement | Level |
|---|---|
| Files `<anything>--<group>--<field>--_set<K>.npz`, one per field, decode group and set, in one folder per version | MUST |
| Each file's `XF` (molecules × columns) with `header` naming them; `x_um_abs`, `y_um_abs` among them (µm in the set's frame); `genes`, one per molecule | MUST |
| `z_um_abs`, `score`, `cell_id` (0: in no cell) | SHOULD — without `cell_id` there are no cells |
| `x`, `y`, `z` (the decoder's pixels and planes): the pixel size and z step, from `x_um_abs = px·x + corner`; a fit that is not a plain scale is refused | MAY — else 1 µm a pixel |
| `cellinfo` with `header_cells` (`cell_id`, `volm`, `vol_nuc`) | MAY — volumes only; positions are not read (they differ by group) |
| A segmentation in a folder beside the version's: one file per field and set, named `<field>--…set<K>…npz`, holding `segm` (a 2-D or 3-D integer label mask, z × x × y, axis 1 the molecules' `x`) and `shape` (the field's full size in pixels) — the baseline's `Segmentation2d` format | MAY — the cells' outlines; without it cells are points |
| `cell_id` = field number × 10^k + the cell's label in that field's mask | MUST for outlines |
| Mosaics in the run's locations (the Mosaics section: `<round>__set<K>_col<c>.tiff`, several rounds a folder, on other shares) | MAY — placed under the cells as any run's |

- Molecules are trusted as placed, filtered and de-duplicated; nothing is cut
  again (a stricter score cutoff only when asked). A field's molecules are all its groups'; a group's file that is
  missing or unreadable leaves that field without it (said).
- A cell is one `cell_id` per set: counts summed over fields and groups,
  placed at its molecules' mean, written (as `set<K>--<cell_id>`) into the
  mat of the field whose centre is nearest, so the baseline's overlap rule
  reads it once.
- Outlines: of the run's segmentations (Sonia's: `fine3dsegm`, `fine3dsegmV2`,
  nuclei), the one whose labels the molecules were counted in — the most of
  a sample field's own-cell molecules in or within 2.5 µm of their label in
  2-D, at least half (hers: 93 % against 4 % and 2 %). A cell's outline is
  its own field's mask (the field its id names), over every plane, as the
  baseline traces it. Masks are read, never used to assign molecules again.
- `XF` in the baseline: `z / z_step`, `(x_um_abs − origin) / px`,
  `(y_um_abs − origin) / px`, `score`, field; the origin is the set's lowest
  field corner; a field's width is its pixels' 99.9th percentile rounded up
  to a hundred.

## Mosaics

- A mosaic was stitched from the fields' **stage** positions; the spots from
  refined ones. The two disagree by a few µm, differently per field
  (MouseA54 set 10: 6.8 µm median, 11 at most, a 10 µm jump across a column
  of fields never imaged), so no single transform places it. The cells do
  (`scripts/raw_merfish_images.py`): axis flips and scale by correlating the
  mosaic with the set's cell density (10 µm grid); then, in passes until the
  measured fields stop changing, each field's shift that lays its cells on
  the mosaic (1 µm, sub-µm peak; a weak peak is not trusted) and an affine
  through the trusted fields; each field's footprint is sampled through the
  affine plus its own residual, overlaps by the nearest field centre (the
  cells' rule). Fields too faint to measure take the affine (about 2 µm).
- A store holds **one** image element (the viewer draws one): every chosen
  folder, a channel per folder and colour (`H0_final col3`), on the cells'
  section grid (shifted, y flipped), uint16 (negative values 0), at
  5 × the spots' pixel size. Each set's placement — fields measured and
  trusted, shift before and after, scale, rotation — is the element's
  `merfisheyes_placement` attribute.
- **Names.** A `mosaics/` folder holding several rounds
  (`A1_Htt_Nup98__set1_col0.tiff`, `A2_LamA_B__set1_col0.tiff`), or sitting
  at the top of a run location, gives one mosaic per round, named by the text
  before the set; otherwise one per folder, named after the folder holding
  `mosaics/`. The same name in two locations takes the location's share.
- **Orientation and scale.** The coarse fit tries the mosaic as it is and
  transposed (rows = the set's y), each with both flips; the scale is
  searched around the notebook's (5 × the spots' pixel) and, when the
  mosaic's size says one more than 10 % away (the set's extent over its
  pixels), around that one too. The store's grid takes the mosaics' own
  resolution the same way.
- **A run in several locations.** A run is often spread over shares
  (`/media/Papaya2/<run>` spots, `/media/Papaya1/<run>` and
  `/media/bbfish124/<run>` mosaics). Its locations are its folder, the same
  folder path on the other mount points beside its own (read from
  `/proc/mounts`; each asked at once and waited for up to 20 s — a share that
  does not answer is named, not waited on), and `--also` folders. Mosaics are
  looked for in each (the folder's own `mosaic*` folders when it has any; else
  three levels down). A run with one location reads as before.
- A set whose mosaic does not correlate with its cells (peak < 0.15) is left
  out with a warning; a set with fewer than 4 trusted fields is placed by
  the coarse fit alone (±10 µm), with a warning.
- **Images added afterwards.** A store converted without images is given
  them alone (`raw_merfish_images.py --add-to OUT`, `add_images`): the run,
  its layout, its work folder and its locations are read from the store's
  conversion record; the store's images (if any) are replaced, nothing else
  is rewritten; stats.json, the metadata and the record (`images` or
  `mosaics`, `images_added_at`) are brought up to date and the store is
  validated. Final spots need the conversion's work folder (where each cell
  is); a run saved field by field takes its images from the raw stacks while
  it is built, so is converted again instead.

## The conversion report

Every raw conversion ends with a report (`scripts/raw_merfish_report.py`, RAW-MERFISH step 5h):
what was converted, with which answers and thresholds, and how well its parts line up. It is
written to `<name>.report/` beside the store (`report.html`, `report.json`, `image_fields.json`),
summarised in the store's root attribute `meyes_report` (`version`, `verdict` ok | check,
`warnings`, a few numbers a set and a round, `file`) and in `stats.json` (`report`). It is reported,
never corrected: nothing is moved by it. A failed report is logged and does not fail the conversion.
`python scripts/raw_merfish_report.py OUT` writes it again for an output converted before.

| Part | Measured from | Over |
|---|---|---|
| Cells to their outlines: offset, share inside, a whole field shifted | the store (cells, outlines) | every cell |
| The build's own record: stage fit (fields), pixel fit, segmentation match, fields short or skipped (final spots) | the work folder's `fields_report.json` / `final_report.json` | every set |
| Molecules against their field's mask: inside (3-D, 2-D), in or within 2.5 µm of a cell, depth to their cell's mask | the baseline spot files and masks | 8 tissue-rich fields a set, ≤ 1 M molecules each |
| Seams: the same whole cell in two neighbouring fields' masks | the masks | each sampled field and its right and lower neighbours |
| Images, per round and set: placed own / borrowed / left out, fields moved by their own measure, every field's distance to its cells on the written image | the image's `merfisheyes_placement` and `image_fields.json` | every field |

The work folder's parts are left out, and said so, once it has been deleted. The thresholds a set
is flagged at are `WARN` in the script and in the report's own table.

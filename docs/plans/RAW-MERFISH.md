# Plan: raw MERFISH runs, checked and converted on the researcher's computer

A researcher with a raw MERFISH run — the lab pipeline's `.npz` output —
asks the agent to sanity-check it, convert it into one finalized
SpatialData store, and view it. Today they convert the `.npz` files into
something MERFISHEYES accepts (h5ad, a molecule table…) themselves, upload
it, and wait for it to process and load. Locally, the MERFISHEYES extension
does all of it in its own Python, once, and the viewer streams the store
from their disk: nothing uploaded, nothing reprocessed.

This is a pillar of the local extension ([MCP.md](MCP.md) pillar D item 7).

Keep this file current: a step that changes a fact or a decision edits it
in the same commit.

> **Status (2026-11-28): steps 0–2 done** (the check, the conversion; the
> converted store viewed and confirmed by the user). Step 3: 3a outlines and
> 3b molecules-in-cells done (viewed by the user); GFP spots wait for their columns.
> Step 4 (the agent's workflow, metadata asked and recorded) built 2026-11-28; its
> gate waits on the user's run in Claude Desktop. 3d (mosaics under the cells)
> built 2026-11-28, tested on MouseA54. Second of Jess's runs converted:
> MouseA54 Sample3. §4 is
> answered: Jess's processed runs are the baseline — the shape a run must
> have before conversion.
>
> **2026-12-03:** step 4b built — field-by-field runs (Sam's PVT3_7 sets 1–2,
> Mahsa's ABI set 1) stitched from the camera flags and the overlaps, and
> converted through the same `prepare_merfish_run.py`; cell cutoff, Leiden
> clusters and MapMyCells (`meyes_mapmycells`) added. Not yet wired into
> `meyes_raw_check` / `prepare.py`'s recognition; Sam's other 22 sets wait on
> the user.
>
> **2026-12-04:** step 4c built (0.5.0) — a field-by-field run is recognised
> from any folder inside it, its ambiguities are questions with suggestions,
> the store records the run and the answers (`meyes_conversion`) so "the
> remaining sets" grows the same store, long steps run detached and outlive
> the session, and MapMyCells writes into the person's own store. Measured on
> Sam's sets 1–4. The other 20 sets wait on the user.
>
> **2026-12-05:** step 4d (0.5.1) — what the first test session on all of
> Sam's run showed, and the improvements the user asked for: decodes of
> another library are no longer offered (PVT3_7 holds BRBB and Thalamost),
> whole-cell masks before nuclear ones, the first listing warns and reports
> progress, a run converted before suggests its answers, a conversion
> re-estimates after each set, finished jobs notify, the work folder is
> deleted on request, the runner stops by a file (Windows) and runs in CI on
> macOS and Windows, tool descriptions trimmed; `develop` merged in.
>
> **2026-12-07:** step 4e (0.5.2, built, not released) — a long job never
> stops to ask, and keeps to one folder. The full run of Sam's PVT3_7 (0.5.0)
> stopped three times. Unreadable fields are now skipped and unplaceable
> sets left out, then tried again by the same call. The run's orientation is
> taken when it leads clearly. The work folder is `<output>/<name>.work`, in
> sight (since 0.5.10). The rest of what the conversion keeps is in
> `<output>/.merfisheyes/`. MapMyCells drops its query copies.
>
> **2026-12-21:** step 5h built — the conversion report: every raw conversion
> writes `<name>.report/` (report.html, report.json) beside the store, with what
> was converted, the thresholds used and how well molecules, outlines, fields
> and every image round line up; summarised in the store (`meyes_report`).

## 1. Facts

### 1a. The baseline: Jess's runs (2026-11-27)

Jess's runs under `/media/guacamole/Jess/NeuronTracing/` (read only):
`20260326_WT_BRBB_Mer` (18 sets, 115 GB of spots), `MouseA56` (20 sets,
with GFP), `MouseA54/20260522_Sample3` (with GFP). Her notebooks
(`BRBB_MERFISH_analysis/NeuronTracing/Step4_RNAMosaic`, `Step5_cellbyGene`,
`Step6_Scanpy`) are how they were made.

**`final_spots/spots_allth3_final_set<K>.npz`** — one file per set, every
member stored uncompressed (so read in place, in pieces):

| member | content |
|---|---|
| `XF` | float32 N × 5: `z` (plane, × 0.4 µm), `x`, `y` (stitched pixels, × 0.108333 µm), `scoreA`, field index into `fovs` |
| `genes` | `<U13`, one name per molecule (4 GB for 78 M molecules — larger than `XF`); 500 genes + 125 `blankNNNN` |
| `pix_size` | `[0.4, 0.108333, 0.108333]` µm for z, x, y |
| `fov_size` | `[50, 3000, 3000]` planes / pixels |
| `pos_fovs_pix`, `fovs` | each field's stitched position (pixels) and name (`Conv_zscan9_00`) |

- **De-duplicated already**: a molecule is kept only in the field whose
  centre is nearest (Chebyshev distance, `KDTree(...).query(p=inf)`,
  Step4). Checked in the data: density in overlaps 12.2 vs 13.8 per bin
  elsewhere; 97 % of overlap molecules sit in their nearest field.
- **Score-filtered already**: `scoreA > -0.5`. Blanks are still there.
- A set is one tissue section: the 18 sets of `20260326_WT_BRBB_Mer` are
  serial sections imaged at separate places on one slide, ~2 mm apart, none
  overlapping (`POS/pos_K.txt`; confirmed with Jess, 2026-11-28). Nothing is
  stitched between sets.
- One stitched frame per set, origin at the set's lowest field
  (`Pmin`); µm = `XF[:, :3] × pix_size`.
- Rows are ordered by field; within a field they are not spatially ordered,
  so evenly spaced blocks are a fair sample. Reads: 370 MB/s contiguous, ~20
  ms per scattered read on the share; 64 blocks of 4,000 rows ≈ 3.5 s a set.
- Molecules carry **no cell id**.

**`final_mats/<field>--mat.npz`** — per field: `Mcells` (`Conv_zscan9_00--1`,
unique across the run), `Mgenes` (the 625), `Mcounts` uint32 cells × 625,
`Xum` (z, x, y µm, the set's frame). **Not de-duplicated**: 402,576 cells
in the 1,220 files of `20260326_WT_BRBB_Mer` vs 313,076 after Step6's rule
(set 9: 18,552 → 14,126; every dropped cell is in an overlap). Loading all
1,220 takes 2.4 s. Molecules were assigned to cells by distance to the
segmentation's pixels (≤ 2.5 µm, Step5).

**`final_matsWithGFP/`** (GFP runs) — the same files plus `ctsGFP`, GFP spots
per cell. **`GFP_xfit/XGFPF_set<K>.npz`** — GFP spots, float32 N × 8
(columns not yet known).

**`Segmentation2d/<field>--<run>_set<K>--segm.npz`** — `segm` uint16
(50, 1000, 1000) per field, downsampled 3×.

**Her finished h5ad** (`combined_adata_control.h5ad`) — 313,076 × 500,
`obs_names` equal to `Mcells`, MapMyCells labels, leiden, UMAP, blanks in
`obsm['X_blank']`, `X_spatial_z` per-set µm, `X_spatial` sets side by side.

### 1b. Other layouts (2026-11-24, the runs under `/data`) — not the first target

**Spot files** — `saveDecodedFinalV1--MERFISH_Analysis[_groupN]--Conv_zscan__NNN--_setK.npz`,
one per field of view (FOV) per set, in `FinalDecodedSpots/`,
`final_spots*/` or `final_spots_corrected/`:

| key | content |
|---|---|
| `XF` | float32 (float64 in Snonia's runs), N × 17–18, one row per molecule |
| `header` | `XF`'s column names: `z, x, y` (in the field), `abs_brightness, cor, brightness, color, mean_bightness_variation, mean_distance_variation, index_from_XH_pruned, score, cell_id, ifov, iset, [in_nuc], z_um_abs, x_um_abs, y_um_abs` |
| `genes` | one name per molecule; about half the codewords are blanks (`blank0062`) |
| `cellinfo` | one row per cell |
| `header_cells` | `cell_id, volm, zc, xc, yc, z_um_abs, x_um_abs, y_um_abs` |

**Variants** — the 2025-04-01 3×3 run uses `XFall` / `genesall` and has
no `cellinfo`; `in_nuc` is in some runs only; dtypes differ. Detection must
go by the keys and columns a file holds, not its name.

**Beside the spots** — `Segmentation/*dapi_segm.npz` (label masks, int32
(30, 1000, 1000) for a (30, 3000, 3000) field: downsampled 3×),
`mosaics/*.tiff` (stitched images; 51 GB in Roy's run), `DataFrames/*.pkl`
(the lab's downstream tables; pickles, not opened: loading one runs code).

**Scale**

| run | size | FOV files | molecules |
|---|---|---|---|
| Roy, `RoyEdu_C_ASO_4week__1mopInj_11_21_2023` | 29 GB | 1,220 | 661 M (sets 206 M / 230 M / 226 M) |
| Stephen, `ALSspinalcord_DCSSBB_11_30_23/final_spots_corrected` | 100 GB | 10,210 | not counted |
| Snonia, `HttHuman_Snonia__08_03_2023/final_spots4` | 1.7 TB (folder) | 75,642 (folder) | not counted |

**Geometry and identity**
- Fields are ~326 µm wide on a ~312 µm step: neighbours overlap by
  ~14 µm, so molecules and cells in the overlaps appear in two files.
- `cell_id` repeats across fields (the same range in every FOV; 0 =
  unassigned). A cell is (set, FOV, cell_id).
- 62–78 % of molecules are assigned to a cell (Roy, first FOVs of set 1).
- Molecule counts come from the `.npy` headers inside each `.npz` without
  loading the arrays: all 1,220 of Roy's files in ~35 s on a cold disk.

**What exists to build on** — `transcripts_to_points.py` / `points_zarr.py`
write the streamed molecule element out of core (70 M rows ≈ 1 min, 1 GB;
Roy's run ≈ 10 min, to be measured); `prepare.py` dispatches by content;
`de_stats.py`, `validate_store.py`, `image_to_ome_zarr.py`; the extension's
analysis jobs (`scripts/meyes_analysis.py`, `src/local/analysis.ts`).

## 2. Shape

```
run folder (final_spots/ + final_mats[WithGFP]/, the baseline in §1a)
  │  meyes_raw_check          a minute: headers + blocks + the mats → summary, plots, flags
  │  (the agent asks the person: sets, which h5ad's labels, where the output goes)
  │  prepare.py → prepare_merfish_run.py   a job, resumable, progress per set
  ▼
<run>.zarr   points (molecules) · table (cells × genes) · one section per set
  │          [later] GFP spots · image (mosaics) · shapes (segmentation)
  ▼
meyes_open_local → viewer on the person's computer → meyes_view_* / analysis tools
```

## 3. Steps

One module, `scripts/raw_merfish.py`, reads the baseline (detect, members
in place, decode gene names, the overlap rule); the check and the
conversion both use it.

**0. The format written down.** *Done 2026-11-27.* `docs/specs/raw-merfish-profile.md`: what a
run folder must hold (§1a), required and optional members, units, sets →
sections, the overlap rule, cell identity, blanks, GFP. Detection goes by
members and columns, not names; a folder that is not the baseline is
refused with what it lacks (the §1b layouts among them). Gate: Jess's three
runs recognised; a §1b run refused with a reason. **Met**: `raw_merfish.py
detect` reads `20260326_WT_BRBB_Mer` (18 sets, 1.71 B molecules, 1,220
mats), `MouseA56` (20 sets, 908 M, 1,158 GFP mats) and `MouseA54/…Sample3`
(21 sets, 502 M); Roy's run is refused ("per-field saveDecodedFinalV1
files: that layout is not read yet").

**1. The sanity check — `meyes_raw_check` (about a minute).** *Built
2026-11-27* (`scripts/raw_merfish.py check`, the tool in
`src/tools/analysis.ts`, a job like the analysis steps;
`tests/python/test_raw_merfish.py`). Python in the extension's environment
reads headers, 8 blocks of 50,000 molecules per set and the mats:
- summary per set: fields, molecules, cells before / after the overlap rule,
  **blank fraction** (misidentification estimate), score range, extent in µm;
  for the run: the panel, genes with too few molecules;
- plots, returned as images: (a) every set's cells at their µm position,
  coloured by one gene's molecules per cell (from the mats: seconds); the
  `XF` + `genes` plot — every molecule of each chosen gene in one set, one
  full pass through that set's `genes` and `XF`; (b) the field grid per set,
  coloured by molecules per cell or blank fraction (a failed or dim field
  stands out); (c) per-gene counts against the blanks;
- flags: missing fields (in `fovs` but no mat, or the reverse), fields with
  few molecules or a high blank rate, spots that look not de-duplicated,
  sets of very different depth.

Gate: `20260326_WT_BRBB_Mer` checked in under a minute, plot (a) included.
**Met** (2026-11-27, read from the lab share): 11 s for all 18 sets (cells,
fields, codewords), 31 s with every Slc17a7 and Gad2 molecule of set 1
(35 M molecules scanned); 2.5 GB peak. MouseA56 10 s, MouseA54 11 s.

What it taught (kept here, the reasons for the code):
- Molecules can't be sampled spatially in seconds on the share: random
  reads cost ~15 ms each and are served one at a time (np.memmap page
  faults worse still), while contiguous reads run at ~370 MB/s; within a
  field, rows run along x, so a block is a stripe. Hence cells (mats) for
  the all-set picture, contiguous blocks for the statistics, a full pass
  for the molecule plot. Members are read with `os.pread`.
- Gene names are mapped by a hash of their characters, not `np.unique`
  (a set's `genes` is 4–7 GB of `<U13`).
- The overlap rule on the mats reproduces her h5ad to within a tie per run
  (the profile's "Fields imaged twice").
- Thresholds that held on three runs: a field is flagged below half its
  set's median molecules per cell or above 3× its blank fraction; a set
  outside ½–2× the run's median molecules per cell or per field; genes
  below the median blank; blanks above 10× it. MouseA54's flags were real:
  set 13 at 0.3× the run's molecules per cell, set 21 at 9.2× (another
  library?), 5 fields with no mat, 29 with no GFP mat.

**2. Full conversion → one SpatialData store — `prepare_merfish_run.py`, a job.**
*Built 2026-11-27* (`scripts/prepare_merfish_run.py`, `prepare.py`'s
`merfish_run` kind with `--sets`, `--labels-from`, `--resume`;
`meyes_open_local(path, sets, labels_from, output)` converts as a job
(`trackJob`) that resumes from `<output>.partial`;
`tests/python/test_prepare_merfish_run.py`). Decisions taken with the user
(2026-11-27): the output goes where the person says (default the cache);
a few sets can be converted first; molecules get no cell id until the
outlines exist (step 3). Blanks follow the shared gene filter
(`should_filter_gene`): out of the drawn molecules and of `X`, counted per
cell as `n_blank`. `score` is not written on the molecules (4 bytes × every
molecule for a column the viewer does not use; the run is already
filtered) — a change from §4.2's first wording.
`prepare.py` recognises the run by content, so `meyes_open_local(<run>)`
works. Per set (resumable — a laptop that sleeps continues at the next set):
- molecules: the points element — gene, µm x / y (z with `--keep-z`),
  `section` (copied to the feature-major order), `field`; blanks out;
- cells: the table from `final_matsWithGFP` when present, else
  `final_mats`, with Step6's overlap rule applied to `Xum`; counts × the 500
  genes; blank counts per cell (`n_blank`), `gfp_count` from `ctsGFP`;
  DE stats as for every store. An h5ad of the same run, when the person
  names one, adds its labels and embeddings by cell name;
- sections: one per set, on a grid read left to right, top to bottom (as
  `combine_slices_v3.py` does: rows along −y; 250 µm apart), y flipped so
  each section reads as in the lab's plots (§4.6): x = x_set + dx,
  y = dy − y_set, the shifts in the table's `uns['merfisheyes_sections']`.
  One spatial frame only (`obsm['spatial']`); from an h5ad, only
  embeddings (`X_umap`, …) are taken, not its layouts (`X_shifted`);
- then `stats.json` and `validate_store.py`.

Gates: `20260326_WT_BRBB_Mer` converted here, time and peak memory in
[BUDGETS.md](../specs/BUDGETS.md); molecule counts equal the files',
cell counts equal her h5ad's (313,076); molecules land on their cells;
the same conversion on a 16 GB laptop.

Measured (2026-11-27, lab share → local NVMe, 4 workers): sets 1 + 9 of
`20260326_WT_BRBB_Mer` — 21,022 cells (all matched to her h5ad's labels),
111.8 M molecules (1.03 M blanks left out) — in 252 s: 44 s reading, 167 s
building the first level (single-threaded, `points_zarr.finish`), 18 s DE
stats; 1.7 GB store; 5.2 GB peak; `validate_store.py` passes. Molecules
land on their cells: per gene, a cell's count correlates with the molecules
within 5 µm of its centre at r = 0.70–0.78 (0.05–0.26 with the cells
moved 40 µm).

The whole run (2026-11-27, same setup): 313,075 cells (313,075 matched to
her h5ad's labels; her 313,076th is the tie in the profile), 1,695,800,334
molecules (13.5 M blanks left out) — equal to the spot files' count less
the blanks — in 47 min (9 min reading, 30 min the first level); a 22 GB
store (13 bytes a molecule); validates. **Peak 26 GB**: pass B of the
points writer sorts one 800 µm band at a time, and 18 sections side by side
make a band 21 mm wide — 120 M molecules at ~140 bytes each. Fixed by sizing
the bands to the data (`points_zarr.band_for`: ~25 M points a band, a whole
number of tiles): sets 1 + 9 then peak at 3.7 GB (was 5.2). The whole run
again: **6.0 GB peak, 23 min** (7 min reading, 9 min the first level —
thinner bands sort faster too; the share was partly cached the second
time), the same counts and store, validates. Under the 16 GB a laptop has.
The store, for checking by hand: `/data/merfisheyes_claude_extension/raw
conversion tests/brbb_full` (22 GB).

Checked by hand (2026-11-28, the user's Claude session, an audit of that
store against the raw files): cells' positions and counts equal the mats'
exactly; molecules on their cells (log-correlation of gene fractions
0.997); the fields' orientation right as written. Found and fixed: her
h5ad's `X_shifted` (another layout of the sets) was carried as an
embedding — now only embeddings are taken; the grid's rows went up and each
section showed upside down (the viewer draws +y upwards) — rows now go
down and y is flipped (§4.6); 80 fields imaged but never decoded in 7 sets
(`POS/pos_K.txt` lists more than the spot files hold: a decode stopped at
field 90) — upstream, now flagged by the check and logged by the
conversion. Left as is: the repeated fields at each set's end (her
de-duplication split those tiles' molecules between the two copies, so
dropping one leaves holes); the viewer's default molecule genes (Igfbpl1,
Drd1, Th, hard-coded for every dataset in `lib/utils/auto-select-genes.ts`)
— the viewer's, not this plan's. Reconverted with the fixes (2026-11-27):
32 min, 6.0 GB peak, same counts, validates; per section the molecules'
extent equals the cells' within 2 µm; set 1 top-left, sets 16–18 the
bottom row; the copy in `raw conversion tests/brbb_full` replaced.

Still open: the 16 GB laptop itself; the first-level build is
single-threaded (`points_zarr.finish`, shared by every molecule
converter) and is most of the time.

**3. Outlines, molecules in cells, GFP spots, images.** In order:

- *3a, outlines — done 2026-11-28.* `Segmentation2d` masks → one polygon a
  cell (`shapes/cell_boundaries`: the union of its voxels over the planes,
  traced, simplified 0.3 µm; placed as the cells), the table annotating it
  (`region`, `instance_key` `cell_id`). The placement rule reproduces her
  centroids to 0.0002 µm (profile). `--no-outlines` leaves them out.
- *3b, molecules in cells — done 2026-11-28.* Each molecule's
  `unassigned` flag (as other converters write it): in or within 2.5 µm
  of any voxel of its own field's mask — her Step5 rule. Not which cell: a
  cell id would cost 4 bytes a molecule (~7 GB on the full run); duplicate
  cells in the overlaps do not change whether. Sets 1 + 9: 21,022 outlines
  in 5 s; 71 % of molecules in or near a cell (her counts: 70–74 %); 244 s,
  4.0 GB peak (reading the molecules 44 s → 138 s for the masks);
  validates; a close-up shows outlines on their cells and the molecules
  inside them. The whole BRBB run: 313,075 outlines in 63 s; 1.19 B of
  1.70 B molecules (70 %) in or near a cell; 39 min, 6.2 GB peak; the
  outlines 53 MB, written in tile order in row groups of 8,192 (so a region
  reads by range); validates. The user opened the full store in the viewer:
  the outlines sit on their cells.
- *3c, GFP spots — waits.* `GFP_xfit/XGFPF_set<K>.npz` (float32 N × 8) as
  their own entry in the points once Jess says what the 8 columns are.
- *3d, images — built 2026-11-28, not committed.* A run's
  `<folder>/mosaics/…set<K>_frameall_col<c>.tiff` (Jess's `Mosaic_Scope6`
  notebook: max over z, every 5th pixel, fields at their **stage**
  positions, float32) placed under the cells by the cells
  (`scripts/raw_merfish_images.py`, profile §Mosaics). Why not one
  transform: the spots were stitched from refined positions; on MouseA54
  set 10 the fields disagree with the mosaic by 6.8 µm (median, 11 max), with
  a 10 µm jump across a column of fields never imaged, and the error is
  per field. So: coarse flips/scale against cell density → per-field
  shifts at 1 µm in passes → affine through trusted fields → each field's
  footprint re-sampled through affine + its own residual onto the store's
  section grid. All chosen folders become **one** image element (the viewer
  draws one), a channel per folder × colour. A folder whose stain shows no
  cells (a marker) takes, set by set, the mapping of a folder placed on the
  same canvas (all four A54 folders share each set's canvas exactly: the
  same field positions). `--mosaics A,B` / `mosaics=[…]` chooses folders;
  `raw_merfish_images.py RUN --to OUT` adds them to a finished conversion
  (stats.json and metadata updated, the person's answers kept).
  `meyes_raw_check` lists the folders (channels, GB) so the agent asks.
  **MouseA54, H0_final + Cre_mk (7 channels):** 4 min 56 s, 5.3 GB peak,
  4.7 GB of image; H0_final placed by its cells in 20 of 21 sets, per-field
  offset 1.8–10.6 µm → 0.02–0.12 µm (median); Cre_mk by its own cells in 9
  sets and by H0_final's mapping in 11 (canvases equal, or 1 px apart in
  set 3: `CANVAS_PX` 2); set 21 (the odd library) by the coarse fit only, in
  both. Sets not waiting for a donor are written as they come (holding all
  42 blocks had peaked at 11.4 GB). Pictures: cell centres on the H0_final
  col3 nuclei; Cre_mk set 14 shows no cells, hence the fallback.

*Second run, MouseA54 `20260522_Sample3` (2026-11-28).* Check 93 s: 21
sets, 501.8 M molecules, 1,293 mats; flags: 5 fields without a mat, 29
without a GFP mat, set 13 and 18 at 0.3× the run's molecules per cell, set
21 at 9.2× (its own folder and MapMyCells CSV: another library), 16 genes no
commoner than the median blank. Conversion with `A54_afterMapMyCell.h5ad`:
19 min, 5.7 GB peak, 6.7 GB; 379,264 cells (all outlined), 495.6 M
molecules, 70 % in or near a cell; validates. Labels joined to 367,621:
set 21 is not in that h5ad (8,993 cells), and the h5ad predates set 1's
fields 40–48 (2,648 cells; their arrival moved 561 of her edge cells to the
new fields) — the store follows the files as they are.

**4. The agent's workflow — built 2026-11-28.** A section of the guide
(`src/guide.ts`): check → ask (sets, an h5ad's labels, where the output goes
and the disk it needs, **and the metadata the run cannot give**) → convert
as a job → open → `meyes_view_*` for QC pictures (hide a bad field) → the
analysis tools on the cells. Gate: a researcher in Claude Desktop goes from
"here is my run folder" to a viewed store with no terminal — waits on the
user's run of the rebuilt extension.

- *Metadata (the user's ask, 2026-11-28).* A store records what the run
  says — `technology` `merfish` (`stats.json` `input` `merfish_run`, an
  academic instrument), `segmentation_source` `depositor` (the lab's own
  cells), counts — but not what only a person knows: title, organism,
  tissue, age, sex, genotype, condition, licence, DOI, description
  (`src/local/metadata.ts` `FIELDS`, each under its index column of
  [metadata.md](../specs/metadata.md) §3). The agent asks once, with the
  other questions before converting (`meyes_raw_check`'s description says
  so), guesses it can support marked as guesses; what the person does not
  know or does not want stored stays unknown. Answers go to
  `meyes_open_local` as `metadata`, or afterwards to the new
  `meyes_set_metadata` (reads without fields; writes with them, keeping
  earlier answers; "unknown" removes one; only a folder MERFISHEYES's
  pipeline prepared — `stats.json` beside the store). One writer:
  `scripts/metadata/build_metadata.py`, which now normalises a person's
  answers as it does the catalog's (`from_person`: age text → timepoint,
  kind, days; a DOI out of a link; a strain unwrapped). A conversion's answer
  lists what is unknown; it asks only after a new conversion, never again
  for a reused one. Writing reads the table: 37 s on the full BRBB run
  (313,075 cells), so it runs as a job. Validator warnings left after it:
  `canonical_key` (given when a dataset is registered) and the bionty check
  (Lamin side) — publishing's, not the person's.
- *What the run says, 2026-11-28 (the user: "shouldn't it still have
  metadata from what we can get from the raw data?").* The store records
  `sample_id` (the run folder), `meyes_sections` / `meyes_n_sections` (the
  `section` column, now read beside `_sample_id`), `meyes_cell_type_levels`
  (MapMyCells' level columns the labels brought), `mpp` (the run's pixel
  size; conversions from now on — the table's uns records it with planes,
  fields, blank codewords and the labels file). `brbb_full` rebuilt: 18
  sections, its four levels, sample id `20260326_WT_BRBB_Mer`.
- *"unknown" or "N/A" (the user, 2026-11-28).* Every question offers both:
  "unknown" (they do not know) and "N/A" (does not apply, or not to be
  stored). Both are answers, kept in `meyes_provenance.not_given`, never as
  values, so no one asks again; a DOI that is N/A is
  `publication_verify_status` `no_associated_publication`. The asking is
  the tools' protocol: [MCP-PROTOCOL.md §3.6](../specs/MCP-PROTOCOL.md).
- *A fresh session must not improvise (the user, 2026-11-30).* A first
  Claude Desktop test went looking for the repository and a Python
  environment ("Find the converter used for earlier stores"). Cause: the
  installed extension was still the 2026-11-24 build without
  `meyes_raw_check` (its log shows the tools listed, none called), so the
  agent read the new bundle's manifest from disk and worked around the
  missing tools without a word to the person. The extension now says
  "tools first" (server instructions, guide, error texts; MCP-PROTOCOL.md
  §3.6): the tools for what they cover, setup on the person's yes, an older
  extension said before any workaround — and never a cap (the user): beyond
  the tools the agent checks them all, asks the person, then may use its own
  means. `meyes_raw_check` answers with the questions to ask before
  converting, built from the run; a conversion says it validated the store.
- *Found on the way:* the extension did not bundle `scripts/metadata/`, so
  `prepare.py`'s metadata step only warned and wrote nothing in the
  extension; `bundle-python.mjs` now copies `build_metadata.py` and
  `matrix_hash.py`, and a test keeps it so.

**4b. Field-by-field runs → the baseline — `scripts/raw_merfish_fields.py`
(built 2026-12-03).** For runs that were never stitched: storm-control/HAL
image folders (`H<round>/H<round>_<lib>_set<K>/Conv_zscan<K>_<NNN>.{xml,zarr}`,
or Mahsa's `H1_MER_set1/` with `<field>/data` stacks), one decoded file per
field (`decodedNew_*.npz`: `X3d`, `icodesN`, `gns_names`, `scoreA`) and,
when present, Cellpose masks (`*dapi_segm.npz`, 3× downsampled). The adapter
writes the baseline (`final_spots/`, `final_mats/`, `Segmentation2d/`,
`mosaics/` + `placement.json`) into a work folder; `prepare_merfish_run.py`
does the rest. The run is only read; pickles are never opened.
- *Placement.* Each field's xml gives the stage position and the camera's
  `flip_horizontal` / `flip_vertical` / `transpose` (the user, 2026-12-01:
  baseline all False). The flags predict the field orientation (none →
  swap; flipH → swap+flipY; flipV → swap+flipX; both → swap+rot180;
  transpose → searched); the prediction is **confirmed** on ~16 neighbour
  pairs from the displacement histogram of same-gene molecules in the
  overlaps (sharpness = peak / tallest bin > 2 µm away, ≥ 3), and all eight
  orientations are searched if it does not line up. The overlaps also fit
  the camera angle and pixel size (shift = (C⁻¹ − I)·Δstage): Sam −0.525°,
  0.10723 µm/px; Mahsa −0.039°, 0.10741 µm/px — the xml's objective entry
  is stale. Rotation of the whole section is skipped (the user).
- *Molecules.* A score cutoff the person chooses (−0.5 in the tests); the
  decoder's repeats of one molecule (same gene within 0.25 µm in 3-D) merged,
  best score kept — 6–6.7× fewer rows.
- *Finished parts are used* (the user, 2026-12-01): masks, a decode folder,
  mosaics found in the run are taken as they are; anything ambiguous is a
  question. Names are matched fuzzily (`zscan`, `set…fov`, `fov…set`) and
  files are checked by the members they hold — Mahsa's `decoded_BsV2` holds
  barcode fits, not molecules, and is passed over.
- *Cells.* Counts come from decoded molecules and the masks (in, or within
  2.5 µm of, a mask voxel), built by the pipeline — not taken from anyone's
  tables. A cell cutoff is offered before converting (`--min-molecules`):
  a two-Gaussian mixture on log10(n+1), suggested only when a fragment mode
  (≤ 10 molecules) separates — Sam 27 (40 % of cells, 1.4 % of molecules),
  Mahsa none.
- *Images.* DAPI (the last colour) from the raw stacks: middle 5 planes,
  5× down, oriented and placed with the fields — no registration.
- *Cell types.* Leiden clusters with DE (`--cluster`) by default; MapMyCells
  only when asked, against a reference folder the person points to — no
  download offered (the user, 2026-12-02). `meyes_mapmycells` runs it in its
  own uv environment (`requirements-mapmycells*.txt`, ~900 MB, set up on a
  yes: it pins scipy < 1.15).
- *Measured.* Sam PVT3_7 sets 1–2: 620,026 cells (371,109 ≥ 27), 125.8 M
  molecules, 26 clusters; against Sam's own h5ad 99.9 % of cells matched,
  1.7 µm median offset, counts r = 0.985. Mahsa ABI set 1: 226,940 cells,
  74.4 M molecules; against her stitch 99.4 % matched, one similarity
  (scale 1.0000, −90°, no mirror), 0.85 µm median.
- *Open.* (Wired in by 4c.) The blank fraction is reported before the
  cutoff (Mahsa's decoder scores blanks low: 1.9 % of candidates, ~0 % pass
  −0.5).

**4c. The use cases a test session failed on (built 2026-12-04, 0.5.0).**
A session asked to "process the remaining sets from Sam's folder", pointing
at the decode folder; the check answered "not a raw MERFISH run in the
baseline shape". The user's decisions (2026-12-04): **one store** for the
whole run; **MapMyCells straight into the store**; hours are expected, the
work runs **on the computer, detached**, and the agent only starts it and
monitors.
- *A: from any folder inside the run.* `find_root` walks up (≤ 6 levels) to a
  folder holding an image and an analysis folder or `H<r>_<lib>_set<K>`
  folders; `prepare.py` recognises it as `merfish_fields`, and
  `meyes_raw_check` checks it before the baseline shape is looked for (that
  glob hung in an uninterruptible read on `/audit`).
- *Questions, with a suggestion each* (`decoded:<set>`, `masks`, `library`,
  `score`): two decodes for one set (n > 1 and ≥ half the larger) are asked;
  the suggestion prefers the folder the person named exactly, then a name
  not marked old, then one marked new, then one inside the folder named,
  then the most fields; each option shows when its files were written and
  their size a field. Sam's run, as found: set 11 has `…/…_set11` (431
  fields, files of 2026-09-26, ~32 MB) and `…_set11new` beside it (431,
  2026-11-03, ~64 MB: the redo, suggested); set 20 `XXXXdecode_…set20old`
  (313) and `…/…_set20` (392, suggested); sets 6 and 7 are small sections
  (167 and 231 positions, all decoded), not incomplete; the one-field
  `decode_BRBB_PVT3_7_set{1,2,3,4,15}` siblings are fragments, not asked.
- *Placement in the check is a confirmation, not a search.* Fields are
  placed from molecules scoring ≥ −0.5 whatever cutoff is kept (at −1.0 the
  overlap search ran 15+ min on one core), and the camera flags' orientation
  is tried first at the listed pixel size that overlaps least (PVT3_7 lists
  0.108 and 0.16 µm/px; both tile, so all 16 pairs were searched: 9.5 min).
  The check of Sam's run from its decode folder: 2.5 min, 1.8 GB (listing
  remembered; first listing 78 s). Its estimate at −0.5 for all 24 sets:
  1.22 B molecules, 4.8 h, 49 GB memory, 68 GB work + 23 GB store — for
  sets 1–2 it says 157 M molecules against 125.8 M converted (25 % high).
- *The listing is slow and remembered.* The first listing of a decode folder
  on `/audit` takes ~36 s cold; the walk (`walk`) is cached in the work
  folder and in a shared run cache keyed by the run's path, and the answers
  (`decide`) are applied to it without walking again. Sets other than the
  sampled one are sized from ~20 files and the field count.
- *B: "the remaining sets".* The store's root attribute `meyes_conversion`
  records the layout, run, library, sets, score, decode folders, masks,
  images, work folder, cell cutoff, clusters and MapMyCells.
  `meyes_raw_check` on a store answers what it holds and what is left, with
  the call that converts the rest; the conversion keeps sets already built
  in the work folder (`<store>.work`) and rebuilds one only when its answers
  changed. One store, all sets, `sample_id` = the run.
- *D: long jobs.* `scripts/meyes_job.py` runs a step apart from the server
  (`status.json`, `log.txt`, `nice 10`, SIGHUP ignored); conversions and
  analysis jobs are recorded on disk, so `meyes_job` finds them after the
  server, the app or the session restarts, a later call finishes or resumes
  one, and `meyes_job` with `stop` stops one. Before starting, the check
  gives time, memory and disk against the computer's free cores, memory and
  disk.
- *MapMyCells into the store.* `meyes_mapmycells` writes its labels (with
  DE for label columns of ≤ 500 values) and probabilities into a store the
  extension converted (`into_store`, default on); other stores get a copy.
  The reference is checked only for the species asked.
- *Measured (Sam sets 1–4, 2026-12-04, this server).* Build sets 3–4:
  385 M candidates → 54.1 M molecules in 343 s, 293 M → 40.8 M in 278 s
  (~0.9 s per million candidates over the cutoff, 8 workers; images ~139 s
  a set); 15 min, 1.0 GB RSS. Conversion of sets 1–4 (220.7 M molecules,
  217.7 M written; 1,244,785 cells, 726,669 ≥ 27): 18 min (4.9 s per million
  molecules, at nice 10), 12.3 GB peak RSS (4 GB + 40 B a molecule predicts
  12.8), work folder 14 GB (~63 B a molecule), store 4.4 GB (20 B a
  molecule); 26 Leiden clusters, validated.
- *Claude Code.* The same tools; the viewer link is on 127.0.0.1, so a
  session over SSH needs the port forwarded. npm 0.4.0 lacks all of this —
  publish 0.5.0 on the user's OK.

**4d. The first test on all of Sam's run (built 2026-12-05, 0.5.1).** The
user's test session (Claude Code, npm 0.5.0) checked PVT3_7 from its decode
folder.
- *The listing.* No cache had been seeded where the extension looks
  (`~/.cache/merfisheyes/runs`; the earlier tests kept theirs in their own
  work folders), and `/audit` was cold: the first listing took 35.5 min of a
  39.5-min check, behind one line ("listing …"). Now the check warns before a
  first listing (10–40 min on a share, remembered) and logs progress — folders
  listed, waiting, the slow one — every minute or when one folder takes 20 s.
- *Two libraries.* PVT3_7 holds BRBB and Thalamost
  (`analysis/Thalamost_decoding/decode_Thalamost_PVT3_7_set<K>[new]`) decodes
  of the same sets. The first walk (BRBB only) never saw Thalamost's; the new
  one did, and 0.5.0 suggested Thalamost decodes for sets 1–13 and BRBB's for
  14–24 — two gene panels in one store. `decide` now offers only decodes of the
  chosen (or default) library: a folder naming another library and not this
  one is that library's.
- *Set 19, not 20.* `decode_BRBB_PVT3_7/XXXXdecode_BRBB_PVT3_7_set20old` holds
  312 of set 19's fields (files `…zscan19…`) and one of set 20's: the listing
  counts files by their own names, so set 19 is asked about, suggested
  `…/decode_BRBB_PVT3_7_set19`.
- *Masks.* `SegmentationCellpose4` (whole cells) and
  `WeiSegm/NuclearSegmV2_fitfovSpark` (nuclei) cover the same fields; the
  suggestion was alphabetical. Whole-cell folders now rank before nuclear ones.
- *Run history.* Every conversion is remembered beside the run's listing; a
  later check of the run (not its store) suggests the decodes, masks, library,
  score and cell cutoff given then, and estimates at that score.
- *Progress.* After each set the build logs sets done and time left, from the
  seconds per field measured so far and the molecules per field seen;
  `meyes_job` shows it.
- *Notifications, tidy, stop.* See MCP-PROTOCOL §3.6 (2026-12-05).
- *Platforms.* The runner stops by a `stop` file as well as SIGTERM (Windows
  has none to catch) and stops the step's whole process tree (a process group;
  `taskkill /T` on Windows), runs below normal priority on Windows, and its
  tests and the package's run in CI on macOS and Windows (`mcp-platforms`).
- *Tool descriptions.* 61,400 → 51,400 characters for 30 tools (≈15,400 →
  ≈12,800 tokens, −16 %): `meyes_index_values` and the split-screen side no longer
  repeat the notes of the fields they share; the longest descriptions cut to
  what the agent needs before calling (the rest is in the answers and the
  guide).
- *Workers.* Half the idle cores, now at most 16 (was 8): Sam's set 4 built
  in 520 s with 8 workers and 378 s with 16 (−27 %; 0.9 GB either way),
  measured 2026-12-05 on the 64-core server at load 35–46 with the user's
  conversion running beside it — so the gain on an idle machine is likely
  larger. At that load the rule gives 13.
  **0.5.6 (user, 2026-12-10): at least 4, and worked out again when each
  stage starts.** The 12-08 rerun chose 5 at the start (a busy moment) and
  kept 5 for MapMyCells, hours later, after the server had freed up; the
  stand-alone `meyes_mapmycells` took half of all cores (32) whatever the
  load. Now one rule everywhere (`meyes_common.idle_workers`: half the idle
  cores, 4–16): the extension passes `--workers auto`; the fields build,
  writing the store (still capped at 8 for memory) and MapMyCells each
  work it out as they start; a number the person gives stays.

**4e. A long job never stops to ask, and keeps to one folder (built
2026-12-07, 0.5.2).**

*What happened.* The user's test session converted 22 of Sam's 24 sets:
3.06 M cells, 795 M molecules, MapMyCells labels. It took 11:53 → 17:08, of
which about an hour was stops. Each stop sat until someone answered:
- Set 7 field 210's decoded file has no `scoreA`. The whole job crashed
  after set 6 (46 min in) and was idle 33 min. The agent worked around it
  with a folder of links, and then the check crashed on that folder
  (`relative_to`).
- Sets 10 and 19: "the overlaps do not settle the orientation". The job
  stopped each time and both sets were left out by hand.
- MapMyCells given the output folder failed (`GroupNotFoundError`), and its
  reference had to be linked into a `mouse/` folder.
- Seven folders ended up beside the output. Three were the extension's:
  `.work` (57 GB), `.partial.job` with only the last run's log, and the
  first attempt moved aside (7.3 GB). The others the agent made itself: the
  links, the reference links, a `_qc` heatmap.
- MapMyCells left 8.1 GB of query copies in the cache.

*Why sets 10 and 19 did not settle* (measured 2026-12-07, read-only):
- 10 of 16 pairs lined up at the run's orientation (`swap+flipY`) with the
  ~2–3 µm camera shift every set shows; the next orientation lined up 5.
- The other 6 pairs hold 60–235 k molecules a field: not sparse tissue. Their
  peak did not stand out of the chance same-gene matches (sharpness 1.0–2.9,
  bar 3).
- The bar (75 %) was the problem, not the data.

*Now:*
- A set not settled on 16 pairs tries 32.
- Still not settled, the orientation other sets of the run settled is taken
  when it leads clearly: at least half the pairs, and at most half as many for
  the next. The set is flagged ("check its seams"). The camera flags' guess
  is never trusted that far.
- A field whose decoded file is not a readable zip with `X3d`, `icodesN` and
  `scoreA` is found before placing (each zip's directory, 16 at a time) and
  skipped. A field that fails while built is skipped too; a mask that cannot
  be read keeps the molecules without cells.
- A set that cannot be placed, or keeps no molecules, is left out and the
  rest go on.
- A full disk or no memory still stops the job.
- `left_out`, `fields_skipped` and `flagged` are in the conversion record and
  the tool's answer. The same call tries the left-out sets again, and a set
  whose skipped fields have new files is rebuilt.
- `strict` stops at the first problem.
- No drop threshold. A set with broken fields is never dropped for them (a
  hole one field wide each); the user asked what 2 % would even mean.
- Everything kept goes in `<output>/.merfisheyes/`: `partial/` (the store
  while written), `job/` (status, log, `earlier.txt`), `work/` and
  `analysis/`. (Since 0.5.10 the work folder is `<output>/<name>.work`;
  see 5e.) A store opened from anywhere else keeps its analysis in the
  cache. An older conversion's `<output>.work` is still found through its
  record.
- MapMyCells takes a converted folder and a reference folder holding the
  files directly. It deletes its two query copies once it has answered.
- Figures go into the person's folders only where they asked.
- The check takes a decode folder outside `analysis/`.

*Found on the rerun of Sam's sets (2026-12-08; 0.5.3).* The rerun built all 24
sets (set 19 placed on 32 pairs; set 7 field 210 skipped on its own) and
wrote 859 M molecules and the images. Then MapMyCells failed: the
conversion's own MapMyCells step was a second copy that did not read a
reference with its files directly in the folder. The job failed at the end
(3 h in), and `convert` deleted `partial/` with the finished store. Now:
- One place reads a reference folder: `map_my_cell.reference_layout`
  (files in `<species>/`, or directly in the folder: linked into scratch,
  nothing written in the person's folder). The conversion and
  `meyes_mapmycells` both call it.
- `prepare.py` checks the reference before anything runs (exit 2).
- MapMyCells that fails at the end keeps the store without cell types. The
  failure is in the record (`not_done.mapmycells`) and the tool's answer;
  `meyes_mapmycells` runs it on the store later.
- Its scratch files go in the run's work folder (else a temporary folder),
  never beside the store, and its query copy is deleted once it has
  answered.
- A raw run that fails keeps `partial/`. The same call resumes it, and a
  resume skips finished molecules and images (each keeps its `.tmp` folder
  until done).

**4f. A decoder's final spots — `scripts/raw_merfish_final.py` (steps 1–5
built and checked 2026-12-10, in MCP 0.5.7, not committed yet).** Sonia's `HttHuman_Snonia__08_03_2023`
(72.5 TB over four shares; the user: she has the most data in the lab, and
others will have data like hers). Its `decodedNew_*.npz` hold `XH_pruned`
and `dist_best`, not the `X3d` / `scoreA` the field reader needs, and each
field is decoded in **six groups of genes** (about 190 each, 1,128 in all;
group 1 on bbfish124, 2–6 on Papaya2). But the run also holds the decoder's
**final spots**, one file per field, group and set
(`saveDecodedFinalV2--MERFISH_Analysis_group2--Conv_zscan__000--_set1.npz`),
which name their columns (`header`, `header_cells`), and those are what is
converted. Read from her files (2026-12-10, read only):
- molecules are placed: `x_um_abs = 0.10833·x + corner` exactly, the same
  corner in every group, 0.4 µm a plane — no field placement (images: 5c);
- de-duplicated in overlaps (0.3 % same-gene pairs within 0.5 µm in a
  317 × 16 µm overlap) and filtered by score (≥ −0.75 in `FineSegmCorrect`,
  ≥ −1.5 in `final_spots4`);
- assigned to cells by `cell_id` (0: none), one id per cell across the
  set's fields (a split cell's parts agree within 0.5 µm);
- the files' own cell rows (`cellinfo`) place one cell differently in each
  group, by up to 7 µm, none on its molecules (which agree across groups
  within a µm): **a cell is placed at its molecules' mean**; `cellinfo`
  gives its volume only;
- several versions of the final spots (five folders: `FinalDecodedSpots`,
  `…FineSegm`, `…FineSegmCorrect`, `…V2`, `final_spots4`; field 000 of set
  1 holds 275,739 molecules in one and 56,247 in another): the person
  chooses (`--final-spots`; the conversion asks when there are several);
- blanks (`blank0000`… — the same names in every group) are 8–17 % of
  molecules per group at her cutoff, with as many blank codewords as genes.

Built: `raw_merfish_final.py` finds the versions by what the files hold,
writes each set's spot file (the decoder's pixels) and each cell's parts
joined (counts over fields and groups) into the field whose centre is
nearest; `prepare.py` recognises the layout (`merfish_final`, before the
baseline) and converts through the same `prepare_merfish_run.py` (no
images, no outlines; volumes as `volume_voxels`). Tests: 6 on a small run
shaped like hers. Checked on a copy of six fields of set 1
(`FineSegmCorrect`): 7,994,444 molecules (12.6 % blanks), 551 cells ×
1,128 genes in 58 s; against her own `DataFramesTrafficCorrect` table for
the 305 cells wholly in those fields, totals agree to +0.1 % (median; 64
identical gene by gene; the 10 % of cells short by up to 15 % reach fields
beyond the copy). Her table's centroids sit about 6 µm from the cells'
molecules, as the `cellinfo` rows do.

**4 (done).** `raw_merfish_final.check` behind `raw_merfish.py check`
(and `meyes_raw_check`, `final_spots`): every version with its files,
sets, date and the molecules of one same file in each (her run holds a
sixth, `spred`: one test file, marked "partial"); the most complete version
stands for the sizes until one is chosen; the score floor (the decoder's
cutoff — nothing below it is in the files) and stricter cutoffs with the
blank share each keeps (suggested: keep the decoder's; `--score` applies a
stricter one, and a work folder built at another cutoff is rebuilt); the
panel by group; molecules per cell; the estimate from every file's size
and the six largest fields read whole. On her run: 68 s; `final_spots4`
is 3.1 G molecules in 190 GB, about 1.9 h on the lab server (rates measured
on set 1, below; the field-by-field rates said 5.6 h). `meyes_open_local`
passes `final_spots` (`--final-spots`); a store converted from final spots
is checked for the sets it lacks. The bundle test now walks every bundled
script's imports, inside functions too (it had missed this reader).

**5 (done).** Set 1 of `FinalDecodedSpotsFineSegmCorrect` (her table's
version), the whole set: 538,118,498 molecules (465 M drawn), 36,590 cells
× 1,128 genes, 17 Leiden clusters; 16.5 min (286 s to the baseline shape,
reading 21.9 GB over SMB with 8 workers), 5.5 GB peak memory, a 6.7 GB
store and 16 GB of work files; validated. Against her
`DataFramesTrafficCorrect` set 1 table (29,287 rows, 27,363 cell ids):
- every one of her cells is in the store; per-gene totals correlate
  0.99992; median cell +0.2 %, 18 % identical gene by gene;
- 10 % of cells have more molecules here (up to +38 %), 96 % of them one row
  in her table: a cell the decoder split between two fields' files is
  counted there in one field only (cell 5200005: 4,612 molecules in field
  051, 9,133 in 052; her 8,022 is 052's without blanks). The two parts are
  different molecules (nearest across them 0.5–0.7 µm in 3-D, the same gene
  rarely), so the store's count — every molecule the decoder gave the cell
  — is the complete one;
- 9,227 cells only here (median 125 molecules): her table keeps cells of at
  least 2,500 voxels, and 85.5 % of them are smaller (min_molecules can cut
  small cells; volumes are in the table);
- her centroids sit 5.6, 2.8 µm from the cells' molecules (as `cellinfo`).

**5b (outlines, 2026-12-10).** The user saw set 1 without segmentation:
the final spots hold each molecule's cell, not its shape. Her run holds it
in `FineSegmentation/<field>--P1__HTT_CAG_B_polyA__set<K>_fine3dsegmV2.npz`
(37 × 1000 × 1000 labels, a third of the field's pixels; the baseline's
`Segmentation2d` format), and a cell's id names its mask: 5200005 is field
052, label 5. Masks and molecules agree in x, y to 0.15 µm (median); in 3-D
only 35 % of molecules sit inside their label (a z offset of ~2 planes and
the lab's 2.5 µm rule), so outlines are traced over every plane, in 2-D.
`raw_merfish_final.find_masks` finds the run's segmentations by their
files and picks the one the molecules were counted in (93 %; `fine3dsegm`
4 %, nuclei 2 %); `prepare_merfish_run.build_outlines` takes each cell's
own mask (`cell_masks`). The check reports it; `masks="none"` leaves it out.

**5c (images, and a run in several locations, 2026-12-11).** The user: a
conversion uses everything the run holds — images too — unless told not to,
and pointing at the run should be enough, wherever its parts are kept.
Final spots were converted without images (4f said "no images"), and every
reader took one folder. Her mosaics are `<round>__set<K>_col<c>.tiff` with
no frame tag, several rounds in one folder, on three shares:
`P1__HTT_CAG_B_polyA` (Papaya2), `A1_Htt_Nup98`, `A2_LamA_B`,
`A3_SC35_gH2X` (Papaya1, two colours each; their `col-1` are PNGs) and
`H24_MER2col` (bbfish124) — 8 channels, 15,181 × 14,235 px for set 1,
float32, **transposed** against the spots (rows are y) at **every 3rd pixel**
(0.327 µm), not the notebook's 5th. Built:
- `raw_merfish.locations`: the run's folder, the same folder path on the
  other mounts beside its own (from `/proc/mounts`, probed in threads for
  20 s at most — four lab shares hang; they are named, not waited on) and
  `--also` / `also=[…]`. Her run: Papaya2, Papaya1, **Papaya4** (only an
  empty `mosaics/`; the NAS listing had missed it), bbfish124, bbfishdc21.
  The baseline and field layouts search the extra locations for mosaics too;
  a run with one location reads as before.
- `raw_merfish_images`: names without a frame tag; one mosaic per round when
  a folder holds several or sits at a location's top; the coarse fit tries
  the transpose and the scale the mosaic's size says (when > 10 % from the
  notebook's); the store's grid takes that resolution; a folder that cannot
  place itself borrows the mapping of the folder on its canvas that measured
  the most fields (it took the first); the contrast stretch's percentiles
  from every 4th pixel (30 → 1.8 s a call on her mosaics).
- `prepare_final` places mosaics (default all; `mosaics=[…]`, `[]` none);
  the check lists the locations and each round and asks which.
Set 1 of `final_spots4` with all 8 channels: 430.8 M molecules, 46 min on
the shared server (images 25 of them, 4 workers beside the user's full run),
9.4 GB peak, validated. Each round that placed itself found the same
orientation (transposed, y flipped, 0.3273 µm/px, −0.12 to −0.15°); fields
measured: LamA/B 109 of 156 (after: 0.03 µm median, 0.19 at most), SC35
41, Htt/Nup98 15, H24 16; polyA (puncta) none, so placed as another round.
In the viewer-free check, cell centres sit in their nuclei (inside the lamin
rings). 2.1 GB of image for the set. Tests: 13 + 8 + 2 new; agent text.

**5d (images afterwards; 3-D molecules, 2026-12-11).** The user's full run
(0.5.7, `final_spots4`, sets 1–5, human MapMyCells) finished flat and
without images: 156,232 cells, 2,831,571,046 molecules, a 37 GB store and
92 GB of work files. The user wants images added to it, and asked why it is
flat — the converter could keep z (`--keep-z`), but the extension never
offered it (flat by default since the site's save dialog, 2026-10-23).
Built (0.5.9):
- `raw_merfish_images.add_images` / `raw_merfish_images.py --add-to OUT`:
  a converted store given its mosaics alone — the run, layout, work folder
  and locations from its conversion record; its images replaced, nothing
  else rewritten; stats, metadata and the record (`images_added_at`) updated;
  validated. `meyes_open_local(…, add_images=true)` runs it as a job; the
  check of a store with no images, of a run with mosaics, offers it.
- `keep_z` on `meyes_open_local`; every raw run's questions suggest 3-D;
  the record carries it to "the remaining sets"; `stats.json` `dims` is 3
  when the molecules are (it followed the cells).
Set 1 of `final_spots4`, 3-D, no images: 14 min, 5.6 GB peak, validated;
z from −1.3 to 18.2 µm (median 6.8; 37 planes of 0.5 µm); the molecules
9.8 GB against 6.2 flat (+58 %: her z is fitted, not whole planes, so it
compresses poorly — the whole run would be about +21 GB). Then images
alone into it: 11 min 20 s, 4.8 GB peak, all 5 rounds placed as in 5c
(polyA now as LamA/B, the round that measured the most fields), validated;
a 12 GB store.

**5e (the work folder in sight, 2026-12-13).** The user found the hidden
work folder confusing: 92 GB inside `.merfisheyes/` beside a 37 GB store.
It was hidden only so that an upload of the output folder would skip it.
The site now skips a `<name>.work` folder by name, which is the same rule as
for dot-folders (`lib/utils/not-dataset.ts` ≡ `meyes_common.not_dataset`).
So the work folder now sits beside the store, in sight. `.merfisheyes/`
keeps only bookkeeping: the job, the source stamp, the store while it is
written, and the analysis. The agent says what the work folder is before
converting, with its size against the store's. It says so again when the
conversion starts, and it offers to delete the folder at the end, as
before. A conversion from 0.5.2–0.5.9 keeps `.merfisheyes/work`, because
its record names it.

**5f (times said as ranges; every round placed, 2026-12-13).** The
images step on the full run was offered as "about 20 min with 4 workers"
and took 62. The estimate was one set's 3 min a round, divided by 4. It
ignored the larger sets (230–281 fields against 156), the server's load
and the writing. Placing now counts fields: 0.7–2.0 s per field per round,
wall time, writing included. The low end is the full run (5 rounds × 1,090
fields, 62 min); the high end is set 1 beside another conversion (25 min).
`SECONDS_PER_MOSAIC_FIELD`, `minutes_low` and `minutes` set the range. The
agent text says every estimate as a rough range rounded outward
(`span()`: "roughly 1–3.5 h"). A conversion's hours are shown as 1–2× the
estimate, and the guide says to plan by the high end.
The same log showed 3 of 25 placements left out: polyA sets 2–3 and H24
set 3 ("the mosaic does not match the set's cells"). A round that matched
no cells never reached the borrowing step; only one that matched but
measured no fields did. Now both borrow the placement of the round on the
same canvas that measured the most fields (`borrows()`).

**A borrowed round's own offset (2026-12-20).** Borrowing assumed two rounds
on one canvas line up pixel for pixel. On Sonia's 08_03 run they do not:
polyA sits 10–17 px (3–5 µm per axis, 6–7 µm in all) off LamA/B and Nup98 in
all five sets, the same at every field of a set (±1–2 px), different from
set to set (set 1: −10, +16 px; sets 3–5: −15/−16, +15/+16). The check after
placing measured a borrowed round against cells — noise for a stain that
shows none (the "7–19 µm" in that log). Now `place_set` measures a borrowed
round against its donor's mosaic (`round_offset`): phase correlation of
contrast-stretched 1024 px crops at every field's centre (raw intensities
or 512 px crops: 1–20 of 60 crops agree on polyA set 1, these: 44), for
every channel pair, the pair whose crops agree
most (within `ROUND_AGREE` 3 px of the median) wins; the median is added to
the borrowed mapping's translation before sampling, so the round is read
once, already in place. Fewer than `ROUND_MIN` (5) or a quarter of the
measured fields agreeing: placed uncorrected, with a warning. The report
carries `round_offset_um`, `round_offset_spread_um`, `round_offset_fields`
and `round_offset_against` in place of `shift_after_um`. Test:
`test_a_borrowed_round_offset_as_a_whole_is_measured_and_corrected`.

**5g (questions only the person can answer, 2026-12-13).** The open
questions about Sonia's run become questions the agent asks of any run,
and only when they matter:
- **Which segmentation.** Asked when more than one fits the molecules
  within 10 points (`MASKS_CLOSE`), with the best fit suggested.
  `masks=<name>` makes the check, `find_masks` and `cell_masks` use the
  one chosen. A cached choice is found again when the answer differs.
- **What several sets are.** Serial sections of one sample, or separate
  samples. Asked when a run has more than one set; the answer goes in the
  description. Stacking serial sections is not built.
The question of a split cell counted in one field stays with Sonia's run:
no check detects it yet.

Left: **6** the user added images to the full store (2026-12-13, 62 min;
22 of 25 placed — adding them again with this build places all 25), or
converts it again in 3-D with images.
Ask Sonia which version is final (`final_spots4`, 2024-07, is newer than
the `FineSegmCorrect` her traffic tables pair with) and whether a split
cell counted in one field is deliberate. Her table's labels (Leiden, CAG
level, HTT number) join when its names (`Conv_zscan__000_<cell_id>`) are
mapped to ours (`set1--<cell_id>`) — not built.

**5h. The conversion report (built 2026-12-21; planned 2026-12-16 as a drift
report).** The user widened it: after every conversion, everything a person needs
to verify how it went — what was converted with which answers and thresholds, and
how well molecules, outlines, fields and every image round line up. Their
decisions: JSON plus a readable HTML page beside the store; alignment measured
on sampled fields (images: every field, already measured during placement).

`scripts/raw_merfish_report.py`, run by `prepare.py` at the end of every raw
conversion (`merfish_run`, `merfish_fields`, `merfish_final`) and on demand
(`python scripts/raw_merfish_report.py OUT`). It writes `<name>.report/`
beside the store — a new name skipped like the work folder
(`meyes_common.REPORT_SUFFIX` ≡ `lib/utils/not-dataset.ts`) — holding
`report.html`, `report.json` and `image_fields.json`; the store's root
attribute `meyes_report` (verdict, warnings, a few numbers a set and a round)
and `stats.json` `report`. Reported, never corrected. A failed report is
logged, not a failed conversion. The extension's answer gives the verdict, each
warning and the page (`readReport`, `openedText`).

| Part | From | Over |
|---|---|---|
| What was converted: layout, input, sets, left out, score cutoff, cell cutoff, masks, images, 3-D, Leiden, MapMyCells, not done, totals | the conversion record, `stats.json` | the run |
| Thresholds used, with what each decides | the modules' constants | the run |
| Cells to outlines (`offset_um`, `inside_outline`, per-field shift) | the store | every cell |
| The build's own record: stage error, orientation, pairs lined up (fields); pixel scale, segmentation match `near`, fields short, files unread (final spots) | the work folder's reports | every set |
| Molecules against masks (`inside_3d`, `inside_2d`, `near_cells`, `z_offset_um`) | the baseline spot files + masks | 8 tissue-rich fields a set |
| Seams: the same cell in two neighbouring fields' masks | the masks | the sampled fields' right and lower neighbours |
| Images per round × set: own / borrowed / left out; fields moved by their own measure vs kept the mosaic's; every field's distance to its cells on the written image (> 2, > 5 µm); a borrowed round's offset to its donor | `merfisheyes_placement` + `image_fields.json` (new: `place_set` keeps each field's measure before and after) | every field |

Warnings (`WARN`, to be settled on real runs before they are fixed): outline
offset median > 2 µm; < 90 % of cells inside their outline; field shift p90 >
2 µm; < 50 % of sampled molecules near a cell; |depth| > 1 µm; seam median >
2 µm; stage error median > 1 µm; blanks > 10 %; a set left out, fields
skipped or short; an image round left out, borrowed without its offset
measured or with it uncertain (± > 2 µm), moving < 50 % of its fields by their
own measure, or with > 10 % of its measurable fields > 2 µm off.

Tests: `tests/python/test_raw_merfish_report.py` — a conversion writes the
report, the attribute and `stats.json`; cells moved 5 µm off their outlines are
warned; molecules in their cell read inside and at its depth, 2 planes deeper
read +1 µm; a field placed 2 µm wrong shows 2 µm at its seam. And
`test_a_mosaic_is_placed_field_by_field` checks the per-field rows.

First real run (2026-12-21, on the user's request): the merged
HttHuman_Sonia_AGG_CAG store (9 sections, 185,721 cells, 7.46 B molecules; no
conversion record, work folders gone), 25–31 s. It found the report could not
read a merged store's placement record (`{"merge": [sections], "from":
{source: [rows]}}`, written by the merge scripts): now each round is named by
the section its set became and a set not merged is dropped
(`test_a_merged_stores_placement_names_rounds_by_section`); a store with no
conversion record says so instead of showing empty answers. Numbers: cells sit
0.57–0.70 µm (median) from their outlines' centres, 100 % inside, field shift
p90 0.16–0.21 µm in every section; 14 warnings, all "borrowed round, its own
offset not measured" — true of the record, though Aug's polyA was corrected by
hand on 12-20 (`fix_polyA.py`, ≤ 0.6 µm after), which only the merge folder
records, not the store.

Open:
- **Real runs.** The first converted real test is the next sample the
  conversion-runs session converts (the user's choice); then Sonia's 08_03 numbers by hand (12-16:
  molecules 0.17 µm from their masks, depth ~1.2 µm, seams 1.2 µm median, image
  rounds as in that day's notes) are the check, and the thresholds are settled.
- Not measured yet: the decoder's own round-to-round drift (Sonia's
  `drift_all/`, per field and round), per gene group alignment (final spots'
  groups), a channel against the other channel of the same round, and
  `meyes_raw_check` on a converted store repeating the warnings.
- Image rounds placed before this (stores converted before 2026-12-21) have no
  `image_fields.json`: their report gives the placement record only, and says so.

**5. Later.** §1b layouts turned into the baseline by an adapter; the same
`prepare_merfish_run.py` in the server worker
([ONE-PIPELINE.md](ONE-PIPELINE.md)) and on the cluster
([BIL-CLUSTER.md](BIL-CLUSTER.md)).

## 4. Questions — answered 2026-11-27

These were required before any step started.

1. **Overlaps.** Does the lab pipeline already drop duplicates in FOV
   overlaps, or do we? If we do: keep each molecule and cell in the field
   whose centre is nearest?
2. **"Final" spots.** Are `saveDecodedFinalV1` / `final_spots*` already
   filtered by score, or should a threshold be offered? Which folder is
   the one to read when a run has several (`final_spots2` vs
   `final_spots4`, `FinalDecodedSpotsFineSegmCorrect`, `…_corrected`)?
3. **Sets.** Is each set a separate section, and are the `*_um_abs`
   coordinates one stitched frame per set?
4. **The 3×3 run** (`XFall` / `genesall`, no cell table): molecules only,
   or is its cell table elsewhere?
5. **Who produces this format.** Only this lab, or collaborators running
   the same pipeline? Decides how forgiving detection must be.

**Answers (user, 2026-11-27):** Jess's runs are the baseline — "some
people process differently but hers is a good baseline for what the data
needs to look like before conversion."

1. **Overlaps** — done upstream for molecules (`final_spots`, nearest field
   centre). The per-field mats are not; the converter applies the same rule
   to cells, as her Step6 does. The check flags spots that look
   un-de-duplicated.
2. **"Final" spots** — `final_spots/`, already `scoreA > -0.5`. No threshold
   offered. (`score` is left off the converted molecules: step 2.)
3. **Sets** — one section each; each set is its own stitched frame
   (pixels × `pix_size`); sections go side by side in one store.
4. **The 3×3 run and the other §1b layouts** — not targeted first: they are
   refused with a reason until an adapter brings them to the baseline.
5. **Who produces it** — the lab, processed in different ways; the baseline
   is what a run must look like. Detection is by members and columns, and a
   refusal says what is missing.
6. **Orientation** — first "fixed downstream, kept as written"; changed by
   the user on 2026-11-28 after viewing the converted store (the sections
   showed upside down, the grid bottom to top): y is flipped in the store
   and the grid's rows go down, so sections read as in the lab's plots.
7. **Cell table** (Claude's suggestion, taken 2026-11-27) — built from the
   mats, not from a finished h5ad: the check and conversion come before
   analysis, and not every run has one. An h5ad of the same run (`obs_names`
   = `Mcells`) can add its labels and embeddings by name.
8. **GFP** (Claude's suggestion, taken 2026-11-27) — `final_matsWithGFP`
   when present, its `ctsGFP` as a `gfp_count` cell column; the GFP spots
   (`GFP_xfit`) wait for their columns to be confirmed (step 3).

# Changelog

All notable changes to MERFISHEYES are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project follows [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
See [docs/RELEASING.md](docs/RELEASING.md) for how a release is cut.

## [Unreleased]

### Fixed

- **Zooming in far no longer turns the view black.** The camera's near plane
  was set once from the dataset's size, so on a large store (a 21 mm merged
  MERFISH run: 32 µm) zooming to a ~5 µm scale bar put the data inside it and
  clipped everything. The near plane now follows the camera in
  (`nearPlane`, `lib/webgl/scene-manager.ts`), in every viewer.
- **Up to 16 image channels show at once, not 8**, and turning one more on
  turns off the channel turned on longest ago, with a message naming it — not
  silently the first in the list.
- **A Visium output converts with its full-resolution image again.**
  `scripts/prepare_visium.py --fullres` stopped with "got multiple values for
  keyword argument 'scale_factors'": spatialdata-io's Visium reader sets the
  full image's pyramid itself, so the scale factors now go only to the
  Visium HD reader, which takes them as an override.

## [0.20.1] - 2026-12-17

### Changed

- **Opening a dataset from its Explore page is obvious.** A large button sits
  beside the title (**Open in viewer**, or **Choose one of N datasets** on a
  project), the picture of a single dataset opens it, each row of a project
  has a blue **Open** button, and the list comes before the description.

## [0.20.0] - 2026-12-16

### Added

- **One upload page.** The homepage no longer asks "single cell or single
  molecule" first. There are two cards, **File** (`.h5ad`, `.parquet`,
  `.csv`) and **Folder** (Xenium, MERSCOPE, `.zarr`, or an already-processed
  folder), and each drop is routed by what it holds. Four example datasets
  sit beside the cards with a button to Explore. In server mode the optional
  MapMyCells cell type CSV is a strip under the cards.
- **A rebuilt page for one dataset or project** on Explore (`/explore/[id]`).
- **Cell outlines in the docs** (`/docs/prepare#outlines`): which outline
  inputs are read, what is kept, and what is not read.
- **See your own data with Claude before converting it.** The MERFISHEYES
  extension for Claude (0.5.11) opens an `.h5ad`, a Xenium export, a MERSCOPE
  region or a molecule table in the viewer as it is, served from your computer
  and read by the same code as drag-and-drop. Nothing is converted unless you
  ask; a Visium output or a raw MERFISH run is converted after Claude asks.
- **A "With Claude" page in the docs** (`/docs/claude`): what the extension
  does, installing it, and seeing your data first. The extension downloads
  from `/download/claude-extension`, which always points at the newest
  version.
- **Raw MERFISH runs through Claude**: a decoder's final spots, field by
  field; cell outlines from the run's own segmentation; mosaics found in the
  run's other locations and added to a converted store; molecules kept in 3-D.
- **Expression levels in the library search**: Claude can find datasets where
  a gene is expressed above a level, not only measured.

- **Tiled cell shapes (SpatialData RFC 4, draft).** A store whose cell
  outlines carry a tile index — `spatial/shapes.parquet` sorted by tile, with
  `tile_offsets` and `tile_bounds`, as the `spatialdata` reference
  implementation writes it — is read by tile: only the row groups holding the
  view are fetched, by byte range, as you pan and zoom, instead of the whole
  file. Its GeoArrow geometry is read as written. Stores without the index
  are read as before.

### Changed

- **Split screen syncs every layer's settings**, not only genes and cell
  types: the cells' dot size, opacity, colormap and scale; the molecules'
  size, opacity and per-gene colour, size and shape; the image channels'
  colour and contrast; the shapes' style. The camera, 2D/3D, rotation and
  flips stay per panel. "Keep selection across columns", when turned on,
  now matches cells on **All** by default; links carry the choice.
- **SpatialData-DB datasets are hidden from Explore for now**, because their
  hosting is down and the stores cannot be read. Nothing is deleted.
- **Explore's filters** (where the index search is on): one gene search at
  the top with suggestions and Measured / Expressed, a condensed sidebar
  that appears with the page and lists every value, and no SC / SM / IMG
  badges on the cards.
- **"What can I upload?", the Load from S3 dialog, the README and the docs**
  describe the one upload page.
- **The Sponsor button is gone from the navbars**; the card on the About
  page stays.

- **One name per catalog value.** Spellings that differ only by case,
  spacing, hyphens or a known synonym are one value in Explore's filters, the
  library search and the public index (Mice → Mouse, WT → Wild type,
  C57Bl6 → C57BL/6; db/db stays lowercase). The names live in
  `docs/specs/conventions.json`.
- **The upload page and the extension share one reader** for dropped raw
  data, so what opens in one opens in the other.

- **Prepared stores carry tiled cell shapes.** `scripts/prepare.py` and the
  scripts it runs (Xenium, MERSCOPE, a raw MERFISH run, a folder or an
  existing store) now write the cells' outlines with the RFC 4 tile index, so
  the viewer reads only the part in view. Cells without an outline stay in
  the table. The released `spatialdata` library (0.8) does not read this
  draft layout: open such a store there with
  `read_zarr(store, selection=("tables", "points", "images"))`, and the
  outlines as GeoParquet from `shapes/<name>/spatial/shapes.parquet`.

### Fixed

- **A store's molecules dropped on their own open.** Dropping a SpatialData
  store's `points/` folder, or one points element, opens it in the molecule
  viewer instead of offering to process it on the server.
- **A drop right after the page loads** no longer asks a signed-in person to
  sign in.
- **A lone processed molecule folder** on the Folder card keeps its own save
  dialog.

## [0.19.0] - 2026-12-07

### Added

- **The camera is part of the link.** Once you pan, zoom or rotate the cell
  or the molecule viewer, the page's address carries where the camera is, so
  **Copy link to this view** opens on the same spot instead of the default
  framing. A link's camera wins over the owner's saved default view; a link
  made before any move carries none and opens as before.
- **Colours by hex.** The field under every colour picker (cell types,
  molecule genes, the labelled-molecule legend, "One colour") now shows the
  colour as hex and can be typed or pasted into. Image channels have a hex
  field beside their swatch.
- **Copy or paste a set of colours.** **Colours { }** in a legend shows its
  colours as JSON to copy, and takes a pasted mapping of names to hex colours
  — JSON or a Python dict — to set many at once. Names the legend does not
  have, and values that are not hex colours, are listed and skipped.
- **How far out the cells' shapes are drawn is a setting.** "Shapes shown up
  to (mm across)" in Advanced settings sets the widest view that still draws
  the cell polygons: 2 mm as before, up to 20 mm. It is kept in the link.
  Past about 80,000 shapes in view, only some are drawn.
- **Colour by a continuous column while selecting cell types.** **Colour
  by** in the Celltype panel takes a continuous column (a score, a
  pseudotime): the cells take its gradient while the cell type column stays
  open, so ticking types shows it on those cells only and greys out the
  rest, as a gene does. It works with a selection kept across columns, shows
  in the legend with its scale bar, and is kept in the link. A selected gene
  is shown instead of it.

### Changed

- **The export box is its own button, and stays on the tissue.** It moved
  out of the Camera panel to an **Export box** button at the top right of the
  cell and molecule viewers (2D view; `B` toggles it). The box is now anchored
  to the region it frames, so it follows pans and zooms instead of staying
  fixed on the screen. It is hollow: the scene inside is hovered, clicked,
  panned and zoomed as usual, and the grip in its bar moves it. Drag an edge
  or corner to resize it (Shift keeps its proportions), type its size in mm,
  or press `F` to fit it to the view. `⌘/Ctrl C` copies the picture and
  `⌘/Ctrl S` saves it, as the Copy and Save buttons do. It opens at half the
  view instead of a fixed 1 × 1 mm.
- **"Keep selection across columns" moved to the Celltype panel**, from
  Advanced settings, as a **Keep selection** button beside **Colour by**.
- **A SpatialData store's continuous columns are known before they are
  read**, from how they are stored (floating-point numbers), so they are
  marked as numerical in the column list from the start.

## [0.18.1] - 2026-12-05

### Fixed

- **"Unselected shapes alpha" works when the unselected cells are hidden.**
  With "Greyed-out alpha" at 0 the outlines of cells outside the selection
  stayed at full opacity whatever the slider said. The slider is also
  applied at once, without the view having to move first.

## [0.18.0] - 2026-12-04

### Added

- **A white background for the cell viewer.** "White background" in Advanced
  settings draws the scene on white instead of black, for figures; the scale
  bar turns dark with it. The browser remembers the choice across datasets.
  The image and molecule viewers stay black for now.
- **A selection across several cluster columns.** With **Keep selection
  across columns** switched on in Advanced settings (it is off by default, and
  remembered per browser), what is ticked in one
  column is kept when another is opened, so cell types and, say, regions can
  be selected together. The legend lists the kept selections and switches
  between **Any** (cells in either: the union) and **All** (cells in every
  one: the intersection). Cells are filled in the open column's colours with a
  border in the first other column's, and the link carries the selection.
  Re-picking the open column still clears its selection.
- **Cell outlines follow the selection.** A shapes layer draws a cell's
  outline in its border colour when it has one, and "Unselected shapes alpha"
  in Advanced settings fades the outlines of cells outside the selection; 0
  hides them.
- **Cell outlines as an overlay.** The Overlays dialog has a third section,
  Shapes: paste the link of a public SpatialData store (or of the folder
  holding it) and its cell outlines are drawn with your cells when you zoom
  in. The two datasets share no cell ids, so each outline goes to the cell
  whose centre lies in it; the cells must keep their original coordinates.
  `mapping.json` names the store as `shapes`. The dialog's three sections
  have icons.

### Fixed

- **Cell outlines are drawn in the cells' own colours.** A shape was lighter
  than its dot and its legend chip unless the colour was fully saturated (a
  mid green came out teal): the colour was encoded for the screen a second
  time.
- **Shuffling colours no longer gives two items the same colour.** The
  default palette lists three of its colours twice, and a shuffle could draw
  both copies; each colour is now drawn once.

## [0.17.2] - 2026-12-02

### Added

- **A saved default view keeps the selected cell types and the camera
  position ([#206](https://github.com/kresnajenie/merfisheyes/issues/206)).**
  "Save current view as default" now also records which cell types of the
  column are selected and where the camera is (position, target and, in 3D,
  its roll). The dataset opens on exactly that view: a few landmark cell
  types, seen from the angle the owner chose. A default saved before this
  opens as it did.

### Fixed

- **A dataset processed on the server opens with its cell types again.**
  Since 0.17.0, one whose saved view names no column (the upload's "open in
  3D" on its own, for example) opened with no column chosen: no cells, an
  empty cell-type list, "undefined" where the column's name goes. It opens
  on its best column, as before.
- **A saved default column opens with its cells
  ([#206](https://github.com/kresnajenie/merfisheyes/issues/206)).** On a
  dataset processed on the server, saving a default column other than the
  one the dataset opens with by itself gave an empty scene and an empty
  cell-type list until the column was picked again: the column was selected
  by name without its values being loaded.

## [0.17.0] - 2026-11-25

### Added

- **Float images are drawn** (MIBI and imaging mass cytometry, about 4,400
  SpatialData-DB datasets). They were refused as "Unsupported image data
  type: float32" and only the cells showed. Each channel's brightness is set
  from its own values, and its sliders and boxes take fractions
  ([#218](https://github.com/kresnajenie/merfisheyes/issues/218)).
- **An image on its own has the camera panel**: Reset View (R), rotation and
  flip, about the image's centre.
- **Technology presets.** A dataset opens with the settings of its
  technology (colormap, cell opacity, hiding zero counts, spot and bin
  size); Visium HD and Visium are the first. Presets are edited at
  `/presets` by people a super admin has given the permission to, and
  `?preset=<hash>` previews a draft before it is published.
- **Cell opacity slider**, kept in the link.
- **About this dataset.** The info button beside Share, in the cell,
  molecule and image viewers, shows the metadata a store carries: organism,
  tissue, technology, sections, where it came from.
- **MERFISHEYES for AI agents.** The site is an MCP server at `/mcp`, and
  `@merfisheyes/mcp` is the same for local use and Claude Desktop: an agent
  can search both libraries (by organism, tissue, disease, technology, genes
  measured or expressed), read your own projects once you sign in, and hand
  back a link to the viewer already set up.
- **Split-screen sync between cells and molecules.** Sync used to be offered
  only when both panels had the same kind of data, so a cell dataset beside
  a molecule dataset shared nothing. Now, when one side has cells and the
  other only molecules, their genes follow each other by name: the gene
  chosen for the cells is shown among the molecules (choosing another swaps
  it), and a gene added to the molecules becomes the cells' gene. The
  molecules' other genes stay as they are. A gene the other dataset hasn't
  got is skipped with a warning.
- **A molecule viewer link keeps the molecules' opacity**, as it already
  kept their genes, colours and sizes. Older links open as before.
- **SpatialData-DB up to its 8 November release**: 12,159 stores on
  Explore (it was 3,222).
- **A download bar that says how much.** While a dataset opens, and
  whenever the viewer reads more (a gene, image tiles, molecules, cell
  outlines), it shows megabytes received of megabytes announced and files
  finished of files asked for: on the loading screen while opening, at the
  bottom of the viewer afterwards. The viewer only ever reads the part of a
  dataset a view needs, so the total is that part, not the size of the whole
  dataset. Reads shorter than 0.4 s don't show.
- **Choose which image of a store is drawn, and draw a photograph in grey.**
  A store with more than one image (an Atera store's H&E photograph beside
  its fluorescence stain) lists them in the Image panel, and an H&E image has
  a **Greyscale** box so its colours do not compete with the gene's. Both are
  kept in the link.
- **SpatialData-DB cards have a preview image**, the one SpatialData-DB
  serves for each dataset. A dataset it has no image for keeps the plain
  card.
- **Two images of a store together.** *On top* in the Image panel draws a
  second image over the first (H&E over the fluorescence stain, or the other
  way round), seen through at an opacity you set, with its own channels and
  greyscale. Kept in the link.

### Changed

- **Cells outside the selected cell types fade as you zoom out.** With the
  whole dataset in view they are a faint grey, so the selected types show
  where they sit in the tissue; zooming in brings them back, fully by about
  four times closer. *Unselected fade* in Advanced settings sets that zoom
  (lower is faster, 1 turns the fade off) and is kept in the link.
- **Every viewer has the same buttons at the top right**, in the same order:
  Camera, Hide UI, About this dataset, Share. An image opened from disk keeps
  its Share button, switched off, and says why (a file on your disk has no
  link).
- **The connected-agents list on the account page is shorter**: each agent
  shows its permissions, projects and when it was last used.
- **Genes are listed in the dataset's own order**, which is often a ranking
  (highly or spatially variable genes first), not alphabetically. **A→Z** in
  the gene search box sorts them, and a second click goes back.
- **Genes and numerical columns are coloured with viridis by default**
  (it was blue–white–red). A link or saved view that names a colormap keeps
  it; one made with the old default and never changed now opens in viridis.
- **Visium spots and Visium HD bins stay at their real size.** The size
  slider no longer scales them (it is not shown for these datasets): a
  spot's diameter and a bin's side are measurements. It is a setting of the
  technology's preset (*Spot and bin size* at `/presets`), on by default,
  and Visium is now a technology with a preset of its own.
- **Zooming a 2D view centres on the cursor** (or on the middle of a pinch)
  instead of the middle of the screen, as a map does; the UMAP panel too.
  3D views are unchanged
  ([#213](https://github.com/kresnajenie/merfisheyes/issues/213)).
- **One finger moves a 2D view on a phone or tablet.** It took two fingers
  before, the same two that zoom.
- **Cell outlines show from further out.** They are drawn once the view is
  under 2 mm across (it was 1 mm), with up to 80,000 at once.

### Fixed

- **"Loading expression" no longer stays after switching genes quickly.**
  Picking another gene while one was still downloading left the first
  gene's loading message on screen for good.
- **A dataset processed on the server opens with its saved view
  ([#206](https://github.com/kresnajenie/merfisheyes/issues/206)).**
  "Save current view as default", and the upload's "open in 3D", were saved
  but not applied when the dataset was opened again, because a server
  upload opens as a SpatialData store and that viewer read the saved view
  without using it. It now opens with its saved 2D/3D view, column, colours
  and rotation, as other datasets do.

## [0.16.0] - 2026-11-08

### Added

- **Keyboard shortcuts for what the scene draws.** `C` cells, `M` molecules,
  `I` the image, `P` cell polygons, and `?` for the list of them, which greys
  out what this view hasn't got. `H` (hide every control) is in the list too.
  Keys are ignored while you are typing, and act on the main viewer — a split
  screen's right panel keeps its own buttons.
- **Recolour several cell types or genes at once.** Shift-click a range of
  legend chips, or ⌘/ctrl-click to pick them one by one, and give them all one
  colour — then **Spread** to make them different again, keeping away from the
  colours around them, or **Shuffle** for another arrangement. A plain click
  still opens that chip's own colour picker. Both legends work this way.
- **Overlay an image by pasting its link.** The image picker takes a link as
  well as one of your own images: an OME-Zarr image, or a SpatialData store
  (or the folder holding it) with an image among its cells, molecules and
  shapes — only the image is drawn, the way a pasted molecule link lends only
  its points. A store with several images asks which one. An image that is
  the link itself still joins your account; one taken out of a store is drawn
  by its link alone, with no dataset made of it.

### Fixed

- **Transcripts and cells scale together when you zoom in (#196).** In the 2D
  view, transcripts were drawn at their own height above or below the cells,
  so zoomed in they grew faster than the cells, drifted off them, and those
  below the cells were hidden. Every dot also stopped growing at 200 px, so
  whichever layer was larger stopped first. In 2D, transcripts are now drawn
  on the cells' plane and on top of them, and dots keep growing with the
  zoom; the 3D view still shows each transcript's height.
- **A dropped `.h5ad` can have an overlay checked over it.** Molecules could
  be drawn over a folder of already-processed parts to see they line up, but
  not over a plain `.h5ad` — the button was missing, because only the folder
  path marked the preview's cells. It is there now, for any cells opened from
  disk. Nothing is saved either way: Upload & Save still sends only what was
  dropped.

## [0.15.1] - 2026-11-07

### Fixed

- **Images whose NGFF metadata sits at the top of `attributes` now open.** A
  Zarr v3 image written with OME-NGFF 0.4-style attributes (`multiscales` and
  `omero` beside each other, with no `ome` wrapper) was refused — the layout
  older versions of `ome-zarr-py` wrote, and still read. Some readers already
  accepted it and others did not, so such a store could load halfway: its
  placement was read while its pixels were refused. Every reader now goes
  through one rule — `lib/spatialdata/ome.ts` in the viewer,
  `validate_store.ome_attrs` in the scripts — and a test fails if a new reader
  reaches past it. The validator says so rather than failing. We still write
  only 0.5. `docs/specs/image-profile.md` lists which layouts are read;
  `docs/plans/OME-ZARR-COMPAT.md` has the background and the measurements.
- **A server upload keeps such an image.** The worker used to accept the
  folder and silently leave the image out of the store. It now keeps it and
  writes it in the 0.5 layout. The worker image is built from this release
  (pipeline version `8bae2f8`).

## [0.15.0] - 2026-10-29

### Added

- **An email when a save uploaded as it is is ready.** An image, a SpatialData
  store or an already-processed folder never goes to the server's worker, so
  it never sent the "ready" email the other saves do. It now does: one email
  per save, however many parts it holds, linking the cells first and the rest
  below. It is sent server-side to the signed-in owner (`/api/uploads/ready`);
  the request names only the save's datasets, never an address.
- **Overlay molecules by pasting their link.** The overlay dialog takes a
  link as well as one of your datasets: a public SpatialData store with
  molecules (or the folder holding it), a merfisheyes molecule folder, or a
  merfisheyes viewer link that opened one from S3. It is checked where it
  lives, the way the viewer opens it, and overlaid by its link alone, with no
  dataset made of it. A store with cells too lends only its molecules.
- **Check an overlay on a local preview before saving.** A folder dropped for
  a browser preview now has the overlay button too. Molecules pasted by link,
  or picked from your datasets, are drawn over the preview to see that they
  line up. Nothing is saved, and Upload & Save still sends only the dropped
  files.
- **Split-screen sync for images: which channels are on.** With an image in
  both panels, switching a channel on or off in one does the same in the
  other, matched by the channel's name, so two different images share the
  channels they have in common. Colours, contrast and the camera stay each
  panel's own. The change is kept in each panel's link (`img=` / `rimg=`).
- **Molecules in no cell, in the new format too.** A points element may
  carry an `unassigned` column, copied to `feature_major`
  (`docs/points-zarr-spec.md` §8.1). The validator checks it, and the viewer
  draws those molecules apart, with the same Assigned / Unassigned switches,
  colours and order as a legacy molecule folder.
  - `prepare.py` writes the column from MERSCOPE's `cell_id` without being
    asked, or from any cell column named with
    `--molecule-columns gene=G,x=X,y=Y,cell=C`.
  - A server upload's chosen cell column is passed the same way.
  - `legacy_to_points.py` keeps a folder's split.
  - Xenium's molecules are still not split, as before.
  - What counts as "no cell" is one rule, `meyes_common.unassigned_mask`,
    used by both writers.

- **A test that what you preview is what you save.**
  `tests/unit/preview-store-parity.test.ts` opens each tiny source the way
  the browser preview does, and the store `scripts/prepare.py` writes from
  it the way the SpatialData viewer does. It compares what a person sees:
  cells, genes, expression, which cells are drawn and where, the colour
  columns, the column it opens on, each label's colour, and embeddings.
  Today's differences are expected failures, each naming its cause and the
  step of `docs/plans/PREVIEW-SAVE.md` that removes it: the label sort,
  boolean labels, the coordinate and category columns the store offers, and
  Xenium's lost clustering. The committed stores
  (`scripts/testdata/make-tiny-parity-stores.py`) are checked against a fresh
  `prepare.py` run by `tests/python/test_parity_stores.py`. A real Xenium
  export runs with `MERFISHEYES_XENIUM` and `MERFISHEYES_PREPARE_PYTHON`.
- **Releases tag and publish themselves.** Merging a release into `main`
  tags it `vX.Y.Z` from `package.json` and publishes its GitHub Release with
  this file's section as the notes (`.github/workflows/release.yml`,
  `scripts/release-notes.mjs`); a test keeps the version and this file in
  step. `docs/RELEASING.md` steps 6–7.

### Changed

- **A dataset keeps its colours when you save it.** The browser preview and
  the SpatialData viewer now list a column's labels and deal its colours the
  same way (`compareLabels`, `columnPalette` in `lib/utils/color-palette.ts`):
  - Labels sort with their numbers by value, so `cluster_2` comes before
    `cluster_10` in the preview too. The SpatialData viewer already did this,
    so stores look as they did.
  - A table's own colours (scanpy's `uns[<column>_colors]`) are used by the
    SpatialData viewer too, not only the preview. A store that carries them
    now shows its authors' colours.
  - The viewer labels boolean columns `True` / `False`, as pandas and the
    preview do.
  - Columns that hold a cell's position (`center_x`, `x_centroid`, …: the new
    `tables.positionColumns` in `docs/specs/conventions.json`) are not
    offered as colours in the viewer either.
  - A MERSCOPE preview offers every `cell_categories.csv` column, as the
    saved store does, not just the first recognised one.
- **A Xenium export keeps 10x's own clustering when saved.**
  `prepare_xenium.py` reads `analysis/clustering/gene_expression_graphclust/
  clusters.csv` from `analysis.tar.gz` (or an unpacked `analysis/` folder)
  into the table as `Cluster`, which the preview already showed. The store
  now opens on it, not on `cell_area`, and gets its DEG stats. Server uploads
  send `analysis.tar.gz` (2.5 MB on a 2-FOV export). `z_level` joins the
  position columns: it is the cell's z-plane, not a colour.
- **A MERSCOPE region keeps its UMAP when saved.** `prepare_merscope.py`
  reads `cell_numeric_categories.csv` into `obsm/X_umap`, one row per cell,
  and server uploads send it.

  `tests/unit/preview-store-parity.test.ts` now finds no difference between
  a preview and its saved store on any tiny source. On a real Xenium export
  one remains, and it is open: the store also offers `nucleus_count`, which
  `spatialdata-io` reads from `cells.zarr.zip` and the preview never reads.

### Fixed

- **A SpatialData store's link keeps its view, 2D/3D included.** The
  SpatialData viewer, where every upload now opens, kept none of its cells'
  view in the link, so 2D/3D, the gene, the column and the cell types were
  lost on reload or when shared. It keeps them now (`v=`, `rv=` in the right
  split panel), as the cell viewer does. The camera button and the 2D/3D
  buttons also say what they are, and which mode is on, to screen readers.
- **The molecules of a store with cells too can be overlaid on another
  dataset.** The overlay dialog listed SpatialData stores, but one registered
  by its public URL (an Explore entry such as the 10-set mouse brain) was
  refused as having no molecules: the check looked only in the app's own
  bucket. It now reads such a store's metadata where it lives, and the viewer
  opens a store linked by its folder, so its molecules are drawn over the
  other cells while its own cells are left out.
- **A saved SpatialData store shows its UMAP.** A store's table may carry
  embeddings (`obsm/X_umap`), and its preview showed them, but once saved it
  opens in the SpatialData viewer, which had no UMAP panel. It has one now,
  for any store with cells, in a split panel too. Stores saved before this
  show their UMAP as they are; nothing needs re-uploading.
- **Split-screen sync is offered whenever both panels have something in
  common.** The sync button used to show only when both panels were the same
  viewer, and the sync itself ran only for the cell and molecule viewers. So a
  cell dataset beside a SpatialData store (every upload since the one
  pipeline) had no button, and two stores or two images showed a button that
  synced nothing. Now both read what each panel has open
  (`syncCapabilities`): cells beside cells sync cells, molecules beside
  molecules sync genes, whichever viewer shows them. A link with `sync=1`
  starts syncing once both panels have loaded, rather than possibly before.
- **The worker image can run `prepare.py` again.** Since the shared
  conventions file, `scripts/validate_store.py` reads
  `docs/specs/conventions.json` when it is imported, and `prepare.py`
  imports it on every run; the image never copied that file (neither the
  Dockerfile nor its `.dockerignore` named it), so the next rebuild would
  have failed every server upload at start. The image now carries it, and
  the build runs `prepare.py --help` and imports the entrypoint, so a
  missing file or package fails the build instead of the jobs. The image in
  production predates the conventions file and was not affected.
- **A MERSCOPE preview's UMAP no longer shifts cells.** A cell with no point
  in `cell_numeric_categories.csv` was skipped, moving every later point onto
  the wrong cell; and when the first cell had none, the UMAP was dropped
  altogether. A cell without one is now kept, and not drawn. The MERSCOPE
  preview also stopped offering its internal `_umap_x` / `_umap_y` row
  fields as colours.
- **The browser preview showed 0 genes for an `.h5ad` written by current
  anndata** (0.13, with pandas 3), which stores the gene names and string
  columns as nullable arrays (`values` + `mask`). It also skipped every
  nullable integer and boolean column. All of these now read; a missing
  value is `""` (or `NaN` for a number).
- **The preview takes the gene names from the index `var` names**: a table
  indexed by `gene_ids` (Ensembl) listed 0 genes. It now lists what the
  store saved from the same file lists (`SpatialDataTableAdapter.loadGenes`'s
  rule).
- **Cells with a missing position no longer shift every later cell.** An
  `.h5ad` with positions in `obs`, a Xenium export or a MERSCOPE region
  dropped such rows from the positions but kept them in the clusters and
  expression, so after the first one every position belonged to the wrong
  cell. They are kept with no position (not drawn), and the point cloud's
  bounds leave them out, so three.js no longer logs "radius is NaN".
- **MERSCOPE's unnamed first column** (the file's row index) is no longer
  offered as a colour.
- **`scripts/prepare.py` exits 3 when it writes no store.** A merfisheyes
  molecule folder on its own exited 0 with a `mapping.json` naming a store
  that was never written, which the server would have finished as an empty
  dataset; the worker now also fails a job whose `mapping.json` names
  nothing that exists.

### Removed

- **Duplicate uploads are no longer rejected.** A server upload whose raw
  files hashed the same as any other dataset's was marked FAILED with
  "Duplicate of …" and an email naming that dataset. The lookup covered every
  owner, so it showed you other people's dataset ids and titles, and on a
  cells-and-molecules upload it moved your molecules onto *their* dataset
  and regrouped it into a project of yours. The same files uploaded twice
  now make two datasets; the fingerprint is still stored as a record of what
  was uploaded (`docs/plans/PREVIEW-SAVE.md`, D4).

## [0.14.0] - 2026-10-24

One pipeline for preparing data: `scripts/prepare.py` for your own machine,
which the server can run too (behind `NEXT_PUBLIC_INGEST_PIPELINE=prepare`);
molecule opacity, molecules stores overlaying cells, split views of stores
and images, and a viewer that fits any window.

### Changed

- **Share shows a QR code.** The Share button opens a panel with the link
  to this view (still copied at once) and its QR code, to open the same view
  on a phone or from a slide. The link includes a change made just before
  (the view's settings were written to the URL 400 ms late, so a quick share
  could miss them).
- **Panels and columns fit the window.** The image and cell-shapes panels
  close on a click outside; the shapes panel sits beside its button. The
  left control rail and the legends scroll, with faded edges, instead of
  running off the bottom (the rail now holds the molecule opacity slider
  too), and the legends stop above the molecule status panel.
- **An image on its own has the viewer's buttons.** `/image-viewer` and a
  SpatialData store holding only an image get Split screen, Hide UI and
  Share, like the cell and molecule viewers (no camera panel: the image is
  flat), and both pages can split. A dropped image's preview splits too,
  without Share, since its files are only in that tab.
- **Image channels: a slider range and typed values.** Each channel's
  sliders span a range you can type (say 0–15000 of a 16-bit image's
  0–65535) for finer control where the data is, and each bound has a box to
  type it exactly; a value typed past the range widens it. The range is
  kept in the link (`img=`) with the window. The channel panel scrolls when
  there are many channels.
- **A molecules store overlays cells.** The Overlays dialog lists your
  SpatialData stores beside your single molecule datasets, and attaching
  one draws its tiled molecules over the cells (`mapping.json`
  `linkFormat: "store"`, `docs/specs/mapping.md`), in the SpatialData
  viewer and in `/viewer` alike. Attaching or removing keeps the rest of
  `mapping.json`, and the viewer reopens so the change shows at once.
- **Every link opens the viewer of what the dataset is.** The "dataset
  ready" and "already in your library" emails, the single molecule upload's
  email and the admin Community list chose between `/viewer` and
  `/sm-viewer` (by type or by an `sm_` id) and sent a SpatialData store to
  the wrong one; they now use `viewerHref`. The admin catalog import reads
  `/spatialdata-viewer` and `/image-viewer` links too.
- **Molecule opacity slider.** Below the molecule size slider (and beside
  it in the cell viewer while that slider is on molecules), one opacity for
  every molecule in the panel, in both molecule layers (a folder's per-gene
  clouds, a store's tiled points). Below 100% molecules blend and stop
  hiding the ones behind them, so where they pile up reads denser when
  zoomed out. A uniform: moving it uploads nothing.
- Docs: the user guide's *Sharing on Explore* page describes the three
  collections on Explore (curated, SpatialData-DB, Community) and that every
  card opens the dataset's own page; `scripts/README.md`, the SpatialData
  guide, the spec and `CLAUDE.md` say the same.
- **The names producers use, in one file.** `docs/specs/conventions.json`
  (with a schema) holds the default-table attribute, feature-index columns,
  default-colour priority, positional columns, cell-outline element names,
  the `_for_vitessce` sibling suffix, the square-bin pattern and the
  SpatialData-DB catalog's spellings, read by the viewer
  (`lib/spatialdata/conventions.ts`) and by `scripts/validate_store.py`
  alike. Supporting a new producer's naming is a line in that file; a test
  fails if a reader hard-codes one of its names. Guide:
  `docs/specs/conventions.md`. CosMx's `cells_polygons` is now a
  recognised outline element, so its Shapes button appears.

### Added

- **"Upload & process on server" can run `scripts/prepare.py`** (steps 2–3
  of `docs/plans/ONE-PIPELINE.md`), behind `NEXT_PUBLIC_INGEST_PIPELINE=prepare`;
  unset, nothing changes. The worker runs the same script a person runs, in
  its own environment with `scripts/requirements.txt`, and writes one
  SpatialData store per upload: the cells and the molecules beside them as
  one dataset (no separate molecules dataset or project), opened in the
  SpatialData viewer; a molecule table alone becomes a store of points. The
  upload sends what `prepare.py` reads — a Xenium export's seven files, a
  MERSCOPE region's tables, boundaries and transcripts — and the images only
  when "Also upload the images (N GB)" is ticked (it starts unticked). The
  compute tier is chosen from the upload's size instead of found by running
  out of memory. The molecules are flat on the cells' plane unless "Keep the
  molecules' Z" is ticked (also unticked by default; `prepare.py --keep-z`).
  A molecule table whose columns are not recognised asks for them, listing
  the columns in its schema; only the parquet footer or CSV header is read
  for that, and sample rows only from a first row group under 32 MB, so a
  10 GB Xenium table (one row group) is never read whole in the browser. On the Xenium lung and breast
  exports the worker's store and a local `prepare.py` run's are identical,
  file for file.

- **DEG stats live inside the table.** Every categorical column's per-gene
  mean (log-normalised) and fraction expressing are written into the
  SpatialData table itself — `varm/de_mean__<column>`, `varm/de_pct__<column>`,
  `uns/merfisheyes_de` (`scripts/de_stats.py`) — by `prepare.py` and
  `spatialdata_cluster.py`, so a store needs no `annotations/` folder beside
  it; the viewer's DEG panel reads them (older stores' `annotations/` still
  work).

- **`scripts/prepare.py`: one command to prepare your own data** (step 1 of
  `docs/plans/ONE-PIPELINE.md`). `python scripts/prepare.py INPUT OUT`
  recognises an `.h5ad` / AnnData Zarr, a Xenium export, a MERSCOPE region,
  a Visium output, a molecule table (a lab's own `Gene, X, Y, Z` columns too)
  or a folder of parts, and writes one SpatialData store with `mapping.json`
  and `stats.json`, never changing INPUT. Images are written when the input
  has them (`--no-images` to skip); `--labels` adds a MapMyCells CSV;
  control probes are left out of every table; an `uns` entry the Zarr writer
  refuses is left out with a warning; cells are placed from `obs` coordinate
  columns when `obsm` has none; Xenium no longer keeps a second (parquet)
  copy of the molecules. Packages pinned in `scripts/requirements.txt`
  (`requirements-prepare.txt` now points there); shared rules in
  `scripts/meyes_common.py`. The main README says where it is and how to run
  it. Exit codes 0 / 2 / 3 / 4.

- **Every kind of SpatialData-DB store opens: CODEX, PhenoCycler,
  spatial-CUT&Tag, spatial-ATAC-seq, MALDI-MSI and CosMx beside the RNA
  ones.** Measured on the root metadata of one store per technology
  (`tests/data/sddb/roots`): a table's features come from the index column
  `var` declares (`formula_adduct` in a MALDI table, `gene` in a CosMx
  one), not only `var/_index`; a dense `X` (every image channel a feature,
  as CODEX writes it) is read one feature at a time; a table with no
  `obsm/spatial` (CosMx) draws its cells at the centres of the shapes it
  annotates, read from the Point `<region>_for_vitessce` element when there
  is one (35 MB for 1.46 M cells, against 265 MB of polygons) and matched
  by instance id; an image placed by an `affine` that rotates (a MALDI
  optical image, 91° in one store) is drawn as is, the levels staying in
  the image's own frame and the placement being one matrix on the layer;
  and an image of any number of channels (84 in a CODEX store) compiles,
  the layer showing at most 8 at once through fixed shader slots. The
  validator (`scripts/validate_store.py`) applies the same rules, and the
  profiles say so (`docs/specs/table-profile.md`, `image-profile.md`,
  `store-layout.md`). Fixtures shaped like the real stores, built by the
  `spatialdata` library: `scripts/testdata/make-tiny-modalities.py`.
- **Processed data on "Upload & process on server".** A SpatialData store,
  separate stores, an OME-Zarr image or merfisheyes output folders dropped
  on the server card are uploaded as they are, the same as Upload & Save
  from a preview, without opening them first; it used to say "No
  single-cell data found". Raw exports still go to the worker.
- **Separate SpatialData parts become one store.** A store without a table
  (tiled molecules, an image) and a standalone OME-Zarr image beside a store
  or table join it as its elements, in the preview and when saved; only the
  root `zarr.json` is rewritten to list them.
- **Drop matrix tests**: every combination of a table (CSR `X` + CSC layer,
  or CSC `X`), an image and tiled molecules, in four layouts, dropped through
  the drop zone (`e2e/tests/viewer/drop-matrix.spec.ts`), saved and sent to
  the server card (`e2e/tests/upload/drop-matrix-save.spec.ts`), and timed on
  real stores (`e2e/perf/real-drop.spec.ts`) and real uploads, prepared or
  raw (`e2e/perf/real-upload.spec.ts`); tiny stores whose `X` is CSC
  (`scripts/testdata/make-tiny-csc-x.py`) and whose indexes have names
  (`make-tiny-named-index.py`).

### Fixed

- **A split view opens SpatialData stores and images.** The right panel
  only knew cells and molecules, so a SpatialData store (every SpatialData-DB
  card on Explore, a store saved or processed here) or an image opened as
  cells and failed. It has a panel for each now, chosen by the dataset's
  type, a pasted link's viewer, or the page itself ("Same Dataset" on a
  store's page). A SpatialData page keeps its split in the link, and the
  split's part of the link no longer races the panels' image settings
  (both written straight to the address). The split and close buttons have
  accessible names.
- A dataset processed into a SpatialData store opened in the wrong viewer
  from the upload bar's "View dataset" link (`/viewer/…`, which cannot read
  a store): the status route picked the viewer by "single molecule or not".
  It now gives the dataset's own viewer (`viewerHref`), and a `/viewer/…`
  link to a SpatialData store, as already shared, opens the store.
- A molecule table uploaded on the single molecule card under the prepare
  pipeline became a SpatialData store but would not open (400, "Invalid
  dataset ID format"): the store's routes (`/api/datasets/[id]`, `/list`,
  `/object`) took only `ds_` ids, and it keeps its `sm_` one. They take any
  app dataset id (`isAppDatasetId` in `lib/datasets/kind.ts`).
- **An error stays until you close it, and a failed upload is emailed**
  (kresnajenie/merfisheyes#166). Errors shown by updating a loading toast
  (a gene that failed to load, a column that failed, split-screen sync)
  closed after 3–5 s; every error toast now waits to be closed. Closing one
  while a dialog was open closed the dialog instead and took a second click;
  toasts are now outside every dialog's "click outside". An upload that
  fails in the browser — Upload & Save of cells, molecules or a processed
  folder, or the transfer of a server upload — emails the signed-in user the
  reason (`POST /api/uploads/failed`), as a failed server run already did,
  and marks its dataset FAILED when one was made, instead of leaving it at
  UPLOADING. Upload & Save of a pre-chunked molecule folder is tested end to
  end, its failures included.
- Local test runs no longer send real email: the test server gets empty SES
  keys, where it used to pick up a developer's staging ones.
- **A big raw file uploads several parts at once.** "Upload & process on
  server" sent a large file's 32 MB parts one after another over one
  connection: 3.3 MB/s from the lab for Beaumont set1's 6 GB table. Six
  parts now go up at once (`uploadParts` in `lib/upload/uploadRawToS3.ts`;
  measured from the lab to S3, 4.5 MB/s for one and 20.3 MB/s for six, and
  a browser opens at most six connections to S3), and their upload links
  last 12 hours instead of 1, which a slow link used to outrun past ~11 GB.
- A store's tiled molecules without a table were dropped: a molecules-only
  store bounced back to the homepage, and one with an image showed the image
  alone. They now open in the molecule viewer, dropped or saved.
- A molecules-only store beside a table store could take the table's place
  (the first by name won), leaving no cells.
- Several folders dragged in at once overwrote one another's root metadata,
  keeping only one of them.
- A store holding only molecules opened with the camera on an empty patch
  of the plane, so none were drawn; the molecule scene now frames them.
- The local `@upload` test stack no longer calls AWS Batch: with a custom S3
  endpoint no job is submitted (it was reaching Batch with a developer's
  staging settings, refused only for the wrong keys).
- **A lab's own molecule table processes on the server.** The worker read
  only Xenium's (`x_location`) and MERSCOPE's (`global_x`) column names and
  failed on anything else (`Gene, X, Y, Z`); it now takes a gene column and
  x / y (/ z) by name in any case, and a failure names the columns it found.
- **A molecule table beside the cells is found by its columns** on the server
  card, not only when "transcript" is in its name.
- **Gene names stored as bytes** (Xenium Onboard Analysis 1.x `transcripts.parquet`)
  crashed the molecule processor ("cannot use a string pattern on a
  bytes-like object"); they are read as text.
- **A failed processing job says why.** When the worker's report did not
  arrive, the dataset only said "container exited with exit code 1"; the
  worker now also leaves its reason beside the dataset, and the app reads it.
- **Error messages stay on screen until closed** instead of vanishing after
  a few seconds.

## [0.13.0] - 2026-10-21

Every dataset of SpatialData-DB on Explore, and a page of its own for every
dataset.

### Added

- **SpatialData-DB on Explore** (#162). Every dataset of the public
  [SpatialData-DB](https://lamin.ai/scverse/spatialdata-db) instance is an
  Explore card, read from the `catalog.parquet` the project publishes with
  each `catalog-<date>` release of `theislab/spatialdata-db-client` (their
  schema vendored in `lib/sddb/catalog-schema.ts`; one row is one card in
  `lib/sddb/catalog-row.ts`). `scripts/sync-sddb-catalog.ts` registers each
  store as an admin-owned dataset named from the catalog, upserts by the
  catalog uid, unpublishes uids that left the release and fails unless what
  it published equals the release's uid set; `--limit=N` syncs a sample
  spread over the technologies. Run by hand, dev first, then production;
  never on a schedule. A **SpatialData-DB** category, a licence chip on
  every card that has one, licence and source in the info modal and a
  "View on SpatialData-DB" link on the page. Catalog rows gain `source`
  (`curated`, `bil`, `community`, `sddb`) and the licence and provenance
  columns (migration `20261021100000_catalog_sddb_source`). Spec:
  `docs/specs/sddb-catalog.md`.

### Changed

- **Every dataset opens its own page** (#162). An Explore card is a plain
  link to the dataset's page (`/explore/[id]`, the BIL page for BIL rows)
  instead of jumping straight to a viewer; the page lists the dataset's
  parts and opens the viewer from there. The page groups entries by kind,
  so a SpatialData store is listed under Single Cell and opens in the
  SpatialData viewer, and an image gets its own row; before, the page
  showed no entry at all for a SpatialData store. Both links come from one
  module, `lib/explore/links.ts`.

## [0.12.0] - 2026-10-20

Molecules streamed by view from a tiled points element, cell polygons,
Visium and Visium HD, one way to prepare data from any source, and the
loading and rendering of every element measured against human time.

### Added

- **Molecules as a multiscale Zarr points element, streamed by view**
  (#150). A SpatialData points element stored as Zarr instead of Parquet
  (`docs/points-zarr-spec.md`): level 0 holds every molecule, each further
  level a uniform quarter; each level in two row orders (by tile, by gene)
  with an index, so the viewer reads only the tiles under the camera, at
  the level whose count fits the budget, by HTTP range requests. A
  **Detail** setting (Auto, More, All), a molecule panel with per-gene
  progress and the bytes fetched, and molecules kept at least 1 px when
  zoomed out. Measured on an 11.24 billion-molecule, ten-section mouse
  brain store: a whole-atlas view of three genes reads 29 MB.
- **Cell polygons from a store's shapes** (#151). A **Shapes** button on the
  rail: outline or filled, with an opacity slider, each polygon in its
  cell's colour, drawn when zoomed in below 1 mm.
- **Visium and Visium HD** (#158, #159). A store's elements are placed
  through its named coordinate systems, so Visium stores, which have no
  `global`, open with the H&E under the spots. Spots and bins are drawn at
  their real size and shape, as the cells, in the cell's colour, with
  nothing extra downloaded (the radius from the shapes file's footer, the
  bin side from the grid's pitch). The curated default table is the one
  opened. A census of every store in SpatialData-DB (1,884) and the
  profile of what they need (`docs/specs/sddb-profile.md`,
  `docs/plans/SDDB.md`).
- **Preparing data: one script per source into one SpatialData store,
  with the tutorial** (#160). `/docs/prepare`, the README and the script
  guide show exactly what you start with and what you get. Scripts:
  `prepare_folder.py` for parts you already have (an AnnData table in
  h5ad or Zarr, a transcripts table, an OME-Zarr image or a per-gene
  molecule folder), `transcripts_to_points.py` (a Parquet or CSV table
  straight into the tiled points element), `image_to_ome_zarr.py` (a TIFF
  as OME-Zarr with a pyramid), `prepare_xenium.py`, `prepare_merscope.py`
  and `prepare_visium.py`. The output is one store: the table with a CSC
  copy of `X` and, with `--cluster`, Leiden clusters in `obs/leiden`; the
  image written by the `spatialdata` library; the molecules as the tiled
  points element; the DEG stats in an `annotations/` sidecar. The expanded
  layout (store, molecule folder and image folder side by side) still
  opens and is what `--expanded` writes. A store the viewer cannot read
  as written is repaired in place: shapes parts into one WKB file, image
  chunks over 1024² rechunked, parquet points into the tiled element.
  Names in `mapping.json` may be relative to its folder.
- **Open in 3D by default** (#148): an Advanced option in the upload
  dialogs, and the owner's saved 2D/3D choice is now applied for
  single-cell datasets.
- **The formats as specifications** (#157): `docs/specs/` profiles for
  the store layout, the table, the shapes, the image and `mapping.json`,
  JSON Schemas, `scripts/validate_store.py` (run in CI on the fixtures),
  `scripts/legacy_to_points.py`, and a Python test job that also checks
  the `spatialdata` library reads what we write.
- **Budgets** (#152): `docs/specs/BUDGETS.md` states the human-time limits
  every change is judged by, with the perf suite measuring open-to-cells,
  first molecules, view settled, bytes per view and frames over 16 ms on
  the tiny and a generated medium store.

### Changed

- **One layer contract and one dataset loader** (#153). Every element
  drawn (image, shapes, points, molecules) is a `Layer` with one lifecycle
  in a registry; a scene renders only when something changed; every page
  and split panel opens a dataset through one loader with one loading
  screen.
- **One store for every reader** (#154). `ElementStore` holds one byte
  cache, shares reads in flight, cancels every read all the way to `fetch`,
  merges neighbouring range reads and bounds requests in flight; the
  consolidated metadata is seeded so opening a node costs no request; the
  points layer keeps a byte budget per view. On the medium store a gene
  settles in 2.7 s where it took 14.9 s, and a view in 13.5 s where it
  took 140 s.
- **Rendering within the frame budget** (#155). Molecule clouds carry
  positions only, with colour, size and shape as uniforms, so a restyle
  uploads nothing; cell buffers are reused and the gene percentile cached;
  hover picks through a grid; the pixel ratio is capped at 2; the shapes
  fill draws under the molecules. A heavy slider tick takes 2.6 s where it
  took 32 s.
- A cell dataset's overlays (a dropped folder's parts, the link registry,
  `mapping.json`, the app's mapping route) are resolved outside the scene
  (#156).
- The molecule overlay's size slider takes the same right-click min/max
  range editing as the cell slider (#149).
- Leiden clusters from `spatialdata_cluster.py` go into the table itself;
  the sidecar carries only the DEG stats (#160).
- The public skin reference store on the bucket was repaired with the new
  scripts: its polygons now load, and its image is in 1024² tiles.

### Fixed

- Dots invisible at the default size on graphics cards that draw nothing
  for sub-pixel points: the point size is clamped to at least 1 px (#149).
- A Visium image was drawn 148× too large (198× on Visium HD): an element's
  transform list holds alternatives, one per system, and was multiplied
  (#158).
- An H&E image showed as one blue channel: channels sharing a chunk are
  filled from one read, and r, g, b images open as RGB (#158).
- Recolouring 1.59 M cells by gene froze for seconds: the 95th percentile
  is taken by selection, not by sorting every cell (#150).
- A store whose index anndata writes as a nullable-string group registered
  with 0 cells and genes (#150).
- The tooltip said "undefined" with no column to colour by; a real-size
  cell keeps its size in every mode (#159).

## [0.11.0] - 2026-10-14

A user guide and a new About page.

### Added

- **A user guide at /docs, in the navbar.** Getting started, data formats
  (with a Python example for writing each one yourself), loading data, using
  the viewer, expression and DEGs (where values come from, raw vs log, and how
  DEGs are ranked), and sharing on Explore — with diagrams, and links that
  land on the exact section.
- **A new About page**: the team and principal investigators with photos,
  the Cleveland and Bintu Labs at UC San Diego, funding, and how to cite the
  bioRxiv preprint.

### Changed

- README, CLAUDE.md, TESTING.md and docs/spatialdata describe v0.10.0's
  features: Load from S3 for stores, images and folders; adding a store opened
  by URL to an account; image settings in the link; a Zarr v3 table on its
  own; images written by the spatialdata library.

## [0.10.0] - 2026-10-12

Data that is already processed opens as it is: drop a folder of cells,
molecules and an image, or paste the URL of one on a public bucket, and they
open overlaid with nothing converted.

### Added

- **Drop an OME-Zarr image to look at it.** An image folder dropped on the
  single-cell Folder card (Preview in browser) opens in the image viewer,
  read from disk as you zoom. Nothing is uploaded.
- **Already-processed cells, molecules and an image open together, as they
  are.** A folder holding a SpatialData store or a merfisheyes cell folder,
  a merfisheyes molecule folder and an OME-Zarr image — any of them, in any
  combination, recognised by content — opens overlaid without converting
  anything, so its size does not matter.
- **Upload & Save keeps the overlays.** Saving such a preview uploads every
  part as it is, each as its own dataset in one project, and the saved link
  opens with the molecules over the cells and the image under them. A
  SpatialData store can now be uploaded this way.
- **A Zarr v3 table opens on its own.** An AnnData written to Zarr v3, or
  the table copied out of a SpatialData store (`tables/<table>/`, or
  `tables/` itself), previews and saves without the store around it. Zarr v2
  AnnData folders open as before.
- **Load from S3 opens stores, images and whole folders.** The homepage box
  takes a SpatialData store, an OME-Zarr image, or the folder holding a store
  with its molecules beside it, which opens with everything overlaid. The
  folder's `mapping.json` names the store (`cells`); a store named after its
  folder is found without it.
- **A SpatialData store opened by URL can be added to your account**, like
  cells, molecules and images opened by URL.
- **Image settings are kept in the link.** Channels on or off, their colours
  and their lower and upper bounds go into the URL as they are changed, so a
  shared link looks the same.
- **The upload guide covers images and processed folders**, on the site and
  in the README.

### Fixed

- An image written by the `spatialdata` library is placed correctly: its
  scale-then-translation is stored as a "sequence" transform, which was
  ignored, drawing the image at one pixel per unit.
- Load from S3 now says why a URL could not be opened; the message was never
  shown.

### Changed

- A single file in a zarr-folder upload may now be up to 5 GB (was 200 MB):
  a sharded array is one file however large it is.

## [0.9.0] - 2026-10-11

Images join cells and molecules: an image is a dataset you can own, draw
under your cells, and upload in the same folder. SpatialData stores open
without conversion, and you can delete what you uploaded.

### Added

- **SpatialData stores open as they are.** `/spatialdata-viewer` reads a
  SpatialData zarr (v3) store straight from S3 — by dataset id or by the public
  URL of the store — without converting it: cells from its table, expression
  per gene on demand, and its image under the cells at the resolution the zoom
  needs. Molecules and Leiden clusters with DEGs come from sidecars written
  beside the store by two scripts. See `docs/spatialdata/README.md`.
- **A store may hold any of cells, molecules and an image.** Cells give the
  single cell scene with the others layered on it; molecules without cells
  give the single molecule scene; an image alone is shown on its own.
- **Tables written by current anndata are read.** anndata ≥ 0.12 shards its
  arrays and stores strings as nullable by default; both are now read (shards
  by byte range, so the bucket's CORS must allow the `Range` header).
- **Images are datasets.** An OME-Zarr image opened by URL at
  `/image-viewer/from-s3?url=…` can be added to your account like any other
  dataset opened by URL, and then appears under Your datasets. Each channel
  has a lower and an upper display bound. The viewer is not linked from the
  homepage yet.
- **An image under any single cell dataset.** A dataset's owner picks one of
  their images in the overlay dialog — e.g. a stitched DAPI mosaic — and it
  is drawn under the cells, alongside the molecule overlay. An image not in
  the account yet can be added by URL from the same dialog.
- **Cells, molecules and an image from one folder.** A folder uploaded for
  server processing may hold a transcripts file and an OME-Zarr image folder
  beside the cells. Each becomes its own dataset in one project, and the
  link you get opens the cells with the molecules over them and the image
  under them.
- **Delete your datasets.** From a dataset's card menu or its page, an owner
  can permanently delete an upload: its files, its row, and any job still
  processing it. A dataset shown on Explore has to be withdrawn first.
  Deleting molecules or an image unlinks them from the cells that overlaid
  them; deleting cells can take their molecule overlay along.
- **What can I upload?** A button on the homepage opens a guide to every
  accepted format — one tab each, with the expected file or folder structure
  and the rules that trip people up. The same guide replaces the empty
  `/docs` page.

### Fixed

- **Each side of a split view has its own molecule overlay.** With two cell
  datasets side by side, the right panel drew the left panel's molecule
  genes, had no legend, and its controls changed nothing. Each panel now
  reads its own overlay, the right one has its own slot in shared links, and
  the sync toggle decides whether they follow each other.
- **Large molecule CSVs upload for server processing.** On a file of a few
  hundred million rows the "Confirm columns" dialog could open with no
  columns in it, leaving its button disabled and the upload impossible to
  start. Server processing detects the columns itself, so it no longer asks;
  the in-browser dialog falls back to reading just the header.
- **A failed upload can be retried.** The row left behind by a failed or
  interrupted upload kept its fingerprint, so uploading the same file again
  was refused as a duplicate while the duplicate check said it was safe.
  Fingerprints are still computed and stored, but no longer block an upload.

## [0.8.0] - 2026-09-29

Explore ranks what people actually open, every card explains itself, and large
uploads no longer outlive their credentials.

### Added

- **Explore orders the grid by views.** It listed catalog rows in insertion
  order, so nothing surfaced what people open most. View counts now live on
  the catalog row and are kept current by the view endpoint, so the list and
  the API agree; admins keep `sortOrder` in front to pin a row, and the
  featured carousel stays hand-curated.
- **An info button on every Explore card.** Only BIL and project-backed cards
  could reach the detail page; a curated single-entry card went straight to
  the viewer, so its description, provenance and stats had nowhere to surface.
  The ⓘ opens a modal, so search, filters and scroll position survive a quick
  look, with a link through to the full page for the gene list.
- **`demo1`–`demo4.merfisheyes.com`** land on one dataset each, the way
  `spiralia.merfisheyes.com` does: the ACE mouse brain with a saved view, the
  spiralia embryo, and the schier and heart sites.

### Fixed

- **Large chunked uploads finish.** The upload modal signed one presigned URL
  per file with a one-hour expiry and uploaded files one at a time, so a big
  pre-chunked folder could outlive its URLs partway through — and the retries
  reused the expired ones. Files now upload eight at a time under a single
  POST policy that refreshes itself before it expires, and completion is
  recorded in batches instead of one request per file.

## [0.7.0] - 2026-09-17

Every embryo reachable in one click from the filmstrip, and a selection that
follows you between them.

### Added

- **Every embryo has its own tile in the filmstrip**, in developmental order,
  and clicking one opens it. The strip grouped 45 embryos into 11 stage tiles,
  so reaching a dataset it was already showing took two clicks — one to open
  the stage, another to pick from a list inside it. Each run of tiles still
  carries its stage as a heading, highlighted when the open embryo is in it, so
  nothing about where you are in the series was lost.
- **Selections carry across embryos.** Switching used to clear everything.
  Selections now follow, pruned against the embryo you are opening so nothing
  stays selected that it does not have — gene selections survive the whole
  series, while cell and domain selections survive within a developmental stage
  and fall away across one, which is what the labels support.
- **Splitting from the filmstrip turns sync on**, since opening a second panel
  from the strip is a request to compare the same selection on another embryo.

### Fixed

- **The filmstrip no longer leaves a bar at its right edge when scrolled.** The
  shared preview canvas was positioned inside the scrolling element, so it slid
  out of view with the content, uncovering the right edge and drawing every
  preview shifted by the scroll offset.
- **A split panel shows the same colours as the main one.** Syncing rebuilt
  each gene's colour from scratch in the receiving panel, so the same gene
  could appear in two different colours across the split.
- **The "made by" credit sits above the filmstrip** rather than on top of it.

## [0.6.0] - 2026-09-15

Nuclei alongside cells in the labelled-molecule viewer, and every featured
atlas reachable on Explore.

### Added

- **Nuclear surfaces in the labelled-molecule viewer**, for all 45 spiralia
  embryos — unlike the cell meshes, which exist for 31. Nuclei are keyed by the
  same cell labels, so they follow the cell menu exactly as the cell surfaces
  do, and they have their own on/off and opacity controls. Built from the
  segmentation volume by `scripts/spiralia/export_nuclei.py`, decimated to
  about 160 KB per embryo.

### Changed

- **The featured row on Explore is a carousel.** It rendered a 4-up grid and
  hid everything past the fourth card behind a "view all" link, so growing from
  3 featured datasets to 8 left most of them invisible. Arrows page a viewport
  at a time, disable at each end, and hide when the row already fits.
- **Labelled-molecule defaults follow a hand-tuned view** rather than first
  guesses: smaller selected molecules, a fainter cell surface, and nuclei shown
  by default. Nuclei are only on because the cell surface is now faint enough
  not to compete with them.
- **Surface toggles are switches**, and the camera panel's section headings now
  match the weight of the slider labels beside them — they were the dimmest
  text in the panel, where the eye needs an anchor to skim.

### Fixed

- **Admin-curated atlases get their detail page.** The link was gated on a
  dataset being a community submission, so a curated atlas that is
  project-backed in exactly the same way only ever offered an inline dropdown.
- **An external-source button names its destination.** It read "View on BIL"
  for every external link regardless of where it pointed.

## [0.5.1] - 2026-09-10

### Added

- **`spiralia.merfisheyes.com`** lands on one spiralia embryo with a set
  camera. Only the root is redirected, so every other route still resolves on
  that host — which is what lets the viewer's in-place dataset switching keep
  working once you are there.

## [0.5.0] - 2026-09-10

A new dataset type for MERFISH data where every molecule carries labels as
well as coordinates, and a browsable atlas of 45 spiralia embryos built on it.

### Added

- **Labelled single-molecule viewer** (`/lm-viewer`). A third dataset type
  alongside single-cell and single-molecule: every molecule carries a gene, an
  RNA domain and a cell, with three filter menus that intersect (OR within a
  menu, AND across menus). Any of the three can drive colour. Selection and
  sizing are applied on the GPU through lookup textures — one texel per
  category — so toggling a value re-uploads under a kilobyte instead of
  rebuilding multi-million-element attribute arrays.
- **Spiralia embryo atlas.** 45 embryos from the 1-cell stage to 24 cells,
  grouped into one project.
- **Stage rail.** An Allen-atlas style filmstrip along the bottom of the
  viewer, one tile per developmental stage, each a live 3D preview rather than
  a screenshot. All tiles share a single WebGL context drawn with per-tile
  scissor rectangles. Hovering opens a card listing that stage's embryos with
  the selected one previewed beside them; opening another embryo swaps it in
  place with no page reload.
- **Cell segmentation meshes** for the 31 embryos that have them, as a
  translucent or wireframe overlay.
- **Split screen for labelled molecules**, syncing selections and the colouring
  column between the two panels. Incoming values are intersected with the
  target dataset's own vocabulary, so gene selections carry across the whole
  series while cell and domain selections carry within a developmental stage
  and drop across one — which is what the data supports.
- **Quantised coordinates** (`q16`) for labelled-molecule datasets, cutting a
  typical embryo from 34.7 MB to 19.5 MB.
- **Dataset previews.** A `preview/` folder beside each dataset holding ~5,000
  sampled points at roughly 32 KB, enough to render a recognisable thumbnail
  without touching the full dataset.
- **Public project reads** (`/api/projects/[id]/public`), served only when
  every dataset in a project is admin-owned.

### Changed

- **Real byte progress** while a viewer downloads coordinates, so the bar
  tracks the download instead of jumping between fixed checkpoints.

### Fixed

- **Scenes redraw only when something changes.** The render loop drew every
  frame unconditionally, so a stationary camera still redrew every molecule 60
  times a second. Opt-in per viewer, currently used by the labelled-molecule
  viewer; the cell and single-molecule viewers are unchanged.
- **Camera defaults could not be saved** by an admin on an admin-owned
  labelled-molecule dataset — the permission check read a session field that
  does not exist, so it was always false.
- **A split panel no longer overwrites the main panel's dataset identity**,
  which had made "save as defaults" target the wrong dataset once a split was
  open.
- **Chunked datasets revalidate their manifest**, so replacing a dataset's
  files in place no longer serves a stale manifest from cache.

## [0.4.1] - 2026-09-04

Single-molecule loading becomes visible and cancellable, and pre-chunked
single-molecule uploads stop timing out on production.

### Fixed

- **Pre-chunked single-molecule uploads no longer 500 on production.** The
  initiate endpoint created one DB row and one presigned URL per file serially
  inside a single transaction (~33s for a 529-gene dataset — past Vercel's
  function timeout). It now batch-inserts the file rows and presigns outside
  the transaction in parallel batches (~2s).
- **Streamed default genes render again.** When every default gene streamed,
  the camera auto-fit ran against still-empty clouds and produced a broken
  (NaN) camera that never recovered, leaving the viewer permanently blank.
- **WebGL failures are no longer silent.** If the browser can't create a WebGL
  context (GPU blocklist, half-applied browser update, software GL), both
  viewers now show a "3D view unavailable" panel with remediation hints
  instead of a blank canvas.

### Changed

- **The single-molecule scene shows on first data.** The camera fits as soon
  as the first gene (or first streamed batch) has points, so molecules appear
  progressively instead of after every default gene finishes downloading.
- **Gene loads show progress and truly cancel.** Whole-file downloads report
  byte progress in the loading toast (e.g. `Drd1: 12.4 / 38.2 MB`); loading
  toasts are blue, and closing one aborts the download and deselects the gene.
  Deselecting a gene or leaving the view also aborts in-flight downloads.
- **Streaming kicks in at 100k molecules** (was 2M), so most genes stream in
  with visible progress.
- **Gene expression no longer fades low-expression points by default**
  (`EXPRESSION_ALPHA_MIN` 0.3 → 1.0; still adjustable in the advanced panel).

## [0.4.0] - 2026-09-01

Single-molecule overlays become first-class on single-cell datasets, the DEG
panel is rebuilt around a plain comparison of means, and signing in to upload
stops getting in the way.

### Added

- **Single-molecule overlays on single-cell datasets.** Link a molecule dataset
  to a cell dataset and its spots render on top of the cells. The overlay picker
  is searchable and paginated, works for both app-uploaded and S3-registered
  molecule datasets, and the selected molecule genes now persist in the viewer
  link (`ov=`) so a shared URL restores them.
- **Route DEG gene clicks to the overlay.** When a molecule overlay is present,
  a Cell / Molecule toggle beside the Expression control chooses whether clicking
  a gene colours the cells by expression or adds it as a molecule layer.
- **Expression-mode explainer.** An info button by the Expression control shows
  how counts-vs-log-normalized is auto-detected and how it affects the means and
  fold change.

### Changed

- **DEG panel shows mean1 / mean2 / linear fold change** instead of
  log2FC / mean_in / mean_pct — a direct comparison of means, with counts-vs-log
  auto-detected (and overridable) and log means un-logged before the ratio.
  Higher-contrast target / reference and mean columns.

### Fixed

- Signing in no longer blocks uploads: the email field is hidden when signed in
  and the account email is preserved, so "Process & Save" / "Process & Upload"
  enable correctly. Sign-in happens in place from the upload modals.
- Retroactive overlays no longer orphan a duplicate re-upload; the finalize step
  redirects to the existing dataset.
- Large single-cell `.h5ad` files with BigInt values no longer crash the loader,
  and the homepage featured datasets and server-fallback modal behave correctly.

## [0.3.0] - 2026-08-25

Large datasets stop being a wall: whole-transcriptome Xenium runs convert with
their full expression matrices, out-of-memory jobs retry themselves on bigger
machines, and big single-molecule genes stream into the viewer instead of
loading whole.

### Added

- **Xenium `cell_feature_matrix.h5` support.** Current Xenium exports ship
  expression only as the 10x HDF5 matrix, which neither pipeline could read —
  datasets loaded cells with zero genes. The server now reads it natively
  (a 717,576-cell x 27,104-gene run converts in 44 minutes), and the browser
  loads standard panels in full; whole-transcriptome matrices too large for a
  tab fall back to cells + gene list instead of crashing.
- **Automatic memory-tier escalation.** Processing jobs that run out of memory
  are retried on larger instances (16 -> 32 -> 64 GB) without user action, and
  admins can retry failures from the dashboard.
- **Progressive single-molecule streaming.** Gene files are written in
  bit-reversal order and streamed into the scene, so a half-loaded gene shows
  the whole slide densifying instead of one corner.
- **Account & Projects overhaul**: dataset cards, a project picker, optimistic
  toggles, and a shared dataset detail page.
- **Benchmark harness** (`bench/`, `scripts/bench/`): measures browser vs
  server processing across a real-dataset databank, with per-machine limits,
  costs, and a self-contained report page; 64-dataset results included.

### Changed

- The ingestion worker reads `.h5ad` selectively and streams the expression
  matrix: a 3-million-cell dataset that previously needed >64 GB now converts
  in a 16 GB instance (peak 13.3 GB).
- Browser and server pipelines produce byte-identical chunked output,
  enforced by a parity harness.
- The single-molecule gene picker paginates (250 genes per page) —
  thousand-gene panels no longer lag the panel open.

### Fixed

- Ingestion failures report the container's real reason instead of the
  generic task status.
- Community catalog entries resolve thumbnails from the live dataset.
- Unnamed single-molecule files upload correctly.

## [0.2.0] - 2026-08-19

Explore overhaul: the catalog is fast to search, gene search actually works
(and covers uploads), and datasets open identically everywhere.

### Added

- **Multi-gene search** on Explore: comma/space-separated terms are AND-matched
  with fuzzy per-term matching; cards show which genes matched; Enter creates
  one exact chip per term.
- **Gene search over uploaded datasets**: new `Dataset.genes` column filled
  automatically when processing completes (all three upload paths), a gene
  search box on "Your datasets", and gene copy-through on community
  submission. Backfill script for pre-existing rows
  (`scripts/backfill-dataset-genes.ts` — must be run once against production).
- **BIL → Projects organizer** (`scripts/ingest-bil-projects.ts`): groups the
  auto-registered BIL datasets into properly titled Projects and renames the
  "combined_output"-style rows (must be run once against production).

### Changed

- **Explore API is card-slim**: list payloads dropped from ~700 KB to
  ~17–41 KB (gene arrays never leave the database; featured/filters fetched
  once, not per keystroke). Search inputs are debounced with stale-response
  cancellation.
- **Dataset cards**: no more clipped titles/descriptions (fixed flexbox
  slicing), taller layout with investigator · age · publication-year byline,
  tooltips for full text, gradient fallback for broken thumbnails.

### Fixed

- **Split screen loads datasets like the full viewer**: one shared
  open-dataset pipeline (reset → owner config → URL-state overlay) for all
  viewer pages and both split panels — per-sample alignment, rotation, and
  saved colors now apply in the right panel, stores reset between datasets,
  and the loading screen clears only after coordinates are aligned (no more
  plot-then-jump). Same dataset in both panels renders identically.
- In-viewer catalog modal fetched 50 items under a "Showing 1–20" counter;
  now fetches exactly one page.

## [0.1.0] - 2026-08-18

First tracked release — a baseline snapshot of the production platform. Earlier
history is in the git log; changes from here on are recorded per release.

### Added

- **Single-cell viewer** (H5AD / Xenium / MERSCOPE): gene, celltype, and numerical
  coloring; combined gene + celltype mode; interactive legends and gene/numerical
  scalebar; a floating quantification plot panel (boxplots, histograms, celltype
  barplots) with secondary "group by", Top-N / axis caps, and CSV export.
- **Single-molecule viewer**: parquet/CSV, one point cloud per gene, S3 lazy
  loading, 2D/3D toggle, automatic control-probe / unassigned filtering.
- **Two ingestion paths**: in-browser (web workers) and **server-side** (AWS Batch
  worker) with email delivery. Server single-molecule uploads include a
  column-confirm/remap step; unassigned cell-ids are detected across MERSCOPE,
  Xenium, and CosMx conventions.
- **Combined single-cell + single-molecule upload**: a cells folder containing a
  transcripts file uploads both, auto-creates a project, and overlays molecules on
  cells.
- **Accounts** (Google sign-in), **Your datasets**, **Projects**, and an
  admin-reviewed **Community** catalog on Explore.
- **Split-screen** comparison of two datasets with synced camera and selection.
- **Admin processing dashboard** with failure classification and owner-notified
  failure emails.
- **Python preprocessing** (`process_spatial_data.py`, `process_single_molecule.py`)
  and BIL HPC / SLURM pipelines for very large datasets.

[Unreleased]: https://github.com/kresnajenie/merfisheyes/compare/v0.20.1...HEAD
[0.20.1]: https://github.com/kresnajenie/merfisheyes/compare/v0.20.0...v0.20.1
[0.20.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.19.0...v0.20.0
[0.19.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.18.1...v0.19.0
[0.18.1]: https://github.com/kresnajenie/merfisheyes/compare/v0.18.0...v0.18.1
[0.18.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.17.2...v0.18.0
[0.17.2]: https://github.com/kresnajenie/merfisheyes/compare/v0.17.0...v0.17.2
[0.17.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.16.0...v0.17.0
[0.16.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.15.1...v0.16.0
[0.15.1]: https://github.com/kresnajenie/merfisheyes/compare/v0.15.0...v0.15.1
[0.15.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.14.0...v0.15.0
[0.14.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.13.0...v0.14.0
[0.13.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.12.0...v0.13.0
[0.12.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.11.0...v0.12.0
[0.11.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.10.0...v0.11.0
[0.10.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.5.1...v0.6.0
[0.5.1]: https://github.com/kresnajenie/merfisheyes/compare/v0.5.0...v0.5.1
[0.5.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.4.1...v0.5.0
[0.4.1]: https://github.com/kresnajenie/merfisheyes/compare/v0.4.0...v0.4.1
[0.4.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/kresnajenie/merfisheyes/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/kresnajenie/merfisheyes/releases/tag/v0.1.0

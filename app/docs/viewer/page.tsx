import type { Metadata } from "next";

import {
  Callout,
  CompareTable,
  DocHeader,
  DocLink,
  DocSection,
  Prose,
} from "@/components/docs/doc-ui";

export const metadata: Metadata = {
  title: "Using the viewer — MERFISHEYES Docs",
  description:
    "Colouring by gene or cell type, plots, molecule and image overlays, split screen, and links that keep your view.",
};

/**
 * The controls in the screenshot below, numbered where they sit. Positions
 * are pixels of the 1440 × 900 capture, measured from the page itself.
 */
const CONTROLS: { x: number; y: number; name: string; what: string }[] = [
  {
    x: 72,
    y: 68,
    name: "Image",
    what: "Show or hide the image, and for each channel whether it is on, its colour, and its lower and upper bound.",
  },
  {
    x: 72,
    y: 112,
    name: "Celltype",
    what: "Colour by a cell type, cluster or any other column; tick types to highlight them.",
  },
  {
    x: 72,
    y: 176,
    name: "Gene",
    what: "Colour the cells by one gene's expression. With molecules shown, it also picks molecule genes.",
  },
  {
    x: 72,
    y: 240,
    name: "DEG",
    what: "The genes that set one cell type apart from the rest, or from another type.",
  },
  {
    x: 72,
    y: 304,
    name: "Plot",
    what: "Boxplots, histograms and cell counts in a panel you can move and resize.",
  },
  {
    x: 72,
    y: 368,
    name: "Split screen",
    what: "Open a second dataset beside this one.",
  },
  { x: 30, y: 440, name: "Point size", what: "How big the dots are drawn." },
  {
    x: 103,
    y: 433,
    name: "Cells / molecules",
    what: "Whether the size slider and the gene picker act on the cells or the molecules. Shown when molecules are overlaid.",
  },
  {
    x: 72,
    y: 600,
    name: "SC · SM",
    what: "Show or hide the cells (SC) and the molecules (SM).",
  },
  {
    x: 1176,
    y: 72,
    name: "Camera controls",
    what: "2D or 3D, rotation, flips, reset the view, and a screenshot or thumbnail.",
  },
  {
    x: 1240,
    y: 72,
    name: "Hide UI",
    what: "Hide every control for a clean screenshot. Press H to toggle.",
  },
  {
    x: 1304,
    y: 72,
    name: "Advanced settings",
    what: "Further display options, among them a white background for figures.",
  },
  {
    x: 1368,
    y: 72,
    name: "Copy link to this view",
    what: "A link that opens exactly what you see, image settings included.",
  },
  {
    x: 1268,
    y: 124,
    name: "Selected genes",
    what: "The molecule genes on screen. The eye hides one (⌘-click shows only it), × removes it, Clear All removes all.",
  },
  {
    x: 111,
    y: 806,
    name: "Scale bar",
    what: "The length shown, in the data's units.",
  },
];

/** The viewer as it looks, with its controls numbered. */
function ViewerMap() {
  return (
    <figure className="flex flex-col gap-4">
      <div className="relative w-full overflow-hidden rounded-xl border border-default-200">
        {/* eslint-disable-next-line @next/next/no-img-element */}
        <img
          alt="The SpatialData viewer zoomed into a skin section: the four-channel fluorescence stain underneath, cells coloured by cluster, and the molecules of DRD1, TH and A2ML1 on top"
          className="block h-auto w-full"
          height={900}
          src="/docs/viewer-overview.webp"
          width={1440}
        />
        {CONTROLS.map((c, i) => (
          <span
            key={c.name}
            aria-hidden
            className="absolute flex h-3.5 w-3.5 -translate-x-1/2 -translate-y-1/2 items-center justify-center rounded-full bg-primary text-[8px] font-bold text-white shadow ring-1 ring-black sm:h-6 sm:w-6 sm:text-xs sm:ring-2"
            style={{
              left: `${(c.x / 1440) * 100}%`,
              top: `${(c.y / 900) * 100}%`,
            }}
          >
            {i + 1}
          </span>
        ))}
      </div>
      <ol className="grid gap-x-6 gap-y-2 text-sm sm:grid-cols-2">
        {CONTROLS.map((c, i) => (
          <li key={c.name} className="flex gap-2">
            <span className="flex h-5 w-5 shrink-0 items-center justify-center rounded-full bg-primary text-[10px] font-bold text-white">
              {i + 1}
            </span>
            <span>
              <b>{c.name}</b>{" "}
              <span className="text-default-500">— {c.what}</span>
            </span>
          </li>
        ))}
      </ol>
      <figcaption className="text-xs text-default-500">
        A skin section (112,551 cells, a SpatialData store) at 50 µm scale: its
        four-channel image underneath, the cells, and three molecule genes on
        top.{" "}
        <a
          className="text-primary hover:underline"
          href="https://www.merfisheyes.com/spatialdata-viewer/from-s3?url=https%3A%2F%2Fmerfisheyes-bil.s3.us-west-2.amazonaws.com%2Fspatialdata%2Fskin_adapt_v2&img=eyJjIjpbWzEsIiMzZDdkZmYiLDAsMzA4M10sWzEsIiMwMGUwNjAiLDAsNTY4M10sWzEsIiNmZjQwZDAiLDAsMjMyNV0sWzEsIiNmZmQwMDAiLDAsOTUwNV1dfQ&ov=eyJnZW5lcyI6W1siRFJEMSIsIiMwMEZGRkYiLDEsdHJ1ZV0sWyJUSCIsIiNGRjAwRkYiLDEsdHJ1ZV0sWyJBMk1MMSIsIiNGRkZGMDAiLDEsdHJ1ZV1dfQ"
          rel="noreferrer"
          target="_blank"
        >
          Open this dataset
        </a>
        .
      </figcaption>
    </figure>
  );
}

export default function ViewerPage() {
  return (
    <>
      <DocHeader
        heading="Using the viewer"
        lead="Cells, molecules and an image in one 3D scene. Everything you change — the gene, the cell types, the image settings — is kept in the page's link."
      />

      <DocSection heading="Finding your way around" id="layout">
        <ViewerMap />
        <CompareTable
          headers={["How"]}
          labelHeader="To…"
          rows={[
            ["Rotate", "Left-drag"],
            ["Pan", "Right- or middle-drag"],
            ["Zoom", "Mouse wheel"],
            [
              "Read a cell",
              "Hover it: its cell type (and expression, when a gene is selected)",
            ],
            ["Select a cell type", "Double-click one of its cells"],
            ["Hide the controls for a screenshot", "Press H"],
            [
              "Show or hide a layer",
              "Press C for cells, M for molecules, I for the image, P for cell polygons",
            ],
            ["See every shortcut", "Press ?"],
            [
              "Copy or save a region of an exact size",
              "Export box at the top right (or B), in the 2D view: drag the grip in its bar to move it, drag an edge or corner to resize it (Shift keeps its proportions) or type its size in mm. It stays on the tissue as you pan and zoom, and the scene inside it is used as usual. Copy (⌘/Ctrl C) or Save (⌘/Ctrl S) gives a PNG with a scale bar; F fits the box to the view",
            ],
            [
              "See cell shapes from further out",
              "Advanced settings → Shapes shown up to (mm across): the widest view that still draws the cell polygons, 2 mm unless changed",
            ],
            [
              "Recolour several cell types or genes at once",
              "Shift- or ⌘-click their chips in the legend, then pick one colour, Spread or Shuffle",
            ],
            [
              "Set a colour by its hex code",
              "Click a chip in the legend and type or paste the hex (#rrggbb) into the field under the picker; copy it from there too",
            ],
            [
              "Copy or paste a whole set of colours",
              "Colours { } in the legend shows them as JSON to copy; paste a mapping of names to hex colours (JSON or a Python dict) and Apply",
            ],
          ]}
        />
      </DocSection>

      <DocSection heading="Single cell viewer" id="single-cell">
        <Prose>
          <ul className="flex list-disc flex-col gap-2 pl-5">
            <li>
              <b>Colour by gene</b> — a blue-white-red gradient, scaled to the
              95th percentile. Drag the numbers on the scale bar to change its
              range, and switch it between <b>Raw</b> and <b>Log</b> (see{" "}
              <DocLink href="/docs/expression#raw-log">
                raw counts or log values
              </DocLink>
              ).
            </li>
            <li>
              <b>Colour by a column</b> — cell types, clusters or any metadata.
              Columns with up to 100 values get one colour each and can be
              filtered; columns with more are shown as a gradient.
            </li>
            <li>
              <b>A selection across columns</b> — switch on{" "}
              <b>Keep selection</b> in the Celltype panel, and what you tick in
              one column stays when you open another, so you can select
              microglia and a region together. <b>All</b> (the default) shows
              only the cells in both, <b>Any</b> the cells in either. The cells
              are filled in the open column&apos;s colours with a border in the
              other&apos;s.
            </li>
            <li>
              <b>A continuous column with cell types</b> — under{" "}
              <b>Colour by</b> in the Celltype panel, pick a continuous column
              (a score, a pseudotime). The cells take its gradient while the
              cell type column stays open: tick types to see it on those cells
              only, as with a gene. A gene, when one is selected, is shown
              instead.
            </li>
            <li>
              <b>Both at once</b> — select a gene and some cell types to see the
              gene only in those cells; the rest are greyed out.
            </li>
            <li>
              <b>DEG</b> — the genes that set one cell type apart from the rest,
              or from another cell type, ranked by fold change. See{" "}
              <DocLink href="/docs/expression#deg">
                how DEGs are calculated
              </DocLink>
              .
            </li>
            <li>
              <b>Plot panel</b> — boxplots and histograms of a gene per cell
              type, cell counts per type, and histograms of numeric columns.
              Group by a second column (e.g. treatment within each cell type),
              cap the axes, and download the numbers as CSV.
            </li>
          </ul>
        </Prose>
      </DocSection>

      <DocSection heading="Single molecule viewer" id="single-molecule">
        <Prose>
          <ul className="flex list-disc flex-col gap-2 pl-5">
            <li>A few genes are shown when it opens.</li>
            <li>
              <b>Select genes</b> by searching and ticking them; each gene is
              its own colour, loaded when you pick it.
            </li>
            <li>
              <b>2D / 3D</b> — a top-down view, or full rotation.
            </li>
            <li>
              <b>Point size</b> for all genes, and for each gene on its own.
            </li>
          </ul>
        </Prose>
      </DocSection>

      <DocSection
        heading="Molecules and an image over your cells"
        id="overlays"
      >
        <Prose>
          <p>
            A single cell dataset can carry its molecules and an image. They are
            linked when you upload them together, and an owner can link them
            later with the <b>Overlays</b> button: pick one of your molecule
            datasets and one of your images. The same dialog takes the link of a
            public SpatialData store to draw its <b>cell outlines</b> with your
            cells when you zoom in; each outline goes to the cell whose centre
            lies in it.
          </p>
          <p>
            The <b>Image</b> button shows or hides the image and sets, for each
            channel, whether it is on, its colour, and its display range: values
            at or below the lower bound draw black, at or above the upper bound
            full colour. A store with more than one image (an H&amp;E photograph
            beside a fluorescence stain) lists them there to choose from, and a
            photograph has a <b>Greyscale</b> box, so its colours do not compete
            with the gene&apos;s. <b>On top</b> draws a second image over the
            first, seen through at the opacity you set, so the H&amp;E and the
            stain can be looked at together.
          </p>
        </Prose>
        <Callout>
          An image can be placed only under cells that kept their original
          coordinates (usually microns).
        </Callout>
      </DocSection>

      <DocSection heading="Two datasets side by side" id="split">
        <Prose>
          <p>
            <b>Split screen</b> opens a second dataset next to the first —
            single cell or single molecule, in any combination. Switch on{" "}
            <b>sync</b> (the button on the divider) and what you choose and how
            it is drawn follow from one panel to the other: the gene, column and
            cell types, dot size, opacity and colour scale of the cells; the
            molecule genes and their colours, sizes and shapes; the cell
            outlines; and the image&apos;s channels, colours and bounds. Each
            panel keeps its own camera.
          </p>
        </Prose>
      </DocSection>

      <DocSection heading="Links keep your view" id="links">
        <Prose>
          <p>
            The page&apos;s address follows what you do: the selected gene,
            column and cell types, the molecule genes, the image&apos;s
            channels, colours and bounds, and — once you pan, zoom or rotate —
            where the camera is. <b>Copy link to this view</b> (top right) and
            anyone opening it sees the same thing, from the same spot.
          </p>
        </Prose>
      </DocSection>
    </>
  );
}

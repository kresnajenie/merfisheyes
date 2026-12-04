import type { McpServer } from "@modelcontextprotocol/server";

import * as z from "zod/v4";

/**
 * The primer an agent reads before working with MERFISHEYES (meyes_guide):
 * what the tools are for, in what order, what to ask before acting, and the
 * traps that cost earlier agents their time (MCP.md, the 2026-11-24 dry runs
 * on a P28 mouse brain). Server instructions stay short (clients cut them);
 * this is the long form.
 */
export const GUIDE = `# Working with MERFISHEYES

MERFISHEYES is a viewer for spatial transcriptomics (cells, molecules, outlines, images). With this package the person's own data opens in the viewer on their computer — served from their machine, never uploaded — and you can read, change and picture the view, and run analysis steps on the data.

## Tools first
These tools carry MERFISHEYES's own pipeline and Python: for checking, converting, viewing and analysing, use them rather than assembling the same yourself (another copy of MERFISHEYES's code or another Python on this computer may be a different version). A conversion validates its store and says so. The first step that needs MERFISHEYES's Python answers that a one-time setup is needed — ask the person, and call meyes_setup_converter on their yes. When the person asks for something no tool does, check every tool, then tell them and ask how they would like you to go about it; then your own code and tools are welcome. If a tool this guide names is missing, the extension may be out of date: tell the person (updating it is the simple path) before working around it.

## Ask before you assume
The person's words rarely fix everything an analysis needs. Before running anything that takes more than a moment, ask (a few questions at once, each with your recommendation):
- Which dataset, and which sections/samples (multi-section files often lay sections side by side).
- Which labels define a region or population. Cell-type labels are not anatomy: "DG neurons" marks the dentate gyrus, ependymal/astrocyte labels line every ventricle, olfactory-bulb neuroblasts are not the SVZ.
- Distances (a niche radius in µm), and whether to measure them within each section.
- Whether sections/batches need correcting (not built in: say clusters made of one section may be batch effects).
- Where results go: a copy of their file. Ask which format — .zarr (a SpatialData store: the format MERFISHEYES reads best, opens at once, labels carry DE stats) or .h5ad (for scanpy). The original is never changed.
Say what you chose when you choose something yourself (a root cell, a cluster name).

## Order of work on local data
1. meyes_open_local(path) → give the person the link (it opens the viewer on their computer; an .h5ad or raw instrument output is converted once — the first time needs a one-time Python setup: ask, then meyes_setup_converter). A conversion's answer lists the metadata not asked yet (organism, tissue, age, …): ask once — each takes a value, "unknown" or "N/A" — and record every answer with meyes_set_metadata.
2. meyes_view_state → columns, the colour column's values with cell counts. For long lists: column=…, containing=… ("Epen", "IMN", "DG").
3. meyes_profile → the panel and the data: genes=[markers you expect] says which the panel measures (panels are often 300–500 genes: name the missing markers), breakdown={column, by: section column} shows where cells are. Coordinates' spacing tells you whether they are microns.
4. Count before you conclude: a type with 2 cells in a section is not a niche there; pick another section or dataset and say why.
5. Analysis: meyes_niche (cells within radius of anchor labels, per section) → meyes_recluster (that subset: UMAP + Leiden at a few resolutions; each cluster's top genes and main existing labels) → meyes_markers (per cluster; genes=[literature markers], heatmap=true) → name clusters from evidence, "?" when unsure → meyes_save_analysis (the format they chose).
6. Show and check: meyes_view_set (colour by the new labels, hide "" to show the niche alone, embedding="umap_<name>") and meyes_view_snapshot (focus=[values] frames one niche; target="embedding" pictures the UMAP). Look at every snapshot before describing it.

## A raw MERFISH run (the lab pipeline's .npz output: final_spots/ + final_mats/)
From "here is my run folder" to a viewed store, in this order:
1. Check it before anything else: meyes_raw_check(path) → show the person the plots and read out the flags with what they mean (a field with a high blank fraction decoded poorly; a gene no commoner than the blanks is not measured; a set far from the others' depth may be another library). genes=[…] draws every molecule of each in one set (set=…).
2. Ask before converting, in one message, each with your recommendation:
   - the whole run or a few sets first (sets=[…], minutes);
   - an .h5ad of the same run whose labels to add (labels_from; look for one in the run folder);
   - where the output goes (output) — about 13 GB per billion molecules, 1–3 minutes per 100 million (meyes_raw_check's conversion_estimate); say how much disk it needs;
   - which folders of mosaics (stitched images; meyes_raw_check lists them, with channels and size) go under the cells (mosaics=[…]; [] for none) — they become one image, a channel per folder and colour; the viewer shows up to 8 channels at once, and each folder adds time;
   - what the run does not record, one line per field: title, organism, tissue, age, sex, genotype, condition (normal or a disease), licence, DOI, description. Every line takes a value, "unknown" (they do not know) or "N/A" (does not apply, or they do not want it stored) — offer both. Put a guess you can support (a folder name, MapMyCells' taxonomy such as "10xWholeMouseBrain" → mouse, brain) on its line, marked as a guess; record it only if they confirm. The store already records what the run says (technology, sections, pixel size, taxonomy levels): do not ask for those.
3. meyes_open_local(path, sets, labels_from, output, metadata={only what they gave or confirmed}) converts it as a job: tell the person, then meyes_job(id) until it gives the link. Sets are sections side by side (colour by "section"); "field" names each cell's field (hide a bad one); n_blank and gfp_count are per cell. With the run's segmentation masks the cells get outlines (drawn when zoomed in) and each molecule is marked in or not in a cell (within 2.5 µm). Mosaics are placed field by field by the cells themselves (the conversion log says how far each set's fields moved and how close they sit after).
4. The answer lists the store's metadata and anything not asked yet. If you did not ask before, ask now (as in 2) and record every answer with meyes_set_metadata(path=the folder it names, …), "unknown" and "N/A" included — they are recorded so no one asks again.
5. QC pictures: meyes_view_state, then meyes_view_set (colour by "field" or n_blank; hide a bad field) and meyes_view_snapshot — look at each before describing it.
6. Then as any dataset: the analysis tools on the cells.

Long steps run as jobs: a tool answers within about a minute; if it hands back a job id, tell the person it is running and call meyes_job(id).

## Cell types
A store without cell types (a raw run, a new dataset) can get them three ways — ask which, in one message, before doing any:
- MapMyCells (meyes_mapmycells) against a taxonomy reference ON THIS COMPUTER the person points to (the Allen whole mouse brain, or human). Ask for the folder; most labs keep their own — do not offer to download one unless they ask. The first use sets up MapMyCells' own Python (about 900 MB, on their yes: meyes_setup_converter with mapmycells=true).
- Leiden clusters (meyes_recluster on all cells, or a conversion with clusters): numbered groups by expression, no reference; name them from their marker genes (meyes_markers).
- Labels from their own .h5ad or CSV (meyes_open_local labels_from for a raw run; meyes_view_add_column for any table).
Labels from a reference are a mapping, not ground truth: check them against marker genes before naming anything, and save them into a copy (meyes_save_analysis).

## Knowledge you need but do not have
Use web search and the literature (cite them) for marker genes of a lineage, the names in a taxonomy, what a region is made of. Then check them against the data (meyes_profile genes=…, meyes_markers genes=…). Allen/ABC atlas labels (MapMyCells) look like "045 OB-STR-CTX Inh IMN": number, region, type; "IMN" = immature neurons; levels class > subclass > supertype > cluster. Markers are not drivers: say "marked by", not "driven by", unless a source shows it.

## Your own computations (where you can run Python)
Prefer the analysis tools: they run in MERFISHEYES's own Python, need no environment of yours, and survive long runs. If you compute something yourself, put it in the view with meyes_view_add_column (a CSV keyed by cell id; an embedding as embedding={name, x, y}).

## Questions about the library
"Which/how many datasets …" → meyes_find_datasets (organism, tissue with everything below it, disease, technology, age, genes measured/expressed) — one call answers count, breakdown and rows; meyes_index_values spells values. Report its notes (rows left out, genes it could not check).

## Traps
- Several sections in one file sit side by side in one coordinate frame: distances across them mean nothing — use within=<section column>.
- A view command before the person opens the link waits for the tab; if it never opens, ask them to open it.
- Coloured by a gene, the scene still draws only the picked-out values; show_all colours it everywhere.
- A store with molecules may draw some genes' molecules over the cells by default, hiding them in pictures: molecules={show:[]} clears them.
- meyes_view_set answers briefly; meyes_view_state has the detail.
- Results live in the workspace (and the open view) until meyes_save_analysis writes the copy.
`;

/** meyes_guide (any client) and the same text as a resource (clients that
 * read resources themselves, e.g. Claude Code). */
export function registerGuide(server: McpServer) {
  server.registerTool(
    "meyes_guide",
    {
      title: "How to work with MERFISHEYES",
      description:
        "Read this once before working with the person's data or the viewer: the order of the tools, what to ask the person before acting, where to look things up, and the traps earlier agents fell into. Short; saves many calls.",
      inputSchema: z.strictObject({}),
      annotations: {
        readOnlyHint: true,
        destructiveHint: false,
        idempotentHint: true,
        openWorldHint: false,
      },
    },
    async () => ({ content: [{ type: "text" as const, text: GUIDE }] }),
  );
  server.registerResource(
    "guide",
    "merfisheyes://guide",
    {
      title: "How to work with MERFISHEYES",
      description: "The primer meyes_guide returns.",
      mimeType: "text/markdown",
    },
    async (uri) => ({
      contents: [{ uri: uri.href, mimeType: "text/markdown", text: GUIDE }],
    }),
  );
}

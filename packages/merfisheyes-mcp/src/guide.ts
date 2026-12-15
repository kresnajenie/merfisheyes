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
1. meyes_open_local(path) → give the person the link (it opens the viewer on their computer). Nothing is converted unless the person asks: a store or MERFISHEYES folder opens as it is, and an .h5ad, a Xenium export, a MERSCOPE region or a molecule table is previewed as it is — read by the browser as a file dropped on the site, the quick sanity check before committing to a conversion. The view tools work on a preview; the analysis tools (meyes_profile, meyes_niche, meyes_recluster, meyes_markers, meyes_mapmycells, meyes_save_analysis) and meyes_set_metadata need a converted store. Offer to convert when the person wants those, or molecules streamed by view, images, cell outlines or a dataset to save; Visium and raw MERFISH runs need it to be shown at all (a raw run: meyes_raw_check first). Only on their yes: meyes_open_local(path, convert=true) — the first time needs a one-time Python setup: ask, then meyes_setup_converter. A conversion's answer lists the metadata not asked yet (organism, tissue, age, …): ask once — each takes a value, "unknown" or "N/A" — and record every answer with meyes_set_metadata.
2. meyes_view_state → columns, the colour column's values with cell counts. For long lists: column=…, containing=… ("Epen", "IMN", "DG").
3. meyes_profile (a converted store) → the panel and the data: genes=[markers you expect] says which the panel measures (panels are often 300–500 genes: name the missing markers), breakdown={column, by: section column} shows where cells are. Coordinates' spacing tells you whether they are microns.
4. Count before you conclude: a type with 2 cells in a section is not a niche there; pick another section or dataset and say why.
5. Analysis: meyes_niche (cells within radius of anchor labels, per section) → meyes_recluster (that subset: UMAP + Leiden at a few resolutions; each cluster's top genes and main existing labels) → meyes_markers (per cluster; genes=[literature markers], heatmap=true) → name clusters from evidence, "?" when unsure → meyes_save_analysis (the format they chose).
6. Show and check: meyes_view_set (colour by the new labels, hide "" to show the niche alone, embedding="umap_<name>") and meyes_view_snapshot (focus=[values] frames one niche; target="embedding" pictures the UMAP). Look at every snapshot before describing it.

## Any raw run: everything it holds, from every place it is kept
A conversion uses everything the run holds — molecules, cells, outlines, images — unless the person says to leave something out (then pass it: mosaics=[], masks="none"). A run is often spread over several shares (/media/A/<run>, /media/B/<run>, …: spots on one, mosaics on others): the check finds the same folder on the shares beside the one given and lists every location; read them out. Pass also=[…] only for a folder of the run it did not list (another name, another mount). A storage listing the person pastes (shares and sizes) tells you where the run is: give path=one of its folders, and also= those the check did not find.
Molecules in 3-D: suggest keep_z=true for every raw run (each molecule keeps its depth in its section; the viewer's 3D shows it). Cells, outlines and images stay flat, and sets are not stacked into one volume (they lie side by side). Flat only if the person asks.
A store converted without images, of a run with mosaics: meyes_raw_check(path=the store's folder) offers them; meyes_open_local(path=the run, output=the store's folder, add_images=true[, mosaics=[…]]) places them into it as a job — nothing else is rewritten, so it is far shorter than a new conversion (still up to hours for a large run: say the check's range). It needs the conversion's work folder (<name>.work beside the store; final spots: where each cell is): never delete it while images may still be wanted.

## A raw MERFISH run, stitched by the lab pipeline (final_spots/ + final_mats/)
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

## A raw run saved field by field (the scope's own output: image/ + analysis/, one .xml and one decoded .npz per field)
People point at the folder they work in — the run, its decode folder, a set's folder: meyes_raw_check(path) finds the run above it. Nothing in the run is changed. The output folder holds the dataset (the store, mapping.json, stats.json), a raw run's work folder in sight beside the store (<name>.work: the run rebuilt per set, so converting again does not read the run again; not part of the dataset — opening or uploading the folder skips it; the person deletes it when done reprocessing), and one hidden .merfisheyes/ folder of bookkeeping (the job's log, what it was converted from, the store while it is written, the analysis); nothing is written beside it.
1. meyes_raw_check(path) → show the scores and cells plots; read out the flags (a set not fully decoded; a set with no decoded fields; not enough memory or disk) and say how the fields were placed (orientation and camera angle found from the overlaps, confirmed against the scope's flip flags).
2. Ask in one message, each with your recommendation — its answer lists the questions with this run's numbers: which sets (all, or two first; an incomplete set as it is or left out); a set decoded twice: which folder is final (suggested: not marked old); the score cutoff (the table of candidates kept against blank codewords kept; suggested: the loosest with ≤ 5 % blanks); the cell cutoff (only when a population of fragments shows; else none); cell types (Leiden clusters, recommended; MapMyCells too: ask where their reference is, and if they have none offer meyes_get_reference with its size; both can be asked); images (DAPI from the raw stacks by default); the output folder (say the hours, disk and memory the check estimated, against what is free); the metadata lines.
3. meyes_open_local(path=the run, output, sets, score, decoded={set: folder}, masks, min_molecules, cluster, mapmycells, raw_images, metadata) converts it. It runs apart from you: closing the app or this session does not stop it. Every question is asked before it starts: once started it never stops to ask. A field whose decoded file cannot be read is skipped (a hole one field wide); a set whose fields cannot be placed, or that holds no molecules, is left out; the rest go on. strict=true stops at the first such problem instead — only if the person wants that.
4. Follow it (next section) and report each set as it finishes; at the end, the link, what was flagged, and every set left out and field skipped with the reason. Never work around a problem by linking, copying, moving or renaming folders: the same call again, into the same output, tries only the sets left out (the rest are reused), and a set whose skipped fields were decoded again is rebuilt. To change answers mid-way, stop the job and convert again into the same output: sets built with other answers are rebuilt, the others reused.

## A decoder's final spots, field by field (one .npz per field, decode group and set, molecules already placed in µm)
Some labs' decoders finish the job themselves: each file holds a field's molecules placed, scored, de-duplicated across overlaps and assigned to cells (a large panel decoded in groups — one file per group). A run often holds several versions of them (re-runs with another segmentation or cutoff), each its own folder; they are different molecules.
1. meyes_raw_check(path=the run or a version's folder) → read out the flags; it lists every version with its files, sets, date and the molecules of the same file in each.
2. Ask in one message, each with your recommendation: which version (never guess — the person who decoded the run knows which is final; a version with few files is likely a test); which sets (all, or two first: the estimate gives hours, disk and memory — these runs are large, billions of molecules: say so on a shared computer); the score (suggested: keep the decoder's own cutoff; a stricter one only if they ask — nothing below the decoder's is in the files); cell types (Leiden, MapMyCells); the output folder; the metadata lines; which rounds of mosaics go under the cells (the check lists them across the run's locations — another decoder's mosaics, <round>__set<K>_col<c>.tiff, are read too; default all, mosaics=[] for none). Cell outlines come from the run's own segmentation when the check finds the one the molecules were counted in (it says which; masks="none" leaves them out); when two fit (nuclei and whole cells), its questions ask which (masks=<name>). A run of several sets: ask what the sets are to each other (serial sections of one sample, or separate samples) unless the run says — it goes in the description.
3. meyes_open_local(path=the run, final_spots=the version, output, sets, score only if asked, mosaics, also only if needed, min_molecules, cluster, mapmycells, metadata) converts it as a job, like a field-by-field run (it never stops to ask; a file that cannot be read leaves its field without that group, said at the end). Cells are named set<K>--<cell_id>, placed at the mean of their molecules.

## "Process the remaining sets"
A store converted from a raw run records the run, its sets and every answer. meyes_raw_check(path=the store or its folder) says which sets it holds, which remain, the answers it was made with and only the new questions (e.g. a remaining set decoded twice). Ask once — the same answers for the rest? — then call meyes_open_local with output=the store's folder and every set: the store is rebuilt holding all of them, the sets built before are reused from its work folder, MapMyCells runs again if it ran before. The old store stays until the new one validates.

## Long jobs
Conversions, checks and analysis steps run apart from MERFISHEYES's server and from this conversation: a tool answers within about a minute; if it hands back a job id, tell the person it is running (and roughly how long: the check estimates a conversion), then follow it with meyes_job(id) — it reports the last lines (a field-by-field conversion logs each set's fields as it goes). If you can wait in the background (Claude Code), do so and post a short checkpoint as each set finishes; otherwise check when the person asks. A job started in another session is still there: meyes_job without an id lists the jobs on this computer, and meyes_job(id) picks one up — finishing a conversion that ended while no one watched, or resuming one a restart stopped. meyes_job(id, stop=true) stops one (what it wrote is kept; asking again resumes). Run long conversions on the computer the data is on (a lab server, over SSH with Claude Code), not a laptop reading it over the network.
Times: say every estimate as the range the tools give, and plan by its high end — be vague rather than promise a time the run then overshoots (an images step said 20 min took 60). A field-by-field conversion measures itself: after each set its "Progress" says how many sets are done and the time left (from this machine's own speed so far) — pass that on rather than the check's first guess. A job that ran over two minutes notifies the person when it ends: a desktop notification where there is a desktop, and a post to MERFISHEYES_NOTIFY when that is set (a Slack, Discord or ntfy.sh address; on a lab server with no desktop, offer it). When a conversion finishes it says how large its kept work files are: ask whether the person is done with the run (then meyes_job tidy=<the store> deletes them) or still reprocessing it — keeping them lets later sets, and sets left out, build only themselves.
A run's first listing on a network share takes 10–40 minutes (the check says so as it starts, and reports progress): tell the person before they wait. A run converted before on this computer is remembered: checking it again suggests the answers given then.

## Cell types
A store without cell types (a raw run, a new dataset) can get them three ways — ask which, in one message, before doing any:
- MapMyCells (meyes_mapmycells) against a taxonomy reference ON THIS COMPUTER the person points to (the Allen whole mouse brain, or human). Ask where their reference files are first; most labs keep their own. If they have none, offer the Allen Institute's own (meyes_get_reference: mouse about 1.4 GB, human about 8.7 GB): say the size, ask where it should go, and download only on their yes. The first use sets up MapMyCells' own Python (about 900 MB, on their yes: meyes_setup_converter with mapmycells=true).
- Leiden clusters (meyes_recluster on all cells, or a conversion with clusters): numbered groups by expression, no reference; name them from their marker genes (meyes_markers).
- Labels from their own .h5ad or CSV (meyes_open_local labels_from for a raw run; meyes_view_add_column for any table).
Labels from a reference are a mapping, not ground truth: check them against marker genes before naming anything. MapMyCells writes them into the store itself when it is the person's own (one MERFISHEYES converted on this computer), so they last; anyone else's store is left alone — save the labels into a copy (meyes_save_analysis).

## Files
Write into the person's folders only what they asked for, where they said: a figure, a CSV, a copy. Leave save_to out otherwise — the tools keep their own files in the output's .merfisheyes/ folder or MERFISHEYES's cache, and show you the picture. MapMyCells takes the folder that holds the reference files as it is (with or without a mouse/ or human/ folder inside): no links or copies.

## Knowledge you need but do not have
Use web search and the literature (cite them) for marker genes of a lineage, the names in a taxonomy, what a region is made of. Then check them against the data (meyes_profile genes=…, meyes_markers genes=…). Allen/ABC atlas labels (MapMyCells) look like "045 OB-STR-CTX Inh IMN": number, region, type; "IMN" = immature neurons; levels class > subclass > supertype > cluster. Markers are not drivers: say "marked by", not "driven by", unless a source shows it.

## Your own computations (where you can run Python)
Prefer the analysis tools: they run in MERFISHEYES's own Python, need no environment of yours, and survive long runs. If you compute something yourself, put it in the view with meyes_view_add_column (a CSV keyed by cell id; an embedding as embedding={name, x, y}).

## Questions about the library
"Which/how many datasets …" → meyes_find_datasets (organism, tissue with everything below it, disease, technology, age, genes measured/expressed) — one call answers count, breakdown and rows from the index; meyes_index_values spells values, and an unknown value returns the closest ones. Filters combine with AND; a list inside one filter is OR. Rarely recorded fields (age, sex, genotype, condition, treatment) leave out the rows without them. Report its notes (rows left out, genes it could not check). meyes_search_datasets is Explore's cards; spell its filters as meyes_list_facets returns them.
"How many Brain Image Library (BIL) datasets" has two answers; give both: Explore's Brain Image Library category (source="bil") and every dataset hosted there (bil_hosted=true, which adds curated rows that carry a code).

## Tool by tool
- meyes_open_local: ask where a large output goes (output=…). Ask the metadata the data does not record together with the other questions.
- meyes_set_metadata: one line per field not asked; each takes a value, "unknown" or "N/A". Plain words (mouse, brain); age as written (P56); sex male, female or mixed sex; condition "normal" if healthy; licence an SPDX id. Record a guess of yours only once the person confirms it.
- meyes_raw_check: show its plots, read its flags out, and ask its questions in one message before converting.
- meyes_view_set / meyes_view_state: use the dataset's own column and value names (meyes_view_state lists them); gene names match without regard to case.
- meyes_view_add_column: a CSV or TSV with a header, one row per cell, and an id column matching the dataset's cell ids (pandas' df.to_csv() index works). Without an id column, exactly one row per cell in the dataset's order. Cells missing from the file get an empty value. An embedding is two numeric columns: embedding={name, x, y}.
- meyes_niche: radius_um assumes microns (meyes_profile says the units). Ask which anchors and radius; say what you chose and why.
- meyes_recluster: name clusters from their top genes and the literature, "?" when unsure; a cluster from one section only may be a batch effect.
- meyes_mapmycells: ask in one message for the reference folder, the species, all cells or a subset, and hierarchical (default) or correlation. It runs as a job; millions of cells take hours.
- meyes_save_analysis: ask the format first (zarr or h5ad). The copy goes beside the original as <name>_merfisheyes.zarr / .h5ad unless they say where.
- meyes_open_view: gene names are corrected to the dataset's spelling; use column and cell-type names as meyes_get_dataset reports them.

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
      description: "How to work with MERFISHEYES: the order of the tools, what to ask the person first, and known traps. Read it once before working with their data.",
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

import type { McpServer } from "@modelcontextprotocol/server";

import { existsSync, readFileSync } from "node:fs";
import { homedir } from "node:os";
import { basename, dirname, join, resolve } from "node:path";

import * as z from "zod/v4";

import { text } from "../format.ts";
import {
  type Job,
  type Step,
  jobById,
  listJobs,
  startRawCheck,
  startStep,
  stopJob,
  waitFor,
  workspaceFor,
} from "../local/analysis.ts";
import { mapmycellsPython, removeWork, SetupNeeded } from "../local/convert.ts";
import { local } from "../local/serve.ts";
import { FIELD_NAMES, FIELDS, readMetadata } from "../local/metadata.ts";
import { openedResult } from "./local.ts";

/**
 * Analysis on the dataset open in the view (MCP.md pillar D, tier 2): the
 * steps an agent would otherwise script by hand — profile, a niche around
 * anchor cells, a re-clustering with its UMAP, markers, a saved copy — run
 * in MERFISHEYES's own Python as jobs (src/local/analysis.ts). New labels
 * and embeddings appear in the open view at once.
 */

const ACT = {
  readOnlyHint: false,
  destructiveHint: false,
  idempotentHint: false,
  openWorldHint: false,
};

const path = z
  .string()
  .max(4096)
  .optional()
  .describe(
    "The dataset (as given to meyes_open_local); default: the one opened last",
  );

const cellsSpec = z.strictObject({
  column: z.string().min(1).max(200),
  values: z.array(z.string().max(200)).min(1).max(500),
});

/** Compact JSON for the agent, cut to a size a client takes. */
const compact = (v: unknown, max = 20_000) => {
  const s = JSON.stringify(v);

  return s.length > max
    ? `${s.slice(0, max)}\n… (cut; ask for fewer values)`
    : s;
};

/** After a raw run's check: the questions to ask before converting it, built
 * from what the run holds (RAW-MERFISH step 4), so an agent with no guide and
 * no other knowledge has them ready. */
export function askBeforeConverting(r: Record<string, unknown>): string[] {
  if (r.layout === "fields") return askFieldRun(r);
  if (r.converted) return askRemaining(r, baselineCall(r));
  const sets = Array.isArray(r.per_set) ? (r.per_set as { set: string }[]).map((p) => p.set) : [];
  const est = (r.conversion_estimate ?? {}) as { store_gb?: number; minutes?: number };
  const h5ads = (r.h5ad_files ?? []) as string[];
  const mosaics = (r.mosaics ?? []) as {
    folder: string; sets: number; channels: string[]; gb: number; store_gb: number; minutes: number;
  }[];
  const path = String(r.run ?? "the run");

  return [
    "",
    "Before converting, ask the person in ONE message (each with your recommendation; do not convert until they answer):",
    `1. Sets: all ${sets.length} (${sets.join(", ")}), or a few first for a quick look (sets=[…], minutes)?`,
    `2. Labels: ${h5ads.length ? `an .h5ad of this run whose labels and embeddings join the cells by name — in the folder: ${h5ads.join(", ")} (labels_from; the person says which, or none)` : "an .h5ad of this run with labels (MapMyCells, leiden) to join by cell name, if they have one (labels_from)"}?`,
    `3. Output: a new or empty folder (output) — the whole run needs about ${est.store_gb ?? "?"} GB and ${est.minutes ?? "?"} min${mosaics.length ? " before images" : ""}; or MERFISHEYES's own cache folder.`,
    ...(mosaics.length
      ? [
          `4. Images: which folders of mosaics go under the cells (mosaics=[…]; [] for none) — ${mosaics.map((m) => `${m.folder} (${m.channels.length} channels, +${m.store_gb} GB, +${m.minutes} min)`).join("; ")}. They become one image, a channel per folder and colour; the viewer shows up to 8 at once.`,
        ]
      : []),
    `${mosaics.length ? 5 : 4}. What the run does not record, one line each — ${FIELD_NAMES.map((f) => FIELDS[f].ask).join("; ")}. Every line takes a value, "unknown" (they do not know) or "N/A" (does not apply, or they do not want it stored): offer both. A guess you can support from what you saw (a folder name, MapMyCells' taxonomy) goes on its line, marked as a guess.`,
    `Then call meyes_open_local with path="${path}" and their answers (sets, labels_from, output, ${mosaics.length ? "mosaics, " : ""}metadata — every metadata answer, "unknown" and "N/A" included). It converts as a job: tell the person, then meyes_job(id) until it gives the link.`,
  ];
}

type Est = { molecules: number; hours: number; work_gb: number; store_gb: number; memory_gb: number; workers: number };
type Q = { key: string; text: string; options: Record<string, number> | string[]; suggest: string | null };

const cost = (e?: Est | null) =>
  e
    ? `about ${e.hours < 1 ? `${Math.max(1, Math.round(e.hours * 60))} min` : `${e.hours} h`} with ${e.workers} workers, ${(e.molecules / 1e6).toFixed(0)} M molecules, ${e.work_gb} GB of work files + ${e.store_gb} GB store, ~${e.memory_gb} GB memory`
    : "";

/** The call that converts a run saved field by field with the given answers. */
function fieldCall(run: string, a: Record<string, unknown>): string {
  const keep = Object.entries(a).filter(([, v]) => v !== undefined && v !== null);

  return `meyes_open_local with ${JSON.stringify({ path: run, ...Object.fromEntries(keep) })}`;
}

/** After a check of a run saved field by field (Sam's, Mahsa's layout). */
function askFieldRun(r: Record<string, unknown>): string[] {
  if (r.converted) return askRemaining(r, fieldCall(String(r.run), answersOf(r)));
  const per = (r.per_set ?? []) as { set: string; positions: number; decoded: number; incomplete?: boolean }[];
  const qs = (r.questions ?? []) as Q[];
  const score = (r.score ?? {}) as {
    cutoffs?: { cutoff: number; candidates_kept: number; blank_share_of_kept: number }[];
    suggested?: number;
    blank_share?: number;
    previous?: number | null;
  };
  const cells = (r.cells ?? {}) as {
    suggested_cutoff?: number | null;
    median?: number;
    cutoffs?: { cutoff: number; cells_left_out: number; molecules_left_out: number }[];
    previous_cutoff?: number | null;
  };
  const prev = r.previous as { store: string; sets?: string[]; converted_at?: string } | null;
  const img = (r.images ?? {}) as { raw_stacks?: boolean; colours?: number };
  const res = (r.resources ?? {}) as { disk_free_gb?: number; memory_free_gb?: number };
  const pct = (x: number) => `${(100 * x).toFixed(x < 0.01 ? 1 : 0)}%`;
  const lines: string[] = [];
  let n = 0;
  const q = (t: string) => lines.push(`${++n}. ${t}`);

  q(
    `Sets: all ${per.length} (${per.map((p) => p.set).join(", ")}) — ${cost(r.estimate as Est)}${r.estimate_first_two ? `; or two first for a look (${cost(r.estimate_first_two as Est)})` : ""}.${per.some((p) => p.incomplete) ? ` Not fully decoded: ${per.filter((p) => p.incomplete).map((p) => `set ${p.set} (${p.decoded} of ${p.positions} fields)`).join(", ")} — convert as they are, or leave them out?` : ""}`,
  );
  for (const x of qs) q(x.text);
  q(
    `Score cutoff (the decoder's scoreA; the plot shows genes against blank codewords, which only noise decodes to; blanks are ${pct(score.blank_share ?? 0)} of all candidates): ${(score.cutoffs ?? []).map((c) => `≥ ${c.cutoff}: keeps ${pct(c.candidates_kept)} of candidates, ${pct(c.blank_share_of_kept)} of them blanks`).join("; ")}. ${
      score.previous != null && score.previous !== score.suggested
        ? `Suggested: ${score.previous}, as converted before (the blanks rule alone says ${score.suggested}: the loosest that keeps blanks at or under 5%; the estimate above is at ${score.previous}).`
        : `Suggested: ${score.suggested} (the loosest that keeps blanks at or under 5%).`
    }`,
  );
  q(
    cells.previous_cutoff != null
      ? `Cell cutoff: suggested ${cells.previous_cutoff || "none"}, as converted before (the sample here suggests ${cells.suggested_cutoff ?? "none"}; median ${cells.median} molecules per cell) — ${(cells.cutoffs ?? []).map((c) => `< ${c.cutoff}: ${pct(c.cells_left_out)} of cells, ${pct(c.molecules_left_out)} of their molecules`).join("; ")}.`
      : cells.suggested_cutoff
      ? `Cell cutoff: masks with few molecules are fragments, not cells (median ${cells.median} molecules per cell; the plot shows two populations). Suggested: leave out cells under ${cells.suggested_cutoff} — ${(cells.cutoffs ?? []).map((c) => `< ${c.cutoff}: ${pct(c.cells_left_out)} of cells, ${pct(c.molecules_left_out)} of their molecules`).join("; ")}. Or none.`
      : `Cell cutoff: one population of cells (median ${cells.median ?? "?"} molecules), no fragment group to cut — suggested none; ${(cells.cutoffs ?? []).map((c) => `< ${c.cutoff}: ${pct(c.cells_left_out)} of cells`).join("; ")}.`,
  );
  q(
    "Cell types: Leiden clusters with their marker genes (cluster=true, recommended), and MapMyCells too only if they want it and point to a reference folder (mapmycells={reference, species}; do not offer a download).",
  );
  if (img.raw_stacks)
    q(
      `Images: DAPI from the raw stacks (raw_images=[-1], the default), other colours of the ${img.colours ?? "?"} (e.g. [0, -1]), or none ([]).`,
    );
  q(
    `Output: a new folder (output). ${res.disk_free_gb !== undefined ? `${res.disk_free_gb} GB is free there now. ` : ""}Everything else the conversion keeps (its work files, so later sets build only themselves; the job's log) goes in the output's hidden .merfisheyes/ folder — the person may delete the work files once all sets are done.`,
  );
  q(
    `What the run does not record, one line each — ${FIELD_NAMES.map((f) => FIELDS[f].ask).join("; ")}. Each takes a value, "unknown" or "N/A": offer both.`,
  );

  return [
    "",
    ...(prev
      ? [
          `This run was converted on this computer before, into ${prev.store} (sets ${(prev.sets ?? []).join(", ")}${prev.converted_at ? `, ${prev.converted_at.slice(0, 10)}` : ""}): the suggestions below are the answers given then. To add sets to that store instead of making a new one, check the store (meyes_raw_check path="${prev.store}").`,
          "",
        ]
      : []),
    ...(((r.flags ?? []) as string[]).length ? ["Flags to read out:", ...((r.flags ?? []) as string[]).map((f) => `- ${f}`), ""] : []),
    "Show the person the plots and ask in ONE message, each with your recommendation (do not convert until they answer):",
    ...lines,
    `Then call meyes_open_local with path="${r.run}" and their answers: output, sets, score, decoded (for each set asked about: {"<set>": "<folder>"}), masks, min_molecules, cluster, mapmycells, raw_images, metadata.`,
    "The conversion runs apart from this conversation: closing the app or the session does not stop it, and a later session picks it up with meyes_job (no id: the list). Tell the person how long it takes; follow it with meyes_job and report each set as it finishes.",
  ];
}

/** The answers a store records, as meyes_open_local's arguments. */
function answersOf(r: Record<string, unknown>): Record<string, unknown> {
  const a = ((r.converted as { answers?: Record<string, unknown> })?.answers ?? {}) as Record<string, unknown>;
  const mmc = a.mapmycells as { reference?: string; species?: string } | null;

  return {
    output: dirname(String((r.converted as { store: string }).store)),
    sets: [...((r.converted as { sets: string[] }).sets ?? []), ...((r.new_sets ?? []) as string[])],
    score: a.score,
    decoded: a.decoded,
    masks: a.masks,
    library: a.library,
    raw_images: a.images ?? undefined,
    min_molecules: a.min_molecules || undefined,
    cluster: a.cluster,
    mapmycells: mmc?.reference ? { reference: mmc.reference, species: mmc.species ?? "mouse" } : undefined,
  };
}

function baselineCall(r: Record<string, unknown>): string {
  const a = ((r.converted as { answers?: Record<string, unknown> })?.answers ?? {}) as Record<string, unknown>;
  const mmc = a.mapmycells as { reference?: string; species?: string } | null;

  return fieldCall(String(r.run), {
    output: dirname(String((r.converted as { store: string }).store)),
    sets: [...((r.converted as { sets: string[] }).sets ?? []), ...((r.new_sets ?? []) as string[])],
    mosaics: a.mosaics ?? undefined,
    labels_from: a.labels_from ?? undefined,
    min_molecules: a.min_molecules || undefined,
    cluster: a.cluster,
    mapmycells: mmc?.reference ? { reference: mmc.reference, species: mmc.species ?? "mouse" } : undefined,
  });
}

/** A store converted before: what it holds, the answers it was made with,
 * and the remaining sets' questions only. */
function askRemaining(r: Record<string, unknown>, call: string): string[] {
  const c = r.converted as { store: string; sets: string[]; answers: Record<string, unknown> };
  const fresh = (r.new_sets ?? []) as string[];
  const qs = ((r.questions ?? []) as Q[]).map((q) => q.text);
  const a = c.answers ?? {};

  if (!fresh.length)
    return ["", `${basename(c.store)} already holds every set of ${r.run} (${c.sets.join(", ")}): nothing remains to convert.`];

  return [
    "",
    `${basename(c.store)} holds sets ${c.sets.join(", ")} of ${r.run}; ${fresh.length} more ${fresh.length === 1 ? "is" : "are"} there: ${fresh.join(", ")}.`,
    `It was converted with: ${Object.entries({ score: a.score, decoded: a.decoded, masks: a.masks, "cell cutoff": a.min_molecules, clusters: a.cluster, mapmycells: a.mapmycells, images: a.images ?? a.mosaics }).filter(([, v]) => v !== undefined && v !== null).map(([k, v]) => `${k} ${JSON.stringify(v)}`).join("; ")}.`,
    ...(((r.flags ?? []) as string[]).length ? ["Flags:", ...((r.flags ?? []) as string[]).map((f) => `- ${f}`)] : []),
    "Ask the person in ONE message (do not convert until they answer):",
    `1. Convert the remaining sets with the same answers? The store is rebuilt holding all sets (${cost(r.estimate as Est)} for the new ones; the sets built before are reused from the work folder). The old store stays until the new one validates; columns added to it by hand are not carried over (MapMyCells is run again when it was run before).`,
    ...qs.map((t, i) => `${i + 2}. ${t}`),
    `Then: ${call}${qs.length ? " — plus decoded for the sets asked about" : ""}.`,
    "It runs apart from this conversation; follow it with meyes_job and report each set as it finishes.",
  ];
}

function report(job: Job, extra: string[] = []) {
  const secs = ((Date.now() - job.started) / 1000).toFixed(0);

  if (job.status === "running")
    return text(
      [
        `Still running after ${secs} s (job ${job.id}).${job.progress ? ` Progress: ${job.progress}.` : ""} Last: ${job.lines.at(-1) ?? "starting"}.`,
        `Call meyes_job with id="${job.id}" to wait for it; tell the person it is running.`,
      ].join("\n"),
    );
  if (job.status === "failed")
    return {
      isError: true,
      content: [
        { type: "text" as const, text: job.error ?? "The step failed." },
      ],
    };
  if (job.step === "convert" || job.step === "metadata")
    return openedResult(job.result ?? {});
  const result: Record<string, unknown> = { ...job.result };

  delete result.ok;
  // pictures: the markers' heatmap; the raw check's plots (those asked for)
  const files: string[] = [];

  if (job.step === "markers" && typeof result.heatmap === "string")
    files.push(result.heatmap);
  if (job.step === "raw_check" && result.plots && typeof result.plots === "object") {
    const want = (job.want ?? null) as string[] | null;

    for (const [k, f] of Object.entries(result.plots as Record<string, string>))
      if (!want || want.includes(k)) files.push(f);
  }
  const image = files
    .filter((f) => existsSync(f))
    .map((f) => ({
      type: "image" as const,
      data: readFileSync(f).toString("base64"),
      mimeType: "image/png",
    }));

  return {
    content: [
      ...image,
      {
        type: "text" as const,
        text: [
          compact(result),
          ...(job.shown?.length
            ? [`In the open view now: ${job.shown.join(", ")}.`]
            : []),
          ...(job.step === "raw_check" ? askBeforeConverting(result) : []),
          ...extra,
        ].join("\n"),
      },
    ],
  };
}

async function runStep(
  step: Step,
  args: Record<string, unknown>,
  dataset: string | undefined,
  extra: string[] = [],
) {
  try {
    const d = local.dataset(dataset);
    const job = await startStep(step, args, d);

    return report(await waitFor(job), extra);
  } catch (e) {
    if (e instanceof SetupNeeded)
      return text(
        [
          `Not run: ${e.message}`,
          "",
          "Ask the person whether that download is OK. Only if they agree, call meyes_setup_converter, then try again.",
        ].join("\n"),
      );

    return {
      isError: true,
      content: [{ type: "text" as const, text: (e as Error).message }],
    };
  }
}

export function registerAnalysisTools(server: McpServer) {
  server.registerTool(
    "meyes_profile",
    {
      title: "Profile the open dataset",
      description: `What the dataset open in the view holds, before deciding anything: cells and genes, every obs column (categorical: values with cell counts; numeric: range), embeddings, the cells' spacing (whether coordinates are in microns), which columns already have DE stats, results already in the workspace.
genes: check which marker genes the panel measures and in what fraction of cells (panels are often a few hundred genes: say which markers are missing). breakdown: counts of a column's values per section/sample/batch (e.g. which section holds the dentate gyrus cells).
Runs in MERFISHEYES's own Python (set up once, with the person's yes).`,
      inputSchema: z.strictObject({
        path,
        genes: z
          .array(z.string().max(100))
          .max(300)
          .optional()
          .describe("Marker genes to check against the panel"),
        breakdown: z
          .strictObject({
            column: z.string().min(1).max(200),
            by: z
              .string()
              .min(1)
              .max(200)
              .describe("e.g. the section or sample column"),
            values: z.array(z.string().max(200)).max(200).optional(),
          })
          .optional(),
        max_values: z.number().int().min(1).max(200).default(25),
      }),
      annotations: { ...ACT, readOnlyHint: true, idempotentHint: true },
    },
    async ({ path: p, ...a }) => runStep("profile", a, p),
  );

  server.registerTool(
    "meyes_niche",
    {
      title: "Select a niche around anchor cells",
      description: `Mark the cells within radius_um of anchor cells (cells with given labels) — a niche such as the dentate gyrus around its granule and immature neurons — as a new label column niche_<name> ("<name>" inside, "" outside). Shown in the open view at once (colour by it; hide "" to see only the niche).
within: a section/sample column, so distances are measured inside each section only. exclude: cells never in the niche (e.g. olfactory-bulb neuroblasts when the niche is the SVZ). min_anchors > 1 drops isolated anchor cells. describe_by: the niche's composition by a label column.
Check the coordinate units first (meyes_profile): radius_um assumes microns. Ask the person which anchors and radius they want; say what you chose and why.`,
      inputSchema: z.strictObject({
        path,
        name: z
          .string()
          .regex(/^[A-Za-z0-9_]+$/)
          .max(40)
          .describe('e.g. "DG", "SVZ"'),
        anchors: cellsSpec,
        radius_um: z.number().positive().max(5000),
        within: z.string().max(200).optional(),
        exclude: cellsSpec.optional(),
        min_anchors: z.number().int().min(1).max(100).default(1),
        describe_by: z.string().max(200).optional(),
      }),
      annotations: ACT,
    },
    async ({ path: p, ...a }) => runStep("niche", a, p),
  );

  server.registerTool(
    "meyes_recluster",
    {
      title: "Re-cluster a subset with its own UMAP",
      description: `For a subset of cells (a niche, some cell types): normalise (log1p of normalize_total), PCA, neighbours, UMAP and Leiden at each resolution. Writes label columns <name>_leiden_<res> (C0, C1, …; "" outside the subset) and an embedding X_umap_<name> (shown as umap_<name>), all shown in the open view at once. For the primary resolution it answers each cluster's size, top genes and — with label_column — its main existing labels, and with within its cells per section, to name the clusters.
Name clusters from that evidence (and the literature), mark uncertain names with "?", and say a cluster made of one section only may be a batch effect. Long subsets run as a job (meyes_job).`,
      inputSchema: z.strictObject({
        path,
        name: z
          .string()
          .regex(/^[A-Za-z0-9_]+$/)
          .max(40),
        cells: cellsSpec.describe(
          'The subset, e.g. {column:"niche_DG", values:["DG"]}',
        ),
        resolutions: z
          .array(z.number().positive().max(5))
          .min(1)
          .max(8)
          .default([0.5]),
        primary_resolution: z.number().positive().max(5).optional(),
        label_column: z.string().max(200).optional(),
        within: z.string().max(200).optional(),
        n_pcs: z.number().int().min(2).max(100).default(30),
        n_neighbors: z.number().int().min(2).max(200).default(15),
        top_n: z.number().int().min(1).max(30).default(8),
      }),
      annotations: ACT,
    },
    async ({ path: p, ...a }) => runStep("recluster", a, p),
  );

  server.registerTool(
    "meyes_mapmycells",
    {
      title: "Cell types with MapMyCells, against a reference the person points to",
      description: `Cell types for the open dataset's cells with MapMyCells (Allen's cell_type_mapper) against a reference folder ON THIS COMPUTER the person points to (mouse/: precomputed_stats_ABC_revision_230821.h5, mouse_markers_230821.json, gene.csv; human/: precomputed_stats.siletti.training.h5, query_markers.n10.20240221800.json, gene.csv). Writes class/subclass/supertype/cluster names and their probabilities as columns, shown at once — into the store itself when MERFISHEYES converted it on this computer; anyone else's is left alone (meyes_save_analysis keeps a copy).
Ask first, in one message: the reference folder (do not offer a download), species, all cells or a subset, hierarchical (default) or correlation. First use needs MapMyCells' environment (~900 MB): the answer says so — on their yes, meyes_setup_converter with mapmycells=true. Runs as a job (~30 s per 3,000 cells + loading). The labels are a reference mapping: check them with meyes_markers before naming anything.`,
      inputSchema: z.strictObject({
        path,
        reference: z
          .string()
          .min(1)
          .max(4096)
          .describe("The reference folder the person points to (holding mouse/ or human/)"),
        species: z.enum(["mouse", "human"]).default("mouse"),
        method: z.enum(["hierarchical", "correlation"]).default("hierarchical"),
        cells: cellsSpec.optional().describe("Only these cells (default: all)"),
        into_store: z
          .boolean()
          .default(true)
          .describe(
            "Write the labels into the store itself when it is the person's own (MERFISHEYES prepared it on this computer); false keeps them in the workspace only",
          ),
      }),
      annotations: ACT,
    },
    async ({ path: p, reference, into_store, ...a }) => {
      let ours = false;

      try {
        readMetadata(local.dataset(p).store); // refuses a store MERFISHEYES did not prepare here
        ours = into_store;
      } catch {
        /* someone else's store, or none open: the workspace only */
      }
      try {
        process.env.MERFISHEYES_MMC_PYTHON = mapmycellsPython();
      } catch (e) {
        if (e instanceof SetupNeeded)
          return text(
            [
              `Not run: ${e.message}`,
              "",
              "Ask the person whether that setup is OK. Only if they agree, call meyes_setup_converter with mapmycells=true, then try again.",
            ].join("\n"),
          );
        throw e;
      }

      return runStep(
        "mapmycells",
        { reference: resolve(reference.replace(/^~(?=$|\/)/, homedir())), ...a, into_store: ours },
        p,
        ours
          ? ["The labels are written into the store itself (with marker stats for class and subclass): they stay when MERFISHEYES restarts, and a later conversion of more sets runs MapMyCells again with the same reference."]
          : ["The store is not one MERFISHEYES prepared on this computer, so it is left as it is: the labels are in the workspace and the view; meyes_save_analysis keeps them in a copy."],
      );
    },
  );

  server.registerTool(
    "meyes_markers",
    {
      title: "Marker genes per label",
      description: `Top genes for each value of a label column (cell types, clusters from meyes_recluster): mean log-normalised expression in the value against the other cells, and the fraction of its cells expressing. Uses the dataset's own DE stats when it has them for that column (instant), else computes them the same way.
genes + heatmap=true: a heatmap of chosen genes (e.g. a lineage's markers from the literature) across the values, returned as an image and saved — names the genes the panel lacks. These are markers, not proof of what drives a process: say so.`,
      inputSchema: z.strictObject({
        path,
        column: z.string().min(1).max(200),
        values: z
          .array(z.string().max(200))
          .max(200)
          .optional()
          .describe("Only these values (default: all)"),
        cells: cellsSpec.optional().describe("Compute within this subset only"),
        top_n: z.number().int().min(1).max(50).default(10),
        genes: z.array(z.string().max(100)).max(100).optional(),
        heatmap: z.boolean().default(false),
        scale: z.enum(["zscore", "minmax"]).default("zscore"),
        title: z.string().max(200).optional(),
        save_to: z
          .string()
          .max(4096)
          .optional()
          .describe(
            "Only where the person asked for the PNG to go; left out, it is kept with the dataset's analysis and shown",
          ),
      }),
      annotations: { ...ACT, readOnlyHint: true },
    },
    async ({ path: p, heatmap, save_to, ...a }) => {
      let file: string | undefined;

      if (heatmap) {
        try {
          file = save_to
            ? resolve(save_to)
            : join(
                workspaceFor(local.dataset(p)),
                "figures",
                `markers-${a.column}-${Date.now()}.png`,
              );
        } catch (e) {
          return {
            isError: true,
            content: [{ type: "text" as const, text: (e as Error).message }],
          };
        }
        const { mkdirSync } = await import("node:fs");

        mkdirSync(dirname(file), { recursive: true });
      }

      return runStep(
        "markers",
        { ...a, ...(file ? { heatmap: file } : {}) },
        p,
      );
    },
  );

  server.registerTool(
    "meyes_save_analysis",
    {
      title: "Save the results into a copy",
      description: `Write the workspace's results (labels from meyes_niche / meyes_recluster, embeddings X_umap_<name>) into a copy of the dataset — never into the original. Ask the person which format first: "zarr" (a SpatialData store, the format MERFISHEYES reads best: opens at once, and the new labels carry DE stats for the viewer's DEG panel) or "h5ad" (their original .h5ad with the new obs columns and obsm embeddings, for scanpy).
Default place: beside the original, <name>_merfisheyes.zarr / .h5ad. open=true (zarr) switches the open view to the copy.`,
      inputSchema: z.strictObject({
        path,
        format: z.enum(["zarr", "h5ad"]),
        dest: z.string().max(4096).optional(),
        columns: z
          .array(z.string().max(200))
          .max(100)
          .optional()
          .describe("Default: all the workspace's labels"),
        embeddings: z
          .array(z.string().max(200))
          .max(20)
          .optional()
          .describe("Default: all the workspace's embeddings"),
        overwrite: z.boolean().default(false),
        open: z.boolean().default(false),
      }),
      annotations: ACT,
    },
    async ({ path: p, format, dest, open, ...a }) => {
      let d;

      try {
        d = local.dataset(p);
      } catch (e) {
        return {
          isError: true,
          content: [{ type: "text" as const, text: (e as Error).message }],
        };
      }
      const base = basename(d.input).replace(/\.(h5ad|zarr)$/i, "");
      const target = resolve(
        dest ?? join(dirname(d.input), `${base}_merfisheyes.${format}`),
      );
      const extra: string[] = [];
      const res = await runStep(
        "save",
        { ...a, format, dest: target, original: d.input },
        p,
      );

      if (
        !("isError" in res) &&
        open &&
        format === "zarr" &&
        existsSync(target)
      ) {
        try {
          const { share } = await local.open(target);
          const link = await local.navigate(share);

          extra.push(`The open view now shows the copy (${link}).`);
        } catch (e) {
          extra.push(
            `Saved; open it with meyes_open_local (${(e as Error).message}).`,
          );
        }
        res.content.push({ type: "text" as const, text: extra.join("\n") });
      }

      return res;
    },
  );

  server.registerTool(
    "meyes_raw_check",
    {
      title: "Sanity-check a raw MERFISH run before converting it",
      description: `Check a raw MERFISH run on this computer before converting it; reads only. path: the run, ANY folder inside it (e.g. a decode folder), or a store converted from one ("process the remaining sets": what it holds, the answers it was made with, what is left).
Layouts: field by field as the scopes save it (image/ + analysis/ with per-field decoded .npz and masks), or the lab pipeline's final_spots/ + final_mats/.
Returns a summary, flags, plots (images), the questions to ask with a suggestion each (decodes, masks, library, score and cell cutoffs, metadata), and what converting costs here (hours, disk, memory) against what is free. A few minutes; a run's first listing on a network share can take 10–40 (remembered). Long checks hand back a job for meyes_job.
Show the plots, read the flags out, and ask the result's questions in one message before converting with meyes_open_local.
Examples: "check my run" -> path="/data/run"; "is Slc17a7 where it should be in set 9" -> genes=["Slc17a7"], set="9".`,
      inputSchema: z.strictObject({
        path: z
          .string()
          .min(1)
          .max(4096)
          .describe(
            "The run, a folder inside it, or a store converted from it",
          ),
        genes: z
          .array(z.string().min(1).max(100))
          .max(6)
          .default([])
          .describe(
            "Genes to draw in one set (a panel each); the overview colours cells by the first",
          ),
        set: z
          .string()
          .max(100)
          .optional()
          .describe("The set the molecule plot draws (default: the first)"),
        field_metric: z
          .enum(["molecules_per_cell", "blank_fraction", "cells"])
          .default("molecules_per_cell")
          .describe("What colours the field grid"),
        plots: z
          .array(z.enum(["overview", "fields", "genes", "molecules", "scores", "cells"]))
          .optional()
          .describe("The plots to return as images (default: all made)"),
        score: z
          .number()
          .optional()
          .describe("Field runs: check at this cutoff (default: suggested)"),
        decoded: z
          .record(z.string().max(20), z.string().min(1).max(1000))
          .optional()
          .describe("Field runs: answers given (set → decode folder)"),
        masks: z.string().max(1000).optional(),
        library: z.string().max(200).optional(),
        sets: z
          .array(z.string().min(1).max(20))
          .max(500)
          .optional()
          .describe("Field runs: sets to estimate (default: all, or those a store lacks)"),
        fresh: z
          .boolean()
          .default(false)
          .describe("Field runs: list the run again (sets decoded since its dated listing)"),
      }),
      annotations: { ...ACT, readOnlyHint: true, idempotentHint: true },
    },
    async ({ path: p, genes, set, field_metric, plots, score, decoded, masks, library, sets, fresh }) => {
      try {
        const folder = p.startsWith("~")
          ? join(homedir(), p.slice(1))
          : resolve(p);
        const job = await startRawCheck(folder, {
          genes, set, field_metric, score, decoded, masks, library, sets: sets?.join(","), fresh,
        });

        job.want = plots ?? null;

        return report(await waitFor(job));
      } catch (e) {
        if (e instanceof SetupNeeded)
          return text(
            [
              `Not run: ${e.message}`,
              "",
              "Ask the person whether that download is OK. Only if they agree, call meyes_setup_converter, then try again.",
            ].join("\n"),
          );

        return {
          isError: true,
          content: [{ type: "text" as const, text: (e as Error).message }],
        };
      }
    },
  );

  server.registerTool(
    "meyes_job",
    {
      title: "Follow, list or stop a long job",
      description:
        "The result of a step that was still running (meyes_open_local's conversions, meyes_set_metadata, meyes_profile, meyes_niche, meyes_recluster, meyes_markers, meyes_mapmycells, meyes_save_analysis and meyes_raw_check hand back a job id when they take longer than a tool call): waits up to wait_seconds more, then answers with the result or how far it got. Jobs run apart from MERFISHEYES's server and this conversation: they go on when the app, the session or the server closes, and a job started in an earlier session is picked up by its id (a conversion that ended while no one watched is finished then; one stopped by a restart resumes). Without an id: the jobs on this computer, latest first. stop=true stops one (what it wrote is kept; a conversion resumes when asked for again). tidy=<a converted store or its folder>: deletes the work folder a raw run's conversion kept beside it — only after the person said yes.",
      inputSchema: z.strictObject({
        id: z.string().min(1).max(100).optional(),
        wait_seconds: z.number().int().min(0).max(50).default(45),
        stop: z.boolean().default(false),
        tidy: z.string().min(1).max(4096).optional(),
      }),
      annotations: { ...ACT, readOnlyHint: false, destructiveHint: true, idempotentHint: true },
    },
    async ({ id, wait_seconds, stop, tidy }) => {
      try {
        if (tidy) return text(removeWork(resolve(tidy)));
        if (!id) {
          const list = listJobs();

          return text(list.length ? ["Jobs on this computer, latest first:", ...list].join("\n") : "No jobs on this computer yet.");
        }
        if (stop) return text(stopJob(id));

        return report(await waitFor(jobById(id), wait_seconds * 1000));
      } catch (e) {
        return {
          isError: true,
          content: [{ type: "text" as const, text: (e as Error).message }],
        };
      }
    },
  );
}

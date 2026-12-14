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
import { referenceOffer } from "../local/reference.ts";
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
  if (r.layout === "final_spots") return askFinalRun(r);
  if (r.converted) return askRemaining(r, baselineCall(r));
  const sets = Array.isArray(r.per_set) ? (r.per_set as { set: string }[]).map((p) => p.set) : [];
  const est = (r.conversion_estimate ?? {}) as { store_gb?: number; minutes?: number };
  const h5ads = (r.h5ad_files ?? []) as string[];
  const mosaics = (r.mosaics ?? []) as {
    folder: string; sets: number; channels: string[]; gb: number; store_gb: number; minutes: number; minutes_low?: number;
  }[];
  const path = String(r.run ?? "the run");

  return [
    "",
    "Before converting, ask the person in ONE message (each with your recommendation; do not convert until they answer):",
    `1. Sets: all ${sets.length} (${sets.join(", ")}), or a few first for a quick look (sets=[…], minutes)?`,
    `2. Labels: ${h5ads.length ? `an .h5ad of this run whose labels and embeddings join the cells by name — in the folder: ${h5ads.join(", ")} (labels_from; the person says which, or none)` : "an .h5ad of this run with labels (MapMyCells, leiden) to join by cell name, if they have one (labels_from)"}?`,
    `3. Output: a new or empty folder (output) — the whole run needs about ${est.store_gb ?? "?"} GB and ${est.minutes ? span(est.minutes, est.minutes * 2) : "an unknown time"}${mosaics.length ? " before images" : ""}; or MERFISHEYES's own cache folder.`,
    ...(mosaics.length
      ? [
          `4. Images: which folders of mosaics go under the cells (mosaics=[…]; [] for none) — ${mosaics.map((m) => `${m.folder} (${m.channels.length} channels, +${m.store_gb} GB, ${span(m.minutes_low ?? m.minutes, m.minutes)})`).join("; ")}. They become one image, a channel per folder and colour; the viewer shows up to 8 at once.`,
        ]
      : []),
    `${mosaics.length ? 5 : 4}. ${"Molecules in 3-D (keep_z=true, suggested): each keeps its depth in its section, so the viewer's 3D shows the section's thickness — cells, outlines and images stay flat (the mosaics are projections); about 60% more disk for the molecules (measured: 6.2 → 9.8 GB for one set of 430 M). Or flat (keep_z=false)?"}`,
    `${mosaics.length ? 6 : 5}. What the run does not record, one line each — ${FIELD_NAMES.map((f) => FIELDS[f].ask).join("; ")}. Every line takes a value, "unknown" (they do not know) or "N/A" (does not apply, or they do not want it stored): offer both. A guess you can support from what you saw (a folder name, MapMyCells' taxonomy) goes on its line, marked as a guess.`,
    `Then call meyes_open_local with path="${path}" and their answers (sets, labels_from, output, ${mosaics.length ? "mosaics, " : ""}keep_z, metadata — every metadata answer, "unknown" and "N/A" included). It converts as a job: tell the person, then meyes_job(id) until it gives the link.`,
  ];
}

type Est = { molecules: number; hours: number; work_gb: number; store_gb: number; memory_gb: number; workers: number };

/** A duration as the person should hear it: a rough range, rounded the way
 * people say times, never a promise. Estimates came in low (images: 20 min
 * said, 60 taken), so the high end is what to plan for. */
export function span(loMin: number, hiMin: number): string {
  const lo = Math.max(0, Math.min(loMin, hiMin));
  const hi = Math.max(loMin, hiMin);
  // the low end rounded down, the high end up: 5 min steps, then 10, then half hours
  const say = (m: number, up: boolean): [number, string] => {
    const r = up ? Math.ceil : Math.floor;

    return m < 60
      ? [Math.max(5, m < 15 ? r(m / 5) * 5 : r(m / 10) * 10), "min"]
      : [Math.max(1, r(m / 30) / 2), "h"];
  };

  if (hi <= 10) return "under 10 min";
  const [a, au] = say(lo, false);
  const [b, bu] = say(hi, true);

  if (a === b && au === bu) return `roughly ${b} ${bu} or more`;

  return `roughly ${a}${au === bu ? "" : ` ${au}`}–${b} ${bu}`;
}

/** A conversion's estimate as a range: its rates are measured, but a busy
 * computer doubles them. */
const hoursSpan = (h: number) => span(h * 60, h * 120);
type Q = { key: string; text: string; options: Record<string, number> | string[]; suggest: string | null };

const cost = (e?: Est | null) =>
  e
    ? `${hoursSpan(e.hours)} with ${e.workers} workers, ${(e.molecules / 1e6).toFixed(0)} M molecules, ${e.work_gb} GB of work files + ${e.store_gb} GB store, ~${e.memory_gb} GB memory`
    : "";

/** The output question of a raw run, and what its work folder is: said to
 * the person before converting, so a folder larger than the store is no
 * surprise. */
export function outputQuestion(e: Est | null | undefined, freeGb?: number): string {
  return [
    `Output: a new folder (output)${freeGb !== undefined ? ` — ${freeGb} GB is free there now` : ""}. It will hold the store (<name>.zarr), mapping.json and stats.json, and beside them a work folder, <name>.work${e ? ` (about ${e.work_gb} GB, against about ${e.store_gb} GB for the store)` : ""}.`,
    "Tell the person what the work folder is: the run rebuilt per set, kept so that converting it again — more sets, other answers, adding images — does not read the whole run again, the slowest step. It is larger than the store because it keeps every molecule (blanks too) with its score, uncompressed so it can be read in place. It is not part of the dataset (opening or uploading the output folder skips it), and once they are done reprocessing this run they can delete it — you will offer when the conversion ends.",
  ].join(" ");
}

/** A run of several sets: what they are to each other, which only the person
 * knows. Asked only then; the answer goes in the description line. */
export function sectionsQuestion(sets: number): string {
  return `Sets: are the ${sets} sets serial sections of one sample (adjacent slices), or separate samples or regions? Ask only if the run does not say; put the answer in the description line. They are laid side by side either way (stacking serial sections into one volume is not built).`;
}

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
  if (per.length > 1) q(sectionsQuestion(per.length));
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
    `Cell types: Leiden clusters with their marker genes (cluster=true, recommended), and MapMyCells too if they want it: ask where their reference files are (mapmycells={reference, species}). ${referenceOffer()}`,
  );
  q("Molecules in 3-D (keep_z=true, suggested): each keeps its depth in its section, so the viewer's 3D shows the section's thickness — cells, outlines and images stay flat (the mosaics are projections); about 60% more disk for the molecules (measured: 6.2 → 9.8 GB for one set of 430 M). Or flat (keep_z=false)?");
  if (img.raw_stacks)
    q(
      `Images: DAPI from the raw stacks (raw_images=[-1], the default), other colours of the ${img.colours ?? "?"} (e.g. [0, -1]), or none ([]).`,
    );
  q(outputQuestion(r.estimate as Est | undefined, res.disk_free_gb));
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
    `Then call meyes_open_local with path="${r.run}" and their answers: output, sets, score, decoded (for each set asked about: {"<set>": "<folder>"}), masks, min_molecules, keep_z, cluster, mapmycells, raw_images, metadata.`,
    "The conversion runs apart from this conversation: closing the app or the session does not stop it, and a later session picks it up with meyes_job (no id: the list). Tell the person how long it takes; follow it with meyes_job and report each set as it finishes.",
  ];
}

/** After a check of a decoder's final spots, field by field (Sonia's layout:
 * molecules placed, de-duplicated and assigned to cells already). */
function askFinalRun(r: Record<string, unknown>): string[] {
  const conv = r.converted as { answers?: Record<string, unknown> } | undefined;

  if (conv) {
    const a = conv.answers ?? {};

    return askRemaining(r, fieldCall(String(r.run), { ...answersOf(r), final_spots: a.final_spots }));
  }
  const per = (r.per_set ?? []) as { set: string; fields: number; groups: number; molecules_estimated: number }[];
  const qs = (r.questions ?? []) as Q[];
  const panel = (r.panel ?? {}) as { genes?: number; blanks?: number; groups?: number };
  const outlines = r.outlines as { from: string; near: number; fields_with_mask: number; fields: number } | null;
  const images = (r.images ?? {}) as {
    locations?: string[];
    mosaics?: { folder: string; location: string; sets: number; channels: string[]; gb: number; store_gb: number; minutes: number; minutes_low?: number }[];
  };
  const mosaics = images.mosaics ?? [];
  const places = images.locations ?? [String(r.run)];
  const cells = (r.cells ?? {}) as {
    segmented?: boolean;
    median?: number;
    in_cells?: number;
    cutoffs?: { cutoff: number; cells_left_out: number; molecules_left_out: number }[];
  };
  const res = (r.resources ?? {}) as { disk_free_gb?: number; memory_free_gb?: number; cores?: number };
  const pct = (x: number) => `${(100 * x).toFixed(x < 0.01 ? 1 : 0)}%`;
  const lines: string[] = [];
  let n = 0;
  const q = (t: string) => lines.push(`${++n}. ${t}`);
  const version = qs.find((x) => x.key === "final_spots");
  const score = qs.find((x) => x.key === "score");

  if (version && !r.version_chosen) q(`Version: ${version.text}`);
  q(
    `Sets: all ${per.length} (${per.map((p) => `${p.set}: ${p.fields} fields, ~${(p.molecules_estimated / 1e6).toFixed(0)} M molecules`).join("; ")}) — ${cost(r.estimate as Est)}${r.estimate_first_two ? `; or two first for a look (${cost(r.estimate_first_two as Est)})` : ""}.${version && !r.version_chosen ? ` (Sizes are ${r.version}'s; check again with final_spots once chosen.)` : ""}`,
  );
  if (score) q(score.text);
  const segm = qs.find((x) => x.key === "masks");

  if (segm) q(segm.text);
  if (per.length > 1) q(sectionsQuestion(per.length));
  if (mosaics.length)
    q(
      `Images: ${mosaics.length} round(s) of mosaics in the run's ${places.length > 1 ? `${places.length} locations` : "folder"} — ${mosaics.map((m) => `${m.folder} (${m.channels.join(", ")}; ${m.sets} sets; +${m.store_gb} GB, ${span(m.minutes_low ?? m.minutes, m.minutes)})`).join("; ")}. By default all are placed under the cells, field by field, as one image with a channel per round and colour (the viewer shows up to 8 at once). Which (mosaics=[…]; [] for none)? Placed only if the person did not already say to leave images out.`,
    );
  q(
    cells.segmented
      ? `Cell cutoff: the decoder assigned molecules to cells (${pct(cells.in_cells ?? 0)} in one; median ${cells.median ?? "?"} molecules per cell in the sample) — suggested none; ${(cells.cutoffs ?? []).map((c) => `< ${c.cutoff}: ${pct(c.cells_left_out)} of cells`).join("; ")}.`
      : "Cells: the molecules are not assigned to cells — molecules only, no cell table.",
  );
  q(
    `Cell types: Leiden clusters with their marker genes (cluster=true, recommended), and MapMyCells too if they want it: ask where their reference files are (mapmycells={reference, species}). ${referenceOffer()}`,
  );
  q("Molecules in 3-D (keep_z=true, suggested): each keeps its depth in its section, so the viewer's 3D shows the section's thickness — cells, outlines and images stay flat (the mosaics are projections); about 60% more disk for the molecules (measured: 6.2 → 9.8 GB for one set of 430 M). Or flat (keep_z=false)?");
  q(
    "Labels: an .h5ad of this run whose labels join the cells by name, if they have one (labels_from). Cells are named set<K>--<cell_id>; a table indexed otherwise (e.g. <field>_<cell_id>) does not join yet — say so.",
  );
  q(outputQuestion(r.estimate as Est | undefined, res.disk_free_gb));
  q(
    `What the run does not record, one line each — ${FIELD_NAMES.map((f) => FIELDS[f].ask).join("; ")}. Each takes a value, "unknown" or "N/A": offer both.`,
  );

  return [
    "",
    `Final spots of ${panel.genes ?? "?"} genes and ${panel.blanks ?? "?"} blank codewords, decoded in ${panel.groups ?? "?"} group(s): the molecules are placed and de-duplicated by the decoder. ${places.length > 1 ? `The run is in ${places.length} locations (the same folder on the shares beside it, and any named with also): ${places.join(", ")} — say so; all are read. ` : ""}${mosaics.length ? "" : "No mosaics were found in it: no images. "}${outlines ? `Cell outlines: from the run's own segmentation, ${outlines.from} (${Math.round(100 * outlines.near)}% of the sampled molecules lie in or within 2.5 µm of their cell; ${outlines.fields_with_mask} of ${outlines.fields} fields have a mask) — say so; masks="none" leaves them out.` : "No cell outlines (no segmentation of these cells was found in the run): cells are points."}`,
    ...(((r.flags ?? []) as string[]).length ? ["Flags to read out:", ...((r.flags ?? []) as string[]).map((f) => `- ${f}`), ""] : []),
    "Ask the person in ONE message, each with your recommendation (do not convert until they answer):",
    ...lines,
    `Then call meyes_open_local with path="${r.run}" and their answers: output, sets, final_spots (the version${r.version_chosen ? `: "${r.version}"` : ""}), score (only a stricter cutoff they asked for), masks ("none" only if they do not want outlines), ${mosaics.length ? "mosaics (the rounds chosen; [] for none), " : ""}also (only folders of the run the check did not list), keep_z, min_molecules, cluster, mapmycells, labels_from, metadata.`,
    `The conversion runs apart from this conversation: closing the app or the session does not stop it, and a later session picks it up with meyes_job (no id: the list).${res.memory_free_gb !== undefined ? ` It needs the memory above (${res.memory_free_gb} GB is free now): on a shared computer, say so before starting.` : ""} Tell the person how long it takes; follow it with meyes_job and report each set as it finishes.`,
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
    keep_z: a.keep_z || undefined,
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
    keep_z: a.keep_z || undefined,
    cluster: a.cluster,
    mapmycells: mmc?.reference ? { reference: mmc.reference, species: mmc.species ?? "mouse" } : undefined,
  });
}

/** A store converted before: what it holds, the answers it was made with,
 * and the remaining sets' questions only. */
function askRemaining(r: Record<string, unknown>, call: string): string[] {
  const c = r.converted as { store: string; sets: string[]; answers: Record<string, unknown>; images?: string[] };
  const fresh = (r.new_sets ?? []) as string[];
  const qs = ((r.questions ?? []) as Q[]).filter((q) => q.key !== "mosaics").map((q) => q.text);
  const a = c.answers ?? {};
  // a store converted without images, of a run that has mosaics: they can be added alone
  const found = ((r.images as { mosaics?: Mosaic[] } | undefined)?.mosaics ?? (r.mosaics as Mosaic[] | undefined) ?? []);
  const imagesLine =
    c.images && !c.images.length && found.length && r.layout !== "fields"
      ? `${basename(c.store)} has no images, and the run has mosaics: ${found.map((m) => `${m.folder} (${m.channels.length} channels, +${m.store_gb} GB)`).join("; ")}. They can be added to it alone — nothing else is rewritten: ${span(found.reduce((t, m) => t + (m.minutes_low ?? m.minutes), 0), found.reduce((t, m) => t + m.minutes, 0))} (say it as a range; do not promise the low end): meyes_open_local with ${JSON.stringify({ path: r.run, output: dirname(c.store), add_images: true })} (plus mosaics=[…] for only some). It reads the conversion's work folder, which must still be there (${String(a.work ?? "<name>.work beside the store")}).`
      : null;

  if (!fresh.length)
    return [
      "",
      `${basename(c.store)} already holds every set of ${r.run} (${c.sets.join(", ")}): nothing remains to convert.`,
      ...(imagesLine ? [imagesLine, "Ask the person whether to add them (and which), then make that call; it runs as a job (meyes_job)."] : []),
    ];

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
    ...(imagesLine ? [`Or, for images only: ${imagesLine}`] : []),
  ];
}

type Mosaic = { folder: string; sets: number; channels: string[]; gb: number; store_gb: number; minutes: number; minutes_low?: number };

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
      description: "What the dataset open in the view holds: columns and values, embeddings, coordinate units, DE stats, and which marker genes the panel measures.",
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
      description: "Label the cells within a radius of chosen cell types (a niche) as a new column, shown in the open view.",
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
      description: "Re-cluster a subset of cells (PCA, UMAP, Leiden) into new label columns and a UMAP, shown in the open view, with each cluster's top genes.",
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
      description: "Cell types for the open dataset with MapMyCells, against a reference folder on this computer. Labels go into the store only when MERFISHEYES made it here.",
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
      description: "Top genes for each value of a label column, and optionally a heatmap of chosen genes.",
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
      description: "Write the workspace's labels and embeddings into a copy of the dataset (.zarr or .h5ad). The original is never changed.",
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
      description: "Check a raw MERFISH run on this computer before converting it, reading only. Returns a summary, plots, flags, the questions to ask, and the time, disk and memory converting needs.",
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
        final_spots: z
          .string()
          .min(1)
          .max(1000)
          .optional()
          .describe("Final spots: the version (folder) to check, once the person has chosen"),
        also: z
          .array(z.string().min(1).max(4096))
          .max(20)
          .optional()
          .describe("Raw run spread over several folders (shares): its other folders. The same folder on the shares beside path's is found without this"),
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
    async ({ path: p, genes, set, field_metric, plots, score, final_spots, also, decoded, masks, library, sets, fresh }) => {
      try {
        const folder = p.startsWith("~")
          ? join(homedir(), p.slice(1))
          : resolve(p);
        const job = await startRawCheck(folder, {
          genes, set, field_metric, score, final_spots, also: also?.map((x) => resolve(x.startsWith("~") ? join(homedir(), x.slice(1)) : x)), decoded, masks, library, sets: sets?.join(","), fresh,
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
      description: "Follow, list or stop long jobs (conversions, checks, analysis). tidy deletes a finished conversion's work files, only after the person agrees.",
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

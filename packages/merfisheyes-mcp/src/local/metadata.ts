import { existsSync, mkdtempSync, readFileSync, readdirSync, rmSync, statSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { basename, dirname, join, resolve } from "node:path";

import { findPrepare, pipelinePython, pipelineRequirements, run } from "./convert.ts";

/**
 * A prepared store's metadata (docs/specs/metadata.md): what only a person
 * knows — title, organism, tissue, age … — asked by the agent before or after
 * a conversion (RAW-MERFISH step 4) and written into the store's root
 * attributes by the pipeline's one writer, scripts/metadata/build_metadata.py.
 * Each question has two answers besides a value: "unknown" (they do not know)
 * and "N/A" (does not apply, or not to be stored). Both are recorded as
 * answers (the provenance's not_given), so no one asks again.
 */
export const FIELDS = {
  title: { column: "title", ask: "a short title" },
  organism: { column: "organism", ask: "organism (mouse, human, …)" },
  tissue: { column: "tissue", ask: "tissue or region (brain, …)" },
  age: { column: "timepoint", ask: "age or stage (P56, 8 weeks, E14.5)" },
  sex: { column: "meyes_sex", ask: "sex (male, female, mixed sex)" },
  genotype: { column: "genotype", ask: "strain or genotype (C57BL/6J, a transgenic line)" },
  condition: { column: "disease", ask: "disease or condition (normal, or the disease)" },
  license: { column: "license", ask: "licence, if it will be shared (CC-BY-4.0, CC0-1.0, …)" },
  doi: { column: "doi", ask: "the paper's DOI, if published" },
  description: { column: "meyes_description", ask: "a sentence on what it is" },
} as const;

export type Field = keyof typeof FIELDS;
export const FIELD_NAMES = Object.keys(FIELDS) as Field[];

export interface StoreMetadata {
  /** The prepared folder: the store with stats.json (and mapping.json) beside it. */
  folder: string;
  store: string;
  /** Each field's value as the store records it, null when unknown. */
  values: Record<Field, string | null>;
  /** What a person said, "unknown" and "N/A" included (carried over on
   * the next write). */
  said: Partial<Record<Field, string>>;
  /** No value and no answer: what to ask. */
  unasked: Field[];
  /** What the data itself says (technology, counts): not asked. */
  facts: Record<string, unknown>;
}

function storeOf(folder: string): string | null {
  try {
    const cells = JSON.parse(readFileSync(join(folder, "mapping.json"), "utf8")).cells;

    if (cells && existsSync(join(folder, cells, "zarr.json"))) return join(folder, cells);
  } catch {
    /* no mapping.json: the one store in the folder */
  }
  const stores = readdirSync(folder).filter(
    (n) => n.endsWith(".zarr") && existsSync(join(folder, n, "zarr.json")),
  );

  return stores.length === 1 ? join(folder, stores[0]) : null;
}

/** The store's metadata; `path` is a prepared folder or the store in it.
 * Only a folder MERFISHEYES's pipeline prepared (stats.json beside the
 * store): anyone else's store keeps its producer's metadata. */
export function readMetadata(path: string): StoreMetadata {
  const abs = resolve(path);

  if (!existsSync(abs)) throw new Error(`${abs} does not exist.`);
  const folder =
    statSync(abs).isDirectory() && existsSync(join(abs, "zarr.json")) ? dirname(abs) : abs;
  const store = storeOf(folder);

  if (!store || (abs !== folder && store !== abs))
    throw new Error(`No store found in ${folder} (mapping.json names none, and not exactly one .zarr in it).`);
  if (!existsSync(join(folder, "stats.json")))
    throw new Error(
      `${basename(store)} was not prepared by MERFISHEYES's pipeline (no stats.json beside it): its metadata is its producer's and is left alone.`,
    );
  const attrs = JSON.parse(readFileSync(join(store, "zarr.json"), "utf8")).attributes ?? {};
  const m: Record<string, unknown> = attrs.meyes_metadata ?? {};
  const sources: Record<string, string> = attrs.meyes_provenance?.sources ?? {};
  const notGiven: Record<string, string> = attrs.meyes_provenance?.not_given ?? {};
  const values = {} as Record<Field, string | null>;
  const said: Partial<Record<Field, string>> = {};

  for (const f of FIELD_NAMES) {
    const col = FIELDS[f].column;
    const v = m[col];
    // a title the pipeline filled in from the folder's name is not known
    const known = v != null && v !== "" && v !== "unknown" && (col !== "title" || col in sources);

    values[f] = known ? String(v) : null;
    if (known && sources[col] === "input") said[f] = String(v);
    else if (notGiven[col]) said[f] = notGiven[col] === "n/a" ? NA : UNKNOWN;
  }
  const facts = Object.fromEntries(
    FACTS.filter((k) => m[k] != null && !(Array.isArray(m[k]) && !m[k].length)).map((k) => [
      k,
      Array.isArray(m[k]) ? (k === "meyes_sections" ? m[k].length : m[k].join(", ")) : m[k],
    ]),
  );

  return {
    folder,
    store,
    values,
    said,
    unasked: FIELD_NAMES.filter((f) => values[f] === null && !said[f]),
    facts,
  };
}

export const UNKNOWN = "unknown";
export const NA = "N/A";

/** What the data says about itself, shown beside the person's answers
 * (index columns; meyes_sections shown as a count). */
const FACTS = [
  "technology", "assay", "segmentation_source", "sample_id", "meyes_sections",
  "panel_size", "n_obs", "n_transcripts", "mpp", "meyes_cell_type_levels", "meyes_cell_type_method",
];

/** A person's answer as written: a value, "unknown" or "N/A". */
function answer(v: string): string {
  const t = v.trim();

  if (/^(unknown|not sure|don'?t know|idk)$/i.test(t)) return UNKNOWN;
  if (/^(n\/?a|not applicable|skip|do not store|don'?t store)$/i.test(t))
    return NA;

  return t;
}

/**
 * Write what the person said into the store: their earlier answers are kept,
 * the given fields replace them, an empty or "unknown" answer removes one.
 * Runs build_metadata.py (it reads the table, about 40 s for 300,000 cells).
 */
export async function writeMetadata(
  path: string,
  given: Partial<Record<Field, string>>,
  onLine?: (line: string) => void,
): Promise<StoreMetadata> {
  const before = readMetadata(path);
  const said: Partial<Record<Field, string>> = { ...before.said };

  for (const [f, v] of Object.entries(given) as [Field, string | undefined][]) {
    if (v === undefined) continue;
    if (!v.trim()) delete said[f]; // "" takes an answer back: asked again
    else said[f] = answer(v);
  }
  const prepare = findPrepare();

  if (!prepare) throw new Error("MERFISHEYES's pipeline is not available here.");
  const script = join(dirname(prepare), "metadata", "build_metadata.py");
  const { python } = await pipelinePython(pipelineRequirements());
  const dir = mkdtempSync(join(tmpdir(), "merfisheyes-metadata-"));
  const file = join(dir, "metadata.json");

  try {
    writeFileSync(
      file,
      JSON.stringify(
        Object.fromEntries(Object.entries(said).map(([f, v]) => [FIELDS[f as Field].column, v])),
      ),
    );
    const { code, output } = await run(python, [script, before.folder, "--metadata", file], onLine);

    if (code !== 0)
      throw new Error(`The metadata was not written (exit ${code}):\n${output.slice(-6).join("\n")}`);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }

  return readMetadata(before.folder);
}

/** The metadata as the agent reads it: what is recorded, what is not, and
 * what to ask. */
export function describeMetadata(meta: StoreMetadata): string {
  const known = FIELD_NAMES.filter((f) => meta.values[f] !== null).map(
    (f) => `${f}: ${meta.values[f]}`,
  );
  const said = (a: string) => FIELD_NAMES.filter((f) => meta.said[f] === a);
  const facts = Object.entries(meta.facts).map(
    ([k, v]) => `${k === "meyes_sections" ? "sections" : k.replace(/^meyes_/, "")} ${v}`,
  );

  return [
    `Metadata of ${meta.store}:`,
    `- from the data itself: ${facts.length ? facts.join("; ") : "nothing yet (rebuilt on the next write)"}`,
    `- from the person: ${known.length ? known.join("; ") : "nothing yet"}`,
    ...(said(UNKNOWN).length ? [`- the person does not know: ${said(UNKNOWN).join(", ")}`] : []),
    ...(said(NA).length ? [`- N/A (does not apply or not to be stored): ${said(NA).join(", ")}`] : []),
    meta.unasked.length
      ? `- not asked yet: ${meta.unasked.map((f) => `${f} — ${FIELDS[f].ask}`).join("; ")}`
      : "- every field has an answer",
  ].join("\n");
}

/** What to tell the agent to do about the unknown fields. */
export function askForMetadata(meta: StoreMetadata): string {
  if (!meta.unasked.length) return "";

  return [
    `Not asked yet: ${meta.unasked.join(", ")}.`,
    ASK_PROTOCOL,
    ...meta.unasked.map((f) => `- ${f}: ${FIELDS[f].ask}`),
    `Record the answers with meyes_set_metadata, path="${meta.folder}", every field they answered (values, "unknown" and "N/A" alike).`,
  ].join("\n");
}

/** How the agent asks (the tools' descriptions and the guide say the same;
 * docs/specs/MCP-PROTOCOL.md §3.6). */
export const ASK_PROTOCOL = `Ask the person once, in one message, one line per field below. Each takes a value, "unknown" (they do not know) or "N/A" (does not apply, or they do not want it stored) — offer those two on every line. Put a guess you can support from what you saw (a folder name, MapMyCells' taxonomy) on its line, marked as a guess; record it only if they confirm. Never ask again for what they answered.`;

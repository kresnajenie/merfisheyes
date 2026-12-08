import type { McpServer } from "@modelcontextprotocol/server";

import * as z from "zod/v4";

import { resolve } from "node:path";

import { openBrowser } from "../auth.ts";
import { SITE } from "../config.ts";
import { text } from "../format.ts";
import { resumeWith, trackJob, waitFor } from "../local/analysis.ts";
import { SetupNeeded, setupMapMyCells, setupPipeline } from "../local/convert.ts";
import {
  askForMetadata,
  describeMetadata,
  type Field,
  FIELD_NAMES,
  FIELDS,
  readMetadata,
  writeMetadata,
} from "../local/metadata.ts";
import { local, openLink } from "../local/serve.ts";

/** The person's answers about their data (local/metadata.ts FIELDS). */
const metadataFields = Object.fromEntries(
  FIELD_NAMES.map((f) => [
    f,
    z
      .string()
      .max(f === "description" ? 2000 : 300)
      .optional()
      .describe(FIELDS[f].ask),
  ]),
) as Record<Field, z.ZodOptional<z.ZodString>>;

/**
 * meyes_open_local: a folder on the person's computer in the MERFISHEYES
 * viewer (MCP.md §0, pillar D1). The package serves it on 127.0.0.1 for as
 * long as this server runs; the browser reads it from there.
 */
type OpenArgs = {
  path: string;
  open?: boolean;
  output?: string;
  sets?: string[];
  labels_from?: string;
  mosaics?: string[];
  score?: number;
  decoded?: Record<string, string>;
  masks?: string;
  library?: string;
  raw_images?: number[];
  min_molecules?: number;
  strict?: boolean;
  cluster?: boolean;
  mapmycells?: { reference: string; species?: "mouse" | "human" };
  metadata?: Record<string, string>;
};

/** meyes_open_local's work: convert if needed (following, finishing or
 * resuming a conversion already under way), share, describe. Also how a
 * later session picks a conversion job up again (resumeWith). */
async function openAndDescribe(
  a: OpenArgs,
  onLine: (l: string) => void,
  onRunner: (dir: string) => void,
): Promise<Record<string, unknown>> {
  const raw = a.score !== undefined || a.sets !== undefined || a.min_molecules !== undefined;
  const options = {
    out: a.output,
    sets: a.sets,
    labelsFrom: a.labels_from,
    mosaics: a.mosaics,
    score: a.score,
    decoded: a.decoded,
    masks: a.masks,
    library: a.library,
    rawImages: a.raw_images,
    minMolecules: a.min_molecules,
    strict: a.strict,
    cluster: a.cluster ?? (raw ? true : undefined),
    mapmycells: a.mapmycells,
    onRunner,
  };

  try {
    const { share, converted } = await local.open(a.path, onLine, options);
    const link = openLink(share);
    const about = await metadataLines(converted, (a.metadata ?? {}) as never, onLine);

    if (a.open) openBrowser(link);

    return {
      text: [openedText(a.path, share.path, link, converted, Boolean(a.open)), ...about].join("\n"),
    };
  } catch (e) {
    if (e instanceof SetupNeeded) return { setup: e.message };
    throw e;
  }
}

resumeWith("convert", (tool, onLine, onRunner) =>
  openAndDescribe({ ...(tool as OpenArgs), open: false }, onLine, onRunner),
);

export function registerLocalTools(server: McpServer) {
  server.registerTool(
    "meyes_open_local",
    {
      title: "Open a folder from this computer in the viewer",
      description: `Open data on the person's own computer in the MERFISHEYES viewer without uploading it: served on 127.0.0.1 while this server runs.
Opens as it is: a SpatialData store (.zarr) or a folder holding one, a MERFISHEYES folder, an OME-Zarr image. Converts once into a store first (input never changed; reused until it or the options change): an .h5ad, a Xenium export, a MERSCOPE region, a Visium output, a molecule table, or a raw MERFISH run (meyes_raw_check first: it gives the questions and the answers' parameter names).
The first conversion needs a one-time setup: the answer says so — ask the person, call meyes_setup_converter on their yes, then this again.
A long conversion runs as a job that outlasts this conversation: the answer gives its id; follow it with meyes_job. Same options again resumes a stopped raw run. Ask where a large output goes (output).
Ask what the data does not record (title, organism, tissue, age, sex, genotype, condition, licence, DOI, description; "unknown" or "N/A" allowed) with the other questions and pass it as metadata.
Returns a link; open=true only when the person asked to open it now.
Examples: "show my sample in MERFISHEYES" -> path="/data/run1/sample.zarr"; "open the output folder" -> path="./out".`,
      inputSchema: z.strictObject({
        path: z
          .string()
          .min(1)
          .max(4096)
          .describe(
            "Folder or file (absolute, or relative to where this server started)",
          ),
        open: z
          .boolean()
          .default(false)
          .describe("Open a browser tab now (only when asked)"),
        output: z
          .string()
          .max(4096)
          .optional()
          .describe(
            "Where a conversion goes: a new or empty folder (default: a cache)",
          ),
        sets: z
          .array(z.string().min(1).max(100))
          .max(500)
          .optional()
          .describe(
            "Raw run: only these sets",
          ),
        labels_from: z
          .string()
          .max(4096)
          .optional()
          .describe(
            "Raw run: an .h5ad of it whose labels and embeddings join the cells by name",
          ),
        mosaics: z
          .array(z.string().min(1).max(200))
          .max(50)
          .optional()
          .describe(
            "Raw run: mosaic folders to place under the cells ([] none; default all)",
          ),
        score: z
          .number()
          .min(-50)
          .max(50)
          .optional()
          .describe(
            "Field run: the score cutoff (scoreA) chosen",
          ),
        decoded: z
          .record(z.string().max(20), z.string().min(1).max(1000))
          .optional()
          .describe(
            "Field run: set → decode folder chosen, for each set asked about",
          ),
        masks: z
          .string()
          .max(1000)
          .optional()
          .describe("Field run: the masks folder, or \"none\""),
        library: z.string().max(200).optional().describe("Field run: the library, when several"),
        raw_images: z
          .array(z.number().int().min(-20).max(20))
          .max(20)
          .optional()
          .describe(
            "Field run: raw-stack colours to image ([-1] DAPI, default; [] none)",
          ),
        min_molecules: z
          .number()
          .int()
          .min(0)
          .max(100000)
          .optional()
          .describe("Raw run: leave out cells with fewer molecules"),
        strict: z
          .boolean()
          .optional()
          .describe(
            "Field run: stop at the first field or set that cannot be read or placed (default: skip it, convert the rest, report it at the end)",
          ),
        cluster: z
          .boolean()
          .optional()
          .describe("Raw run: Leiden clusters with markers (default true)"),
        mapmycells: z
          .strictObject({
            reference: z.string().min(1).max(4096),
            species: z.enum(["mouse", "human"]).default("mouse"),
          })
          .optional()
          .describe(
            "Raw run: MapMyCells against the person's reference folder",
          ),
        metadata: z
          .strictObject(metadataFields)
          .optional()
          .describe(
            "What the person said about the data (only what they gave)",
          ),
      }),
      annotations: {
        readOnlyHint: true,
        destructiveHint: false,
        idempotentHint: true,
        openWorldHint: false,
      },
    },
    async (args) => {
      const job = trackJob(
        "convert",
        JSON.stringify([resolve(args.path), { ...args, open: undefined, metadata: undefined }]),
        (onLine, onRunner) => openAndDescribe(args, onLine, onRunner),
        args,
      );
      await waitFor(job);
      if (job.status === "running")
        return text(
          [
            `Converting ${args.path} (job ${job.id}, ${Math.round((Date.now() - job.started) / 1000)} s so far).${job.progress ? ` Progress: ${job.progress}.` : ""} Last: ${job.lines.at(-1) ?? "starting"}.`,
            `It runs apart from this conversation and this app: closing them does not stop it, and any later session picks it up with meyes_job(id="${job.id}"). Tell the person it is converting and roughly how long it takes; then check with meyes_job for progress (a client that can wait in the background should do so and report each set as it finishes) — the link comes at the end.`,
          ].join("\n"),
        );
      if (job.status === "failed")
        return {
          isError: true,
          content: [
            {
              type: "text" as const,
              text: job.error ?? "The conversion failed.",
            },
          ],
        };

      return openedResult(job.result ?? {});
    },
  );

  server.registerTool(
    "meyes_set_metadata",
    {
      title: "Read or record what the person knows about their data",
      description: `Read or write what the person knows about a store MERFISHEYES prepared on this computer: title, organism, tissue, age, sex, genotype, condition, licence, DOI, description. Without fields: what is recorded, unknown, and never asked. With fields: written into the store's root attributes (nothing else changes), earlier answers kept; "" takes one back. ~40 s per 300,000 cells (a long one is a job).
Ask once, one line per field not asked; each takes a value, "unknown" or "N/A" (offer both); a guess of yours is marked and recorded only if confirmed. Record every answer. Plain words (mouse, brain); age as written (P56); sex male, female or mixed sex; condition "normal" if healthy; licence an SPDX id.
Examples: "what does my store say about itself" -> path="/data/out"; "it's adult mouse brain, C57BL/6J" -> path="/data/out", organism="mouse", tissue="brain", age="adult", genotype="C57BL/6J".`,
      inputSchema: z.strictObject({
        path: z
          .string()
          .min(1)
          .max(4096)
          .describe("The prepared folder (or the .zarr store in it)"),
        ...metadataFields,
      }),
      annotations: {
        readOnlyHint: false,
        destructiveHint: false,
        idempotentHint: true,
        openWorldHint: false,
      },
    },
    async ({ path, ...fields }) => {
      try {
        const given = Object.fromEntries(
          Object.entries(fields).filter(([, v]) => v !== undefined),
        ) as Partial<Record<Field, string>>;

        if (!Object.keys(given).length) {
          const meta = readMetadata(path);

          return text(
            [describeMetadata(meta), "", askForMetadata(meta)].join("\n"),
          );
        }
        readMetadata(path); // refuse now, not in a job, a store not ours
        const job = trackJob("metadata", `metadata:${resolve(path)}`, async (onLine) => {
          const meta = await writeMetadata(path, given, onLine);

          return {
            text: [
              "Written into the store's metadata.",
              describeMetadata(meta),
              ...(meta.unasked.length
                ? [
                    `Not answered: ${meta.unasked.join(", ")}. The person was asked and left these out: do not ask again unless they bring it up.`,
                  ]
                : []),
            ].join("\n"),
          };
        });

        await waitFor(job);
        if (job.status === "running")
          return text(
            `Writing the metadata (job ${job.id}): call meyes_job with id="${job.id}".`,
          );
        if (job.status === "failed")
          return {
            isError: true,
            content: [
              { type: "text" as const, text: job.error ?? "Not written." },
            ],
          };

        return openedResult(job.result ?? {});
      } catch (e) {
        return {
          isError: true,
          content: [{ type: "text" as const, text: (e as Error).message }],
        };
      }
    },
  );

  server.registerTool(
    "meyes_setup_converter",
    {
      title: "Set up MERFISHEYES's converter (one-time download)",
      description: `The one-time setup that lets meyes_open_local convert raw data (.h5ad, Xenium, MERSCOPE, molecule tables) and runs the analysis tools (meyes_profile, meyes_niche, meyes_recluster, meyes_markers, meyes_save_analysis) and meyes_raw_check: downloads Python 3.12 and MERFISHEYES's pipeline packages (about 1.3 GB) into MERFISHEYES's own folder, plus uv (about 15 MB, from its official release, checksum verified) if the computer has none. Nothing is installed system-wide. Takes a minute or two.
Call it ONLY after the person has agreed to the download (meyes_open_local says when it is needed and what it downloads). Does nothing if the setup is already done.
mapmycells=true sets up MapMyCells' own Python instead (Python 3.11 and the Allen Institute's cell_type_mapper, about 900 MB) — only after the person agreed to that (meyes_mapmycells says when it is needed).`,
      inputSchema: z.strictObject({
        mapmycells: z
          .boolean()
          .default(false)
          .describe("Set up MapMyCells' environment (not the pipeline's)"),
      }),
      annotations: {
        readOnlyHint: false,
        destructiveHint: false,
        idempotentHint: true,
        openWorldHint: true,
      },
    },
    async ({ mapmycells }) => {
      try {
        const lines: string[] = [];
        const started = Date.now();

        if (mapmycells) {
          const py = await setupMapMyCells((l) => lines.push(l));

          return text(
            `MapMyCells is ready (${Math.round((Date.now() - started) / 1000)} s; Python at ${py}). Call meyes_mapmycells again.`,
          );
        }
        const python = await setupPipeline((l) => lines.push(l));

        return text(
          `MERFISHEYES's converter is ready (${Math.round((Date.now() - started) / 1000)} s; Python at ${python}). Call meyes_open_local again to convert and open the data.`,
        );
      } catch (e) {
        return {
          isError: true,
          content: [{ type: "text" as const, text: (e as Error).message }],
        };
      }
    },
  );
}

/** After a conversion: the person's answers written into the store, then
 * what it records and, after a new conversion, what to ask for (a reused one
 * was asked about already). Nothing for a store opened as it is (its
 * metadata is its producer's; meyes_set_metadata reads a prepared one). */
async function metadataLines(
  converted: { folder: string; reused: boolean } | null,
  given: Partial<Record<Field, string>>,
  onLine: (l: string) => void,
): Promise<string[]> {
  if (!converted) return [];
  try {
    const meta = Object.values(given).some((v) => v !== undefined)
      ? await writeMetadata(converted.folder, given, onLine)
      : readMetadata(converted.folder);

    return [
      "",
      describeMetadata(meta),
      converted.reused ? "" : askForMetadata(meta),
    ].filter((l, i) => i === 0 || l);
  } catch (e) {
    return ["", `The metadata was not read or written: ${(e as Error).message}`];
  }
}

/** What meyes_open_local (or meyes_job, for a conversion that ran long)
 * answers once the folder is served. */
export function openedResult(result: Record<string, unknown>) {
  if (typeof result.setup === "string")
    return text(
      [
        `Not converted yet. ${result.setup}`,
        "",
        "Ask the person whether that download is OK. Only if they agree, call meyes_setup_converter, then call meyes_open_local again with the same path.",
      ].join("\n"),
    );

  return text(String(result.text ?? ""));
}

function openedText(
  path: string,
  served: string,
  link: string,
  converted: {
    reused: boolean;
    folder: string;
    seconds: number;
    kept?: { work: string; gb: number } | null;
    leftOut?: Record<string, string>;
    fieldsSkipped?: Record<string, string[]>;
    flagged?: Record<string, string>;
    notDone?: Record<string, string>;
  } | null,
  open: boolean,
): string {
  return [
    ...(converted
      ? [
          converted.reused
            ? `${path} was converted before and has not changed since: reusing ${converted.folder}.`
            : `Converted ${path} with MERFISHEYES's pipeline in ${Math.round(converted.seconds)} s into ${converted.folder} (the input is unchanged). The conversion validated the store: there is nothing to check by hand.`,
          ...(converted.leftOut
            ? [
                `Left out (the conversion went on without them; tell the person each and why): ${Object.entries(converted.leftOut)
                  .map(([k, why]) => `set ${k} — ${why}`)
                  .join("; ")}. The same call again, into the same output, tries only these sets (the others are reused) and writes the store again.`,
              ]
            : []),
          ...(converted.flagged
            ? [
                `Converted with a caveat (tell the person; show them in the view): ${Object.entries(converted.flagged)
                  .map(([k, why]) => `set ${k} — ${why}`)
                  .join("; ")}.`,
              ]
            : []),
          ...(converted.notDone?.mapmycells
            ? [
                `Cell types were not mapped (the store was written without them; tell the person why): ${converted.notDone.mapmycells}. meyes_mapmycells runs MapMyCells on this store once that is fixed.`,
              ]
            : []),
          ...(converted.fieldsSkipped
            ? [
                `Fields skipped, their decoded files cannot be read (holes one field wide; tell the person): ${Object.entries(converted.fieldsSkipped)
                  .map(([k, f]) => `set ${k}: ${f.join(", ")}`)
                  .join("; ")}. Once they are decoded again, the same call rebuilds only those sets.`,
              ]
            : []),
          ...(converted.kept && !converted.reused
            ? [
                `Its work files ${converted.kept.work} (${converted.kept.gb} GB) are kept: adding sets, or redoing ones left out, builds only those from them. Ask the person whether they are done with this run (then meyes_job with tidy="${converted.folder}" deletes them; more sets later means building every set again) or still reprocessing it (keep them).${converted.leftOut ? " Sets were left out: keeping them is what lets those be added without building everything again." : ""}`,
              ]
            : []),
        ]
      : []),
    `Serving ${served} from this computer (nothing is uploaded; only while this MCP server runs).`,
    "",
    link,
    "",
    open
      ? "Opened in a browser tab. If none opened, give the person the link."
      : "Give the person this link; it was not opened.",
    local.viewerDir
      ? "The viewer runs from this computer too (the standalone viewer): nothing goes to the internet."
      : `In Chrome, the first time: allow ${new URL(SITE).host} to reach apps on this device when it asks, or the viewer cannot read the folder.`,
  ].join("\n");
}

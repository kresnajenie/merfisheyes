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
import { downloadReference, referenceGb } from "../local/reference.ts";
import { ConversionNeeded, local, openLink, type Share } from "../local/serve.ts";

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
  convert?: boolean;
  output?: string;
  sets?: string[];
  labels_from?: string;
  mosaics?: string[];
  score?: number;
  final_spots?: string;
  also?: string[];
  keep_z?: boolean;
  add_images?: boolean;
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

/** meyes_open_local's work: show the data as it is (a browser preview of
 * raw data), or convert it when asked (following, finishing or resuming a
 * conversion already under way); share, describe. Also how a
 * later session picks a conversion job up again (resumeWith). */
async function openAndDescribe(
  a: OpenArgs,
  onLine: (l: string) => void,
  onRunner: (dir: string) => void,
): Promise<Record<string, unknown>> {
  const raw = a.score !== undefined || a.sets !== undefined || a.min_molecules !== undefined || a.final_spots !== undefined;
  // converting is asked for, or implied by what only a conversion takes:
  // a raw run's answers, an output folder, MapMyCells
  const convert = a.convert ?? (raw || a.output !== undefined || a.mapmycells !== undefined);
  const options = {
    convert,
    out: a.output,
    sets: a.sets,
    labelsFrom: a.labels_from,
    mosaics: a.mosaics,
    score: a.score,
    finalSpots: a.final_spots,
    also: a.also,
    keepZ: a.keep_z,
    addImages: a.add_images,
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
      text: [openedText(a.path, share, link, converted, Boolean(a.open)), ...about].join("\n"),
    };
  } catch (e) {
    if (e instanceof SetupNeeded) return { setup: e.message };
    if (e instanceof ConversionNeeded) return { needs: e.message };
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
      description: "Open data on this computer in the MERFISHEYES viewer, without uploading or converting it. A store or MERFISHEYES folder opens as it is; an .h5ad, a Xenium export, a MERSCOPE region or a molecule table is previewed as it is, read by the browser as a file dropped on the site. Converting into a store (convert=true) happens only when the person asks: it adds what a preview lacks (molecules streamed by view, images, outlines, the analysis tools, a dataset to save), and Visium and raw MERFISH runs need it to be shown at all. The input is never changed.",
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
        convert: z
          .boolean()
          .optional()
          .describe(
            "Convert into a store with MERFISHEYES's pipeline: only when the person asked (a raw run's answers, output or mapmycells imply it)",
          ),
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
            "Field run: the score cutoff (scoreA) chosen; final spots: a stricter cutoff, only if asked",
          ),
        final_spots: z
          .string()
          .min(1)
          .max(1000)
          .optional()
          .describe("Final spots: the version (folder) chosen, when the run holds several"),
        keep_z: z
          .boolean()
          .optional()
          .describe("Raw run: keep each molecule's z (3-D; suggested); default flat"),
        add_images: z
          .boolean()
          .optional()
          .describe(
            "A store converted from a raw run without images (output = its folder): place the run's mosaics into it (mosaics=[…] for only some); nothing else is rewritten",
          ),
        also: z
          .array(z.string().min(1).max(4096))
          .max(20)
          .optional()
          .describe("Raw run spread over several folders (shares): its other folders. The same folder on the shares beside path's is found without this"),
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
          .describe("Raw run's outlines: a field run's masks folder, a final-spots run's segmentation (the check names them), or \"none\""),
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
            ...workStarted(job.lines),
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
      description: "Read or record what the person knows about a store MERFISHEYES made on this computer (title, organism, tissue, age, sex, genotype, condition, licence, DOI, description). Writes only the store's metadata.",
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
    "meyes_get_reference",
    {
      title: "Download MapMyCells' reference (Allen Brain Cell Atlas)",
      description: `Download the Allen Institute's MapMyCells reference into a folder the person names (files land in <folder>/<species>/): mouse ${referenceGb("mouse")} GB, human ${referenceGb("human")} GB. Only when they have no reference of their own and said yes to the size; a download that stopped resumes.`,
      inputSchema: z.strictObject({
        species: z.array(z.enum(["mouse", "human"])).min(1).describe("Which taxonomies"),
        folder: z.string().min(1).max(4096).describe("Where it goes (absolute path the person chose)"),
      }),
      annotations: {
        readOnlyHint: false,
        destructiveHint: false,
        idempotentHint: true,
        openWorldHint: true,
      },
    },
    async ({ species, folder }) => {
      const where = resolve(folder);
      const job = trackJob(
        "reference",
        JSON.stringify([where, [...species].sort()]),
        async (onLine) => {
          const got = await downloadReference(where, species, onLine);

          return {
            ...got,
            next: `The reference is in ${got.folder}. MapMyCells takes it as mapmycells={reference: "${got.folder}", species} (meyes_open_local, meyes_mapmycells).`,
          };
        },
        { path: where, species },
      );

      await waitFor(job);
      if (job.status === "running")
        return text(
          `Downloading ${species.join(" and ")} into ${where} (job ${job.id}). Last: ${job.lines.at(-1) ?? "starting"}. It runs on while this conversation goes on; check with meyes_job(id="${job.id}").`,
        );
      if (job.status === "failed")
        return { isError: true, content: [{ type: "text" as const, text: job.error ?? "The download failed." }] };

      return text(String((job.result as { next?: string } | undefined)?.next ?? `Downloaded into ${where}.`));
    },
  );

  server.registerTool(
    "meyes_setup_converter",
    {
      title: "Set up MERFISHEYES's converter (one-time download)",
      description: "One-time download of MERFISHEYES's own Python and pipeline (about 1.3 GB), or with mapmycells=true MapMyCells' (about 900 MB), into MERFISHEYES's own folder. Only after the person agrees.",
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

/** A raw run's conversion has started: where its work folder is being built
 * (prepare.py says "… the baseline shape in <work>"), and the short
 * explanation the person gets. Nothing until that line is out. */
export function workStarted(lines: string[]): string[] {
  const work = lines.map((l) => /the baseline shape in (\S.*)$/.exec(l)?.[1]).find(Boolean);

  return work
    ? [
        `Its work folder is ${work}. Tell the person, in a sentence or two: it holds the run rebuilt per set, so converting again (more sets, other answers, adding images) does not read the whole run again; it ends up larger than the store (every molecule, blanks too, uncompressed so it can be read in place); it is not part of the dataset (opening or uploading the output folder skips it); and once they are done reprocessing the run, you can delete it for them.`,
      ]
    : [];
}

/** What meyes_open_local (or meyes_job, for a conversion that ran long)
 * answers once the folder is served. */
const PREVIEW_NAMES = {
  h5ad: "an .h5ad",
  xenium: "a Xenium export: its cells",
  merscope: "a MERSCOPE region: its cells",
  molecules: "a molecule table",
} as const;

export function openedResult(result: Record<string, unknown>) {
  if (typeof result.needs === "string")
    return text(
      [
        `Not opened. ${result.needs}`,
        "",
        "Tell the person, and ask whether to convert it: MERFISHEYES's pipeline runs on this computer, the input is never changed, and it can take a while for a large dataset (a raw MERFISH run: meyes_raw_check first, for the questions to ask). Only if they agree, call meyes_open_local again with convert=true.",
      ].join("\n"),
    );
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
  share: Share,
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
    report?: { verdict: string; warnings: string[]; page: string } | null;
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
          ...(converted.report && !converted.reused
            ? [
                converted.report.verdict === "ok"
                  ? `Its conversion report, ${converted.report.page}, raised no warning: cells, outlines, molecules, fields and images line up within its limits. Tell the person, and that the page holds every number (per set, per image round, the thresholds used).`
                  : `Its conversion report, ${converted.report.page}, raised ${converted.report.warnings.length} warning(s) — tell the person each, in plain words, and point them to the page (every number per set and per image round, and the thresholds used): ${converted.report.warnings.join("; ")}.`,
              ]
            : []),
          ...(converted.kept && !converted.reused
            ? [
                `Its work files ${converted.kept.work} (${converted.kept.gb} GB) are kept: adding sets, or redoing ones left out, builds only those from them. Ask the person whether they are done with this run (then meyes_job with tidy="${converted.folder}" deletes them; more sets later means building every set again) or still reprocessing it (keep them).${converted.leftOut ? " Sets were left out: keeping them is what lets those be added without building everything again." : ""}`,
              ]
            : []),
        ]
      : []),
    ...(share.preview
      ? [
          `Previewing ${path} as it is (${PREVIEW_NAMES[share.preview]}): the viewer reads it in the browser, as a file dropped on the site; nothing was converted. A large file takes a while to read, and the browser's memory bounds how large, as for a file dropped on the site. If the tab shows an error or the view never opens (meyes_view_state says it is not open), it was too large to preview: offer to convert it. Otherwise drive the view as usual. If the person wants what only a converted store gives (molecules streamed by view, images, cell outlines, the analysis tools: markers, niches, reclustering, MapMyCells; a dataset ready to save), offer to convert it, and only on their yes call meyes_open_local again with convert=true.`,
        ]
      : []),
    `Serving ${share.path} from this computer (nothing is uploaded; only while this MCP server runs).`,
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

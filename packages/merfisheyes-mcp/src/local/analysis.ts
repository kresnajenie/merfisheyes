import { createHash, randomBytes } from "node:crypto";
import { existsSync, mkdirSync, readFileSync, readdirSync, writeFileSync } from "node:fs";
import { basename, dirname, join } from "node:path";

import { parquetReadObjects } from "hyparquet";
import { compressors } from "hyparquet-compressors";

import {
  cacheRoot,
  findPrepare,
  follow,
  MANAGED,
  PIPELINE_MISSING,
  pipelinePython,
  runnerState,
  startDetached,
  stopDetached,
} from "./convert.ts";
import { local, type OpenedDataset } from "./serve.ts";

/**
 * Analysis steps on an open dataset (MCP.md pillar D, tier 2): each runs
 * scripts/meyes_analysis.py in MERFISHEYES's own Python (the one the
 * converter set up, with the person's yes) as a background job, so a long
 * step outlives a tool call: a tool waits a while, then hands back the job
 * for meyes_job. Results go into a workspace per dataset — labels and
 * embeddings in the table's cell order — and into the open view at once; a
 * save writes them into a copy. The person's data is never changed.
 */

export type Step =
  | "profile"
  | "niche"
  | "recluster"
  | "markers"
  | "save"
  | "raw_check"
  | "convert"
  | "metadata"
  | "mapmycells"
  | "reference";

export interface Job {
  id: string;
  step: Step;
  /** The open dataset the step works on; none for a raw run's check. */
  dataset?: OpenedDataset;
  status: "running" | "done" | "failed";
  started: number;
  lines: string[];
  result?: Record<string, unknown>;
  error?: string;
  /** What was shown in the open view afterwards (or why not). */
  shown?: string[];
  /** The plots to hand back as images (raw check); null: all. */
  want?: string[] | null;
  /** What the job is for (an input and its options): one at a time. */
  key?: string;
  /** The folder of its detached step (scripts/meyes_job.py): status and log. */
  runner?: string;
  /** The step's latest "progress:" line: sets done, time left, measured as it goes. */
  progress?: string;
  done: Promise<void>;
}

const jobs = new Map<string, Job>();

/**
 * Jobs outlive this server (MCP-PROTOCOL §3.6): each has a record on disk,
 * jobs/<id>/job.json, and its step runs apart (startDetached), so a later
 * session — after the app, the server or the computer restarted — finds it
 * by id, follows it, finishes it or resumes it.
 */
export function jobsRoot(): string {
  return join(dirname(cacheRoot()), "jobs");
}

interface JobRecord {
  id: string;
  step: Step;
  key?: string;
  started: number;
  runner?: string;
  /** An analysis step's result file. */
  out?: string;
  want?: string[] | null;
  /** What a tool needs to pick the job up again (a conversion's arguments). */
  tool?: Record<string, unknown>;
  /** What it works on, for the list. */
  what?: string;
}

function saveRecord(r: JobRecord): void {
  const dir = join(jobsRoot(), r.id);

  mkdirSync(dir, { recursive: true });
  writeFileSync(join(dir, "job.json"), JSON.stringify(r, null, 1));
}

function readRecord(id: string): JobRecord | null {
  try {
    return JSON.parse(readFileSync(join(jobsRoot(), id, "job.json"), "utf8"));
  } catch {
    return null;
  }
}

/** How a step's job is picked up again from its record (conversions: the tool
 * calls convert() again, which follows, finishes or resumes it). */
const resumers = new Map<Step, (tool: Record<string, unknown>, onLine: (l: string) => void, onRunner: (d: string) => void) => Promise<Record<string, unknown>>>();

export function resumeWith(
  step: Step,
  fn: (tool: Record<string, unknown>, onLine: (l: string) => void, onRunner: (d: string) => void) => Promise<Record<string, unknown>>,
): void {
  resumers.set(step, fn);
}

/** How long a tool waits for its step before handing back the job (a
 * client may cut a tool call off after a few minutes). */
export const WAIT_MS = Number(process.env.MERFISHEYES_JOB_WAIT_MS || 45_000);

/** The workspace of a dataset (labels, embeddings, figures, MapMyCells'
 * answers): in the .merfisheyes/ folder of an output MERFISHEYES converted
 * (kept with the dataset, gone with it), else in the cache — a store
 * opened from elsewhere, maybe someone else's, is never written beside. A
 * workspace made in the cache before stays there. */
export function workspaceFor(d: OpenedDataset): string {
  const id = createHash("sha256").update(d.store).digest("hex").slice(0, 10);
  const name = basename(d.store).replace(/\.zarr$/, "");
  const cached = join(dirname(cacheRoot()), "analysis", `${name}-${id}`);
  const folder = d.store.endsWith(".zarr") ? dirname(d.store) : d.store;
  const managed = join(folder, MANAGED);

  return !existsSync(cached) && existsSync(managed) ? join(managed, "analysis", name) : cached;
}

/** A script of MERFISHEYES's pipeline, beside prepare.py. */
function script(name = "meyes_analysis.py"): string {
  const prepare = findPrepare();
  const s = prepare ? join(dirname(prepare), name) : null;

  if (!s || !existsSync(s))
    throw new Error(PIPELINE_MISSING);

  return s;
}

/** Start a step on the open dataset; the job is returned at once, its
 * `done` settles later. */
export async function startStep(
  step: Step,
  args: Record<string, unknown>,
  dataset: OpenedDataset,
): Promise<Job> {
  const py = script();
  const work = workspaceFor(dataset);

  return startJob(step, args, work, dataset, (a, o) => [
    py,
    step,
    "--store",
    dataset.store,
    "--work",
    work,
    "--args",
    a,
    "--out",
    o,
  ]);
}

/**
 * Check a raw MERFISH run folder (RAW-MERFISH.md step 1): summary, flags and
 * plots from scripts/raw_merfish.py, written to a workspace of its own. The
 * run is only read.
 */
export async function startRawCheck(
  folder: string,
  args: Record<string, unknown>,
): Promise<Job> {
  const py = script("raw_merfish.py");
  const id = createHash("sha256").update(folder).digest("hex").slice(0, 10);
  const work = join(
    dirname(cacheRoot()),
    "raw-check",
    `${basename(folder.replace(/[\\/]+$/, "")) || "run"}-${id}`,
  );

  return startJob("raw_check", args, work, undefined, (a, o) => [
    py,
    "check",
    "--run",
    folder,
    "--work",
    work,
    "--args",
    a,
    "--out",
    o,
  ]);
}

async function startJob(
  step: Step,
  args: Record<string, unknown>,
  work: string,
  dataset: OpenedDataset | undefined,
  argv: (argsFile: string, outFile: string) => string[],
): Promise<Job> {
  // throws SetupNeeded before anything starts when Python is not set up
  const { python } = await pipelinePython(
    join(dirname(script()), "requirements.txt"),
  );
  const id = `${step}-${randomBytes(4).toString("hex")}`;
  const dir = join(jobsRoot(), id);

  mkdirSync(work, { recursive: true });
  const runner = join(dir, "run");
  const argsFile = join(dir, "args.json");
  const outFile = join(dir, "out.json");

  mkdirSync(dir, { recursive: true });
  writeFileSync(argsFile, JSON.stringify(args));
  const job = {
    id,
    step,
    dataset,
    status: "running",
    started: Date.now(),
    lines: [],
    runner,
  } as unknown as Job;

  startDetached(runner, python, argv(argsFile, outFile), 0, step.replace("_", " "));
  saveRecord({ id, step, started: job.started, runner, out: outFile, what: dataset?.store ?? String(args.run ?? "") });
  job.done = settle(job, outFile);
  jobs.set(id, job);

  return job;
}

/** Follow a detached analysis step to its end and take its result. */
function settle(job: Job, outFile: string): Promise<void> {
  return follow(job.runner!, (l) => {
    if (/warning|warn\(/i.test(l)) return;
    if (l.startsWith("progress:")) job.progress = l.slice(9).trim();
    job.lines.push(l);
    if (job.lines.length > 200) job.lines.splice(0, 100);
  }).then(
    async ({ code, state }) => {
      if (code === 0 && existsSync(outFile)) {
        job.result = JSON.parse(readFileSync(outFile, "utf8"));
        job.status = "done";
        job.shown = job.dataset
          ? await showInView(job).catch((e) => [
              `Not shown in the open view: ${(e as Error).message}`,
            ])
          : [];
      } else {
        job.status = "failed";
        job.error =
          state === "stopped"
            ? "The step was stopped (or the computer restarted) before it ended: run it again."
            : job.lines
                .filter((l) => l.startsWith("ERROR: "))
                .map((l) => l.slice(7))
                .join(" ") ||
              `The step stopped (exit ${code}): ${job.lines.slice(-6).join(" | ")}`;
      }
    },
    (e) => {
      job.status = "failed";
      job.error = (e as Error).message;
    },
  );
}

/**
 * Any long piece of work as a job (a conversion): its lines are kept for
 * progress, its result is what `work` resolves to. A job under the same
 * `key` that is still running is returned instead of starting another.
 */
export function trackJob(
  step: Step,
  key: string,
  work: (onLine: (l: string) => void, onRunner: (dir: string) => void) => Promise<Record<string, unknown>>,
  tool?: Record<string, unknown>,
  id?: string,
): Job {
  const running = [...jobs.values()].find(
    (j) => j.key === key && j.status === "running",
  );

  if (running) return running;
  const job = {
    id: id ?? `${step}-${randomBytes(4).toString("hex")}`,
    step,
    key,
    status: "running",
    started: Date.now(),
    lines: [],
  } as unknown as Job;
  const record: JobRecord = {
    id: job.id,
    step,
    key,
    started: job.started,
    tool,
    what: typeof tool?.path === "string" ? tool.path : undefined,
  };

  if (tool) saveRecord(record);
  const onLine = (l: string) => {
    if (/warning|warn\(/i.test(l)) return;
    if (l.startsWith("progress:")) job.progress = l.slice(9).trim();
    job.lines.push(l);
    if (job.lines.length > 200) job.lines.splice(0, 100);
  };
  const onRunner = (dir: string) => {
    job.runner = dir;
    if (tool) saveRecord({ ...record, runner: dir });
  };

  job.done = work(onLine, onRunner).then(
    (result) => {
      job.result = result;
      job.status = "done";
    },
    (e) => {
      job.status = "failed";
      job.error = (e as Error).message;
    },
  );
  jobs.set(job.id, job);

  return job;
}

/** Wait for a job up to `ms`; returns it either way. */
export async function waitFor(job: Job, ms = WAIT_MS): Promise<Job> {
  await Promise.race([job.done, new Promise((r) => setTimeout(r, ms))]);

  return job;
}

/** A job by id: this server's, else one a server before it started (from its
 * record on disk: followed if it still runs, finished if it ended, resumed
 * if it was stopped). */
export function jobById(id: string): Job {
  const job = jobs.get(id);

  if (job) return job;
  const r = /^[\w-]+$/.test(id) ? readRecord(id) : null;

  if (!r)
    throw new Error(`No job "${id}" on this computer: meyes_job without an id lists them.`);
  if (r.tool) {
    const resume = resumers.get(r.step);

    if (!resume) throw new Error(`Job "${id}" (${r.step}) cannot be picked up again: run the step again.`);

    return trackJob(r.step, r.key ?? id, (onLine, onRunner) => resume(r.tool!, onLine, onRunner), r.tool, id);
  }
  const back = {
    id,
    step: r.step,
    status: "running",
    started: r.started,
    lines: [],
    runner: r.runner,
    want: r.want,
  } as unknown as Job;

  back.done = settle(back, r.out ?? join(jobsRoot(), id, "out.json"));
  jobs.set(id, back);

  return back;
}

/** Stop a job's detached step. */
export function stopJob(id: string): string {
  const job = jobs.get(id);
  const runner = job?.runner ?? readRecord(id)?.runner;

  if (!runner) return `Job "${id}" has no step running apart that could be stopped.`;

  return stopDetached(runner)
    ? `Stopping job ${id}. What it wrote is kept: a conversion resumes when it is asked for again with the same options.`
    : `Job ${id} is not running.`;
}

/** The jobs on this computer, latest first: what each works on and how it stands. */
export function listJobs(limit = 15): string[] {
  let ids: string[] = [];

  try {
    ids = readdirSync(jobsRoot());
  } catch {
    /* none yet */
  }
  const records = ids
    .map((i) => readRecord(i))
    .filter((r): r is JobRecord => r !== null)
    .sort((a, b) => b.started - a.started)
    .slice(0, limit);

  return records.map((r) => {
    const mem = jobs.get(r.id);
    const st = r.runner ? runnerState(r.runner) : null;
    const state = mem?.status ?? (st ? (st.state === "done" ? "done" : st.state) : "unknown");
    const last = mem?.lines.at(-1) ?? (r.runner ? lastLine(r.runner) : "");
    const progress = mem?.progress ?? (r.runner ? lastLine(r.runner, "progress:") : "");

    return `${r.id} — ${r.step}${r.what ? ` of ${r.what}` : ""}: ${state}, started ${new Date(r.started).toLocaleString()}${progress && state === "running" ? `; ${progress}` : ""}${last ? `; last: ${last}` : ""}`;
  });
}

/** The log's last line, or its last line starting with `prefix` (without it). */
function lastLine(runner: string, prefix?: string): string {
  try {
    const t = readFileSync(join(runner, "log.txt"), "utf8").trimEnd().split("\n");
    const l = prefix ? [...t].reverse().find((x) => x.startsWith(prefix))?.slice(prefix.length).trim() : t.at(-1);

    return l?.slice(0, 300) ?? "";
  } catch {
    return "";
  }
}

/** A float32 .npy (as numpy saves it) as rows of [x, y], NaN kept. */
export function readNpy2(file: string): ([number, number] | null)[] {
  const b = readFileSync(file);
  const major = b[6];
  const headerLen = major === 1 ? b.readUInt16LE(8) : b.readUInt32LE(8);
  const start = (major === 1 ? 10 : 12) + headerLen;
  const header = b.subarray(major === 1 ? 10 : 12, start).toString("latin1");

  if (
    !/'descr':\s*'<f4'/.test(header) ||
    /'fortran_order':\s*True/.test(header)
  )
    throw new Error(`Unexpected array layout in ${file}: ${header}`);
  const f = new Float32Array(
    b.buffer.slice(b.byteOffset + start, b.byteOffset + b.length),
  );
  const out: ([number, number] | null)[] = [];

  for (let i = 0; i + 1 < f.length; i += 2)
    out.push(
      Number.isFinite(f[i]) && Number.isFinite(f[i + 1])
        ? [f[i], f[i + 1]]
        : null,
    );

  return out;
}

async function readObs(file: string, name: string): Promise<string[]> {
  const b = readFileSync(file);
  const rows = (await parquetReadObjects({
    file: b.buffer.slice(b.byteOffset, b.byteOffset + b.length),
    columns: [name],
    compressors,
  })) as Record<string, unknown>[];

  return rows.map((r) => String(r[name] ?? ""));
}

/**
 * Put a step's new labels and embedding into the open view, when the view
 * shows this dataset: the person sees them at once, and the agent can
 * colour by them and picture them. Returns what was shown.
 */
async function showInView(job: Job): Promise<string[]> {
  const r = job.result ?? {};

  if (!job.dataset) return [];
  const work = workspaceFor(job.dataset);
  const obs: string[] = [];
  const obsm: string[] = [];

  if (job.step === "niche") obs.push(String(r.column));
  if (job.step === "recluster") {
    for (const c of (r.clusterings ?? []) as { column: string }[])
      obs.push(c.column);
    obsm.push(String(r.embedding));
  }
  if (job.step === "mapmycells")
    for (const c of (r.columns ?? []) as string[])
      if (c.endsWith("_name")) obs.push(c);
  if (!obs.length && !obsm.length) return [];
  if (!local.viewOpen)
    return [
      "No view is open: the results are in the workspace and go into a saved copy",
    ];
  const state = await local.command<{ opened?: string }>("state", {}, 120_000);

  if (state.opened !== job.dataset.share.url)
    return [
      "The open view shows another dataset: open this one to see the results.",
    ];
  const shown: string[] = [];

  if (obs.length) {
    const columns = [];

    for (const name of obs)
      columns.push({
        name,
        values: await readObs(join(work, `obs__${name}.parquet`), name),
      });
    await local.command(
      "add_column",
      { columns, replace: true, color_by: job.step === "niche" || job.step === "mapmycells" },
      120_000,
    );
    shown.push(...obs);
  }
  for (const name of obsm) {
    const short = name.replace(/^X_/, "");

    await local.command(
      "add_embedding",
      {
        name: short,
        coords: readNpy2(join(work, `obsm__${name}.npy`)),
        replace: true,
      },
      120_000,
    );
    shown.push(short);
  }

  return shown;
}

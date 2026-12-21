import { spawn } from "node:child_process";
import { createHash } from "node:crypto";
import {
  closeSync,
  existsSync,
  mkdirSync,
  openSync,
  readFileSync,
  readSync,
  readdirSync,
  renameSync,
  rmSync,
  statSync,
  writeFileSync,
} from "node:fs";
import { homedir, release } from "node:os";
import { basename, dirname, join, resolve, sep } from "node:path";
import { fileURLToPath } from "node:url";

/**
 * D1b, first part (MCP.md pillar D): data the viewer cannot read as it is —
 * an .h5ad, a Xenium export, a MERSCOPE region, a molecule table — is
 * converted once by MERFISHEYES's own pipeline (`scripts/prepare.py`, the
 * same the server runs) into a SpatialData store in a cache folder, and that
 * store is opened. The input is never changed. A conversion is reused until
 * the input changes.
 */

/** Can the viewer open this folder as it is? (A store, a folder holding
 * one, a MERFISHEYES folder.) */
export function viewable(path: string): boolean {
  if (!existsSync(path) || !statSync(path).isDirectory()) return false;
  const has = (f: string) => existsSync(join(path, f));

  if (
    has("zarr.json") ||
    has(".zattrs") ||
    has("manifest.json") ||
    has("manifest.json.gz") ||
    has("mapping.json")
  )
    return true;

  return readdirSync(path, { withFileTypes: true }).some(
    (d) =>
      d.isDirectory() &&
      d.name.endsWith(".zarr") &&
      existsSync(join(path, d.name, "zarr.json")),
  );
}

/** Where converted stores are kept: MERFISHEYES_CACHE, else the platform's
 * cache folder. */
export function cacheRoot(): string {
  if (process.env.MERFISHEYES_CACHE)
    return resolve(process.env.MERFISHEYES_CACHE);
  const base =
    process.platform === "win32"
      ? process.env.LOCALAPPDATA || join(homedir(), "AppData", "Local")
      : process.platform === "darwin"
        ? join(homedir(), "Library", "Caches")
        : process.env.XDG_CACHE_HOME || join(homedir(), ".cache");

  return join(base, "merfisheyes", "converted");
}

/** What an agent is told when the pipeline is not inside this install: the
 * extension carries it; the person hears it first (MCP-PROTOCOL.md §3.6). */
export const PIPELINE_MISSING = "This MERFISHEYES install lacks its own pipeline (it ships inside the extension): updating or reinstalling the MERFISHEYES extension restores it. Tell the person, and ask before trying another way.";

/** The pipeline's scripts: MERFISHEYES_SCRIPTS_DIR, the copy the npm
 * package carries (`python/scripts`), or the repository's `scripts/`. */
export function findPrepare(): string | null {
  const candidates = [
    process.env.MERFISHEYES_SCRIPTS_DIR &&
      resolve(process.env.MERFISHEYES_SCRIPTS_DIR),
    // src/local or dist/local → the package's python/scripts
    fileURLToPath(new URL("../../python/scripts", import.meta.url)),
    // → the repository's scripts/
    fileURLToPath(new URL("../../../../scripts", import.meta.url)),
  ].filter(Boolean) as string[];
  const dir = candidates.find((d) => existsSync(join(d, "prepare.py")));

  return dir ? join(dir, "prepare.py") : null;
}

/** What identifies the input's current contents: size and modification
 * time of the file, or of a folder and everything one level inside it. */
function fingerprint(path: string): string {
  const st = statSync(path);
  const parts = [`${st.size}:${st.mtimeMs}`];

  if (st.isDirectory())
    for (const name of readdirSync(path).sort()) {
      const s = statSync(join(path, name));

      parts.push(`${name}:${s.size}:${s.mtimeMs}`);
    }

  return createHash("sha256").update(parts.join("|")).digest("hex");
}

/** Run a program; every line it prints goes to `onLine`. Resolves with its
 * exit code and output; rejects only when it cannot be started. */
export function run(
  cmd: string,
  args: string[],
  onLine?: (line: string) => void,
): Promise<{ code: number; output: string[] }> {
  return new Promise((done, fail) => {
    const output: string[] = [];
    const child = spawn(cmd, args, { stdio: ["ignore", "pipe", "pipe"] });
    const take = (b: Buffer) =>
      b
        .toString()
        .split("\n")
        .filter(Boolean)
        .forEach((l) => {
          output.push(l);
          onLine?.(l);
        });

    child.stdout.on("data", take);
    child.stderr.on("data", take);
    child.on("error", fail);
    child.on("close", (c) => done({ code: c ?? 1, output }));
  });
}

/** A long step's state, written by scripts/meyes_job.py in its job folder. */
export interface RunnerStatus {
  state: "running" | "done" | "failed" | "stopped";
  pid: number;
  child?: number;
  started: number;
  ended?: number;
  code?: number;
}

export function readStatus(dir: string): RunnerStatus | null {
  try {
    return JSON.parse(readFileSync(join(dir, "status.json"), "utf8"));
  } catch {
    return null;
  }
}

/** Whether a process is still there (EPERM: there, another user's). */
export function alive(pid: number | undefined): boolean {
  if (!pid) return false;
  try {
    process.kill(pid, 0);

    return true;
  } catch (e) {
    return (e as NodeJS.ErrnoException).code === "EPERM";
  }
}

/** A runner's state as it is now: running only while its process is (a
 * machine restart leaves "running" behind). */
export function runnerState(dir: string): RunnerStatus | null {
  const st = readStatus(dir);

  return st?.state === "running" && !alive(st.pid) ? { ...st, state: "stopped" } : st;
}

/**
 * Start a long step apart from this server (scripts/meyes_job.py): its own
 * session, its output to `dir`/log.txt, its state to `dir`/status.json — so
 * it outlives this server, the app and the session (MCP-PROTOCOL §3.6), and
 * a later session follows it from the folder. `nice` lowers its priority on
 * a shared computer.
 */
export function startDetached(
  dir: string,
  python: string,
  args: string[],
  nice = 0,
  what?: string,
): void {
  const prepare = findPrepare();
  const runner = prepare ? join(dirname(prepare), "meyes_job.py") : null;

  if (!runner || !existsSync(runner)) throw new Error(PIPELINE_MISSING);
  // a step started again keeps what its earlier runs logged (why each one ended), in earlier.txt
  const read = (f: string) => (existsSync(join(dir, f)) ? readFileSync(join(dir, f), "utf8") : "");
  const before = read("earlier.txt");
  const last = read("log.txt");
  const was = runnerState(dir);

  rmSync(dir, { recursive: true, force: true });
  mkdirSync(dir, { recursive: true });
  if (before || last) {
    const when = was?.started ? new Date(was.started * 1000).toISOString() : "?";
    const how = `${was?.state ?? "?"}${was?.code !== undefined ? `, exit ${was.code}` : ""}`;

    writeFileSync(
      join(dir, "earlier.txt"),
      before + (last ? `=== a run started ${when} (${how}) ===\n${last}\n` : ""),
    );
  }
  const child = spawn(
    python,
    [runner, dir, ...(nice ? ["--nice", String(nice)] : []), ...(what ? ["--what", what] : []), "--", python, ...args],
    {
      detached: true,
      stdio: "ignore",
      // one listing per raw run for every check and conversion (raw_merfish_fields._shared)
      env: { ...process.env, MERFISHEYES_RUN_CACHE: process.env.MERFISHEYES_RUN_CACHE ?? join(dirname(cacheRoot()), "runs") },
      windowsHide: true,
    },
  );

  child.on("error", () => {});
  child.unref();
}

/**
 * Follow a step started with startDetached: every new line of its log to
 * `onLine`, until it ends (or its process is gone). Resolves like run().
 */
export async function follow(
  dir: string,
  onLine?: (line: string) => void,
): Promise<{ code: number; output: string[]; state: RunnerStatus["state"] }> {
  const log = join(dir, "log.txt");
  const output: string[] = [];
  const t0 = Date.now();
  let offset = 0;
  let rest = "";
  const take = () => {
    if (!existsSync(log)) return;
    const size = statSync(log).size;

    if (size <= offset) return;
    const fd = openSync(log, "r");
    const buf = Buffer.alloc(size - offset);

    readSync(fd, buf, 0, buf.length, offset);
    closeSync(fd);
    offset = size;
    const lines = (rest + buf.toString()).split("\n");

    rest = lines.pop() ?? "";
    for (const l of lines.filter(Boolean)) {
      output.push(l);
      if (output.length > 400) output.splice(0, 200);
      onLine?.(l);
    }
  };

  for (;;) {
    take();
    const st = runnerState(dir);

    if (st && st.state !== "running") {
      take();
      if (rest) {
        output.push(rest);
        onLine?.(rest);
      }

      return { code: st.state === "stopped" ? -1 : (st.code ?? 1), output, state: st.state };
    }
    if (!st && Date.now() - t0 > 30_000)
      return { code: 1, output: [...output, "ERROR: the step did not start"], state: "failed" };
    await new Promise((r) => setTimeout(r, 1000));
  }
}

/** Stop a detached step (it says "stopped"; a conversion resumes when asked again). */
export function stopDetached(dir: string): boolean {
  const st = runnerState(dir);

  if (st?.state !== "running") return false;
  // the stop file works everywhere (Windows has no SIGTERM for the runner to
  // catch: killing it would leave the step running); a signal is quicker
  writeFileSync(join(dir, "stop"), "");
  if (process.platform !== "win32")
    try {
      process.kill(st.pid, "SIGTERM");
    } catch {
      /* the runner sees the stop file within a second */
    }

  return true;
}

/** The uv MERFISHEYES downloads when there is none (pinned; checksummed). */
export const UV_VERSION = "0.13.9";

/** The setup is not done and needs the person's yes: what it would
 * download, and where. */
export class SetupNeeded extends Error {
  readonly needsSetup = true;
}

/** Where MERFISHEYES keeps what it sets up for itself, beside the cache of
 * converted stores: its uv and its Python environment. */
const toolsRoot = () => dirname(cacheRoot());

/** uv: MERFISHEYES_UV, the one MERFISHEYES downloaded, `uv` on the PATH, or
 * where uv's installers put it — an app started from the Dock or Start menu
 * (Claude Desktop) does not see the PATH a terminal has. */
export async function findUv(): Promise<string | null> {
  const home = homedir();
  const exe = process.platform === "win32" ? "uv.exe" : "uv";
  const candidates = [
    process.env.MERFISHEYES_UV,
    join(toolsRoot(), `uv-${UV_VERSION}`, exe),
    "uv",
    join(home, ".local", "bin", exe),
    join(home, ".cargo", "bin", exe),
    "/opt/homebrew/bin/uv",
    "/usr/local/bin/uv",
  ].filter(Boolean) as string[];

  for (const uv of candidates) {
    if (/[\\/]/.test(uv) && !existsSync(uv)) continue;
    const ok = await run(uv, ["--version"]).then(
      (r) => r.code === 0,
      () => false,
    );

    if (ok) return uv;
  }

  return null;
}

/** The uv release asset for this computer. */
export function uvAsset(
  platform = process.platform,
  arch = process.arch,
): string | null {
  const cpu = arch === "arm64" ? "aarch64" : arch === "x64" ? "x86_64" : null;

  if (!cpu) return null;
  if (platform === "darwin") return `uv-${cpu}-apple-darwin.tar.gz`;
  if (platform === "linux") return `uv-${cpu}-unknown-linux-gnu.tar.gz`;
  if (platform === "win32") return `uv-${cpu}-pc-windows-msvc.zip`;

  return null;
}

/** Download uv (UV_VERSION, from its GitHub release, checksum verified)
 * into MERFISHEYES's own folder; nothing is installed system-wide. */
async function downloadUv(onLine?: (line: string) => void): Promise<string> {
  const asset = uvAsset();

  if (!asset)
    throw new Error(
      `MERFISHEYES cannot set up uv on ${process.platform}/${process.arch}; install uv yourself (https://docs.astral.sh/uv/).`,
    );
  // (MERFISHEYES_UV_RELEASE_URL: a stand-in release, for tests)
  const release =
    process.env.MERFISHEYES_UV_RELEASE_URL ||
    `https://github.com/astral-sh/uv/releases/download/${UV_VERSION}`;
  const base = `${release}/${asset}`;
  const dir = join(toolsRoot(), `uv-${UV_VERSION}`);
  const exe = join(dir, process.platform === "win32" ? "uv.exe" : "uv");

  onLine?.(`Downloading uv ${UV_VERSION} (about 15 MB)…`);
  const [archive, sum] = await Promise.all([
    fetch(base).then((r) => {
      if (!r.ok) throw new Error(`uv download answered HTTP ${r.status}`);

      return r.arrayBuffer();
    }),
    fetch(`${base}.sha256`).then((r) => r.text()),
  ]);
  const expected = sum.trim().split(/\s+/)[0];
  const got = createHash("sha256").update(Buffer.from(archive)).digest("hex");

  if (got !== expected)
    throw new Error(
      `The uv download did not match its published checksum; nothing was installed.`,
    );
  const work = `${dir}.tmp-${process.pid}`;

  rmSync(work, { recursive: true, force: true });
  mkdirSync(work, { recursive: true });
  const file = join(work, asset);

  writeFileSync(file, Buffer.from(archive));
  // tar reads .tar.gz everywhere and .zip on Windows 10+
  const untar = await run("tar", ["-xf", file, "-C", work]);

  if (untar.code !== 0)
    throw new Error(`Could not unpack uv: ${untar.output.slice(-3).join(" ")}`);
  const inner = join(work, asset.replace(/\.(tar\.gz|zip)$/, ""));
  const found = [join(inner, basename(exe)), join(work, basename(exe))].find(
    (f) => existsSync(f),
  );

  if (!found) throw new Error("The uv archive did not hold a uv program.");
  rmSync(dir, { recursive: true, force: true });
  mkdirSync(dir, { recursive: true });
  renameSync(found, exe);
  rmSync(work, { recursive: true, force: true });

  return exe;
}

/**
 * The pins this computer cannot install as they are, replaced: the
 * pipeline's requirements are locked on Linux (the server's), and a few
 * packages have no ready-made build for some Macs (llvmlite and numba for
 * Intel Macs; pyproj before macOS 15/14). `overrides/<platform>-<arch>.txt`,
 * applied with `uv pip install --override`; null where none is needed.
 */
export function overridesFile(
  platform: string = process.platform,
  arch: string = process.arch,
): string | null {
  const file = fileURLToPath(
    new URL(`../../overrides/${platform}-${arch}.txt`, import.meta.url),
  );

  return existsSync(file) ? file : null;
}

/** Below macOS 13 the pipeline's packages have no ready-made builds. */
export function unsupportedMac(
  platform: string = process.platform,
  darwinMajor = Number(release().split(".")[0]),
): boolean {
  // Darwin 22 = macOS 13 (Ventura)
  return platform === "darwin" && darwinMajor < 22;
}

/** MERFISHEYES's own Python environment for these requirements (and this
 * computer's overrides: a change to either builds a new one). */
function managedEnv(requirements: string) {
  const overrides = overridesFile();
  const pins = createHash("sha256")
    .update(readFileSync(requirements))
    .update(overrides ? readFileSync(overrides) : "")
    .digest("hex")
    .slice(0, 10);
  const env = join(toolsRoot(), `python-${pins}`);
  const python =
    process.platform === "win32"
      ? join(env, "Scripts", "python.exe")
      : join(env, "bin", "python");

  return { env, python, ready: existsSync(join(env, ".merfisheyes-ready")) };
}

/** MapMyCells' own environment: cell_type_mapper pins packages the pipeline has moved past
 * (scipy<1.15 …), so it cannot share MERFISHEYES's Python. Built from
 * requirements-mapmycells.txt (+ its overrides) beside prepare.py, only when the person
 * asks for MapMyCells and agrees. */
function mapmycellsEnv() {
  const prepare = findPrepare();

  if (!prepare) throw new Error(PIPELINE_MISSING);
  const dir = dirname(prepare);
  const req = join(dir, "requirements-mapmycells.txt");
  const over = join(dir, "requirements-mapmycells-overrides.txt");
  const pins = createHash("sha256")
    .update(readFileSync(req))
    .update(existsSync(over) ? readFileSync(over) : "")
    .digest("hex")
    .slice(0, 10);
  const env = join(toolsRoot(), `mapmycells-${pins}`);
  const python =
    process.platform === "win32"
      ? join(env, "Scripts", "python.exe")
      : join(env, "bin", "python");

  return { env, python, req, over, ready: existsSync(join(env, ".merfisheyes-ready")) };
}

export const MAPMYCELLS_SETUP =
  "MapMyCells (the Allen Institute's cell_type_mapper) runs in its own Python, set up once: Python 3.11 and its packages (about 900 MB, from PyPI and the Allen Institute's GitHub), into MERFISHEYES's own folder; nothing is installed system-wide. Ask the person, then call meyes_setup_converter with mapmycells=true.";

/** MapMyCells' Python, or SetupNeeded. */
export function mapmycellsPython(): string {
  const e = mapmycellsEnv();

  if (!e.ready) throw new SetupNeeded(MAPMYCELLS_SETUP);

  return e.python;
}

/** Set up MapMyCells' environment (the person agreed). */
export async function setupMapMyCells(onLine?: (line: string) => void): Promise<string> {
  const e = mapmycellsEnv();

  if (e.ready) return e.python;
  const uv = (await findUv()) ?? (await downloadUv(onLine));

  onLine?.("Setting up MapMyCells (Python 3.11 and cell_type_mapper, about 900 MB)…");
  rmSync(e.env, { recursive: true, force: true });
  mkdirSync(toolsRoot(), { recursive: true });
  const venv = await run(uv, ["venv", "--quiet", "--python", "3.11", e.env], onLine);

  if (venv.code !== 0)
    throw new Error(`Could not create MapMyCells' environment with uv:\n${venv.output.slice(-6).join("\n")}`);
  const pip = await run(
    uv,
    ["pip", "install", "--quiet", "--python", e.python, "-r", e.req, ...(existsSync(e.over) ? ["--override", e.over] : [])],
    onLine,
  );

  if (pip.code !== 0) {
    rmSync(e.env, { recursive: true, force: true });
    throw new Error(`Could not install MapMyCells with uv:\n${pip.output.slice(-8).join("\n")}`);
  }
  writeFileSync(join(e.env, ".merfisheyes-ready"), e.req);

  return e.python;
}

/** What the one-time setup downloads, in words for the person. */
export function setupDescription(requirements: string): string {
  return `MERFISHEYES needs a one-time setup of its own Python, to convert raw data (.h5ad, Xenium, MERSCOPE, molecule tables) and to run its analysis tools (meyes_profile … meyes_save_analysis, meyes_raw_check): it downloads Python 3.12 and its pipeline's packages (about 1.3 GB) into ${managedEnv(requirements).env}, plus uv (about 15 MB, the tool that installs them) if this computer has none. Nothing is installed system-wide; viewing data that is already a .zarr store needs none of it. Ask the person, then call meyes_setup_converter.`;
}

/**
 * The Python that runs the pipeline: MERFISHEYES_PYTHON when set (an
 * extension's unset setting can arrive as its "${…}" placeholder); else
 * MERFISHEYES's own environment once it is set up. Otherwise SetupNeeded —
 * the setup downloads a lot, so it runs only when the person agrees
 * (`setupPipeline`; the meyes_setup_converter tool; `merfisheyes setup`).
 */
export async function pipelinePython(
  requirements: string,
): Promise<{ python: string; managed: boolean }> {
  const chosen = process.env.MERFISHEYES_PYTHON;

  if (chosen && !chosen.startsWith("${"))
    return { python: chosen, managed: false };
  const managed = managedEnv(requirements);

  if (managed.ready) return { python: managed.python, managed: true };
  throw new SetupNeeded(setupDescription(requirements));
}

/** The requirements file of the pipeline this package runs. */
export function pipelineRequirements(): string {
  const prepare = findPrepare();

  if (!prepare)
    throw new Error(
      PIPELINE_MISSING,
    );

  return join(prepare, "..", "requirements.txt");
}

/**
 * The one-time setup, once the person agreed: uv (downloaded into
 * MERFISHEYES's folder when this computer has none), then Python 3.12 and
 * the pipeline's pinned packages in MERFISHEYES's own environment. Returns
 * that environment's Python.
 */
export async function setupPipeline(
  onLine?: (line: string) => void,
): Promise<string> {
  const requirements = pipelineRequirements();
  const managed = managedEnv(requirements);

  if (managed.ready) return managed.python;
  if (unsupportedMac())
    throw new Error(
      "Converting raw data needs macOS 13 (Ventura) or later: the pipeline's packages have no ready-made builds for older macOS. Opening data that is already a .zarr store still works.",
    );
  const uv = (await findUv()) ?? (await downloadUv(onLine));
  const overrides = overridesFile();

  onLine?.(
    "Setting up MERFISHEYES's Python (Python 3.12 and the pipeline's packages, about 1.3 GB; a minute or two)…",
  );
  rmSync(managed.env, { recursive: true, force: true });
  mkdirSync(toolsRoot(), { recursive: true });
  const venv = await run(
    uv,
    ["venv", "--quiet", "--python", "3.12", managed.env],
    onLine,
  );

  if (venv.code !== 0)
    throw new Error(
      `Could not create MERFISHEYES's Python environment with uv:\n${venv.output.slice(-6).join("\n")}`,
    );
  const pip = await run(
    uv,
    [
      "pip",
      "install",
      "--quiet",
      "--python",
      managed.python,
      "-r",
      requirements,
      ...(overrides ? ["--override", overrides] : []),
    ],
    onLine,
  );

  if (pip.code !== 0) {
    rmSync(managed.env, { recursive: true, force: true });
    throw new Error(
      `Could not install the pipeline's packages with uv:\n${pip.output.slice(-8).join("\n")}`,
    );
  }
  writeFileSync(join(managed.env, ".merfisheyes-ready"), requirements);

  return managed.python;
}

export interface Converted {
  /** The folder to open (it holds `mapping.json` and the store). */
  folder: string;
  /** True when an earlier conversion of the same input was reused. */
  reused: boolean;
  seconds: number;
  /** A raw run's work folder, kept beside the store (<name>.work), and its size. */
  kept?: { work: string; gb: number } | null;
  /** A raw run: sets the conversion left out (set → why), to try again. */
  leftOut?: Record<string, string>;
  /** A raw run: fields skipped because their decoded files cannot be read (set → fields). */
  fieldsSkipped?: Record<string, string[]>;
  /** A raw run: sets converted with a caveat to check (set → what). */
  flagged?: Record<string, string>;
  /** Steps the run went on without, to do later (e.g. mapmycells → why it failed). */
  notDone?: Record<string, string>;
  /** A raw run's conversion report (scripts/raw_merfish_report.py): its page and what it flagged. */
  report?: ConversionReport | null;
}

export interface ConversionReport {
  /** "ok", or "check" when a warning was raised. */
  verdict: string;
  warnings: string[];
  /** The report page, report.html in <name>.report/ beside the store. */
  page: string;
}

/** A raw run's conversion report, from the store's `meyes_report` attribute. */
export function readReport(folder: string): ConversionReport | null {
  try {
    const stores = folder.endsWith(".zarr")
      ? [folder]
      : readdirSync(folder).filter((n) => n.endsWith(".zarr")).map((n) => join(folder, n));

    for (const s of stores) {
      const r = JSON.parse(readFileSync(join(s, "zarr.json"), "utf8")).attributes?.meyes_report;

      if (r && typeof r === "object" && typeof r.file === "string")
        return {
          verdict: String(r.verdict ?? "ok"),
          warnings: Array.isArray(r.warnings) ? r.warnings.map(String) : [],
          page: join(dirname(s), r.file),
        };
    }
  } catch {
    /* no store, or not readable */
  }

  return null;
}

/** Inside an output folder: what MERFISHEYES keeps for it out of sight (the
 * job's log and status, what it was converted from, the store while it is
 * written — so a half-written store never looks finished), never part of the
 * dataset: the viewer, an upload and a dropped folder skip dot-folders. */
export const MANAGED = ".merfisheyes";

/** A raw run's work folder, <name>.work beside the store, in sight: the run
 * rebuilt per set, kept so converting again (more sets, other answers,
 * images) does not read the run again. Never part of the dataset either —
 * the site skips it like a dot-folder (lib/utils/not-dataset.ts). */
export const WORK_SUFFIX = ".work";

const EXIT: Record<number, string> = {
  2: "MERFISHEYES does not recognise this as spatial data: it opens a SpatialData store, an .h5ad (with obsm['spatial']), a Xenium export, a MERSCOPE region, a Visium output, a raw MERFISH run (final_spots/ + final_mats/, the scope's own fields, or a decoder's final spots) or a molecule table (gene, x, y columns)",
  3: "the input is incomplete or unusable",
  4: "the converted store did not pass validation",
};

export interface ConvertOptions {
  onLine?: (line: string) => void;
  /** Called with the folder of the detached step, once it runs (to find it again). */
  onRunner?: (dir: string) => void;
  /** Where the converted folder goes (default: the cache). Must be new or
   * empty, or hold an earlier conversion of the same input. */
  out?: string;
  /** A raw MERFISH run: only these sets ("1,2", "3-24" or a list). */
  sets?: string[];
  /** A raw MERFISH run: an .h5ad whose labels join by cell name. */
  labelsFrom?: string;
  /** A raw MERFISH run: the folders of mosaics placed under the cells
   * (undefined: all; []: none). */
  mosaics?: string[];
  /** A run saved field by field: the decoder's score cutoff (final spots: a
   * stricter one than the decoder's own; default none). */
  score?: number;
  /** A decoder's final spots: which version (folder) of them to convert. */
  finalSpots?: string;
  /** A raw run spread over several folders: its other folders (those on the
   * shares beside the input's are found without this). */
  also?: string[];
  /** A raw run: keep the molecules' z (3-D). */
  keepZ?: boolean;
  /** A store converted from a raw run (`out`, else the input): add the
   * run's mosaics to it, nothing else rewritten (addImages). */
  addImages?: boolean;
  /** … where a set was decoded twice: set → folder (relative to analysis/). */
  decoded?: Record<string, string>;
  /** … the masks folder (relative to analysis/), or "none". */
  masks?: string;
  /** … the library, when the run has several. */
  library?: string;
  /** … colours of the raw stacks to image ([-1]: the last, DAPI; []: none). */
  rawImages?: number[];
  /** A raw run: leave out cells with fewer molecules. */
  minMolecules?: number;
  /** A run saved field by field: stop at the first field or set that cannot
   * be read or placed (default: skip it and report it at the end). */
  strict?: boolean;
  /** Leiden clusters and their DE stats in the table. */
  cluster?: boolean;
  /** Cell types with MapMyCells against this reference folder. */
  mapmycells?: { reference: string; species?: "mouse" | "human" };
}

/** What a store in `folder` records of its conversion from a raw run
 * (meyes_conversion: the run, the sets, every answer, its work folder). */
export function readConversion(folder: string): Record<string, unknown> | null {
  try {
    const stores = folder.endsWith(".zarr")
      ? [folder]
      : readdirSync(folder).filter((n) => n.endsWith(".zarr")).map((n) => join(folder, n));

    for (const s of stores) {
      const attrs = JSON.parse(readFileSync(join(s, "zarr.json"), "utf8")).attributes ?? {};

      if (attrs.meyes_conversion && typeof attrs.meyes_conversion === "object")
        return attrs.meyes_conversion as Record<string, unknown>;
    }
  } catch {
    /* no store, or not readable */
  }

  return null;
}

/** Bytes under a folder (files only; links not followed). */
function folderBytes(dir: string): number {
  let n = 0;

  for (const e of readdirSync(dir, { withFileTypes: true })) {
    const p = join(dir, e.name);

    if (e.isDirectory()) n += folderBytes(p);
    else if (e.isFile()) n += statSync(p).size;
  }

  return n;
}

/** The work folder a raw run's conversion kept (<name>.work beside the store; in .merfisheyes/work from 0.5.2 to 0.5.9, beside the output before: the baseline
 * shape a later conversion with more sets reuses), and its size — or null. */
export function keptWork(store: string): { work: string; gb: number } | null {
  const rec = readConversion(store);
  const work = typeof rec?.work === "string" ? rec.work : null;

  if (!work || !["fields_report.json", "final_report.json"].some((f) => existsSync(join(work, f)))) return null;

  return { work, gb: Math.round(folderBytes(work) / 1e8) / 10 };
}

/** Delete that work folder (the person said yes): only a folder this
 * pipeline built — it holds fields_report.json (or final_report.json) and final_spots/ — and never
 * one inside the run it was built from. */
export function removeWork(store: string): string {
  const rec = readConversion(store);
  const kept = keptWork(store);

  if (!rec) return `${store} is not a store MERFISHEYES converted from a raw run: nothing to tidy.`;
  if (!kept) return `${store}'s conversion kept no work folder (or it was deleted already).`;
  const run = typeof rec.run === "string" ? resolve(rec.run) : null;
  const work = resolve(kept.work);

  if (!existsSync(join(work, "final_spots")) || (run && (work === run || work.startsWith(run + sep))))
    return `Left ${work} alone: it does not look like a work folder this pipeline built.`;
  rmSync(work, { recursive: true, force: true });

  return `Deleted ${work} (${kept.gb} GB). The store is unchanged; converting more sets of this run later builds every set again.`;
}


/**
 * Convert `input` into a store (in the cache unless `out` says where), or
 * reuse the last conversion of the same, unchanged input with the same
 * options. The conversion runs apart from this server (startDetached): a
 * later call with the same options follows it if it still runs, finishes it
 * if it ended while no one watched, and resumes a raw run that was stopped.
 * Throws an Error saying what to do when Python or its packages are missing,
 * or the input is not spatial data.
 */
export async function convert(
  input: string,
  opts: ConvertOptions = {},
): Promise<Converted> {
  const abs = resolve(input);

  if (!existsSync(abs)) throw new Error(`${abs} does not exist.`);
  const { options, folder, managedDir, stamp, print, same, before, ours, incomplete } = target(abs, opts);

  if (existsSync(stamp) && same(stamp) && !incomplete)
    return { folder, reused: true, seconds: 0 };
  return convertInto(abs, opts, { options, folder, managedDir, stamp, print, same, before, ours });
}

/** A finished conversion of this unchanged input with no options (what
 * meyes_open_local makes when asked to convert), or null: found without
 * starting anything. */
export function earlierConversion(input: string): string | null {
  const abs = resolve(input);

  if (!existsSync(abs)) return null;
  const { folder, stamp, same, incomplete } = target(abs, {});

  return existsSync(stamp) && same(stamp) && !incomplete ? folder : null;
}

/** Where a conversion of `abs` with these options goes, and what is there. */
function target(abs: string, opts: ConvertOptions) {
  const options = {
    sets: opts.sets?.length ? opts.sets.map(String) : undefined,
    labelsFrom: opts.labelsFrom ? resolve(opts.labelsFrom) : undefined,
    mosaics: opts.mosaics ? [...opts.mosaics].sort() : undefined,
    score: opts.score,
    finalSpots: opts.finalSpots,
    also: opts.also?.length ? opts.also.map((p) => resolve(p)) : undefined,
    keepZ: opts.keepZ || undefined,
    decoded: opts.decoded && Object.keys(opts.decoded).length ? opts.decoded : undefined,
    masks: opts.masks,
    library: opts.library,
    rawImages: opts.rawImages,
    minMolecules: opts.minMolecules || undefined,
    strict: opts.strict || undefined,
    cluster: opts.cluster,
    mapmycells: opts.mapmycells
      ? { reference: resolve(opts.mapmycells.reference), species: opts.mapmycells.species ?? "mouse" }
      : undefined,
  };
  const keyed = Object.values(options).some((v) => v !== undefined);
  const id = createHash("sha256")
    .update(keyed ? `${abs}|${JSON.stringify(options)}` : abs)
    .digest("hex")
    .slice(0, 10);
  const name = basename(abs).replace(/\.(h5ad|parquet|csv|tsv|zarr)$/i, "");
  const folder = opts.out
    ? resolve(opts.out)
    : join(cacheRoot(), `${name}-${id}`);
  const managedDir = join(folder, MANAGED);
  // what the folder was converted from (older conversions kept it at the top)
  const stamp = [join(managedDir, "source.json"), join(folder, ".merfisheyes-source.json")].find((f) =>
    existsSync(f),
  ) ?? join(managedDir, "source.json");
  const print = fingerprint(abs);
  const same = (file: string) => {
    try {
      const was = JSON.parse(readFileSync(file, "utf8"));

      return (
        was.input === abs &&
        was.fingerprint === print &&
        JSON.stringify(was.options ?? {}) === JSON.stringify(options)
      );
    } catch {
      return false;
    }
  };
  // a folder converted from this run before (by this tool, or by prepare.py
  // by hand: its store records the run) may be converted again, e.g. with
  // more sets; the work folder of that conversion is used again
  const before = existsSync(folder) ? readConversion(folder) : null;
  const ours =
    existsSync(stamp) ||
    existsSync(managedDir) ||
    (before !== null && (String(before.run) === abs || abs.startsWith(`${String(before.run)}/`)));

  // reused unless it left sets out: the same call again tries only those
  const incomplete = Object.keys((before?.left_out as Record<string, string>) ?? {}).length > 0;

  return { options, folder, managedDir, stamp, print, same, before, ours, incomplete };
}

async function convertInto(
  abs: string,
  opts: ConvertOptions,
  t: Omit<ReturnType<typeof target>, "incomplete">,
): Promise<Converted> {
  const { options, folder, managedDir, stamp, print, same, before, ours } = t;

  if (opts.out && existsSync(folder) && readdirSync(folder).some((n) => n !== MANAGED && !n.endsWith(WORK_SUFFIX)) && !ours)
    throw new Error(
      `${folder} is not empty and holds no earlier conversion of ${abs}: give a new or empty folder.`,
    );

  const prepare = findPrepare();

  if (!prepare)
    throw new Error(
      PIPELINE_MISSING,
    );
  const requirements = join(prepare, "..", "requirements.txt");
  const { python, managed } = await pipelinePython(requirements);

  if (options.mapmycells) process.env.MERFISHEYES_MMC_PYTHON = mapmycellsPython(); // SetupNeeded when not set up
  // The store is written in <output>/.merfisheyes/partial/ (kept when the
  // server stops mid-way: a raw run resumes there; anything else starts
  // again) and moved up when it is done; the job's status and log in
  // .merfisheyes/job/. A raw run keeps its work folder in sight, beside the
  // store as <name>.work (prepare.py fills in the name; or where an earlier
  // conversion's store says), so a later conversion builds only what it lacks.
  const work = join(managedDir, "partial");
  const marker = join(managedDir, "partial.json"); // beside it: prepare.py wants the folder empty
  const runner = join(managedDir, "job");
  const baseline =
    before && typeof before.work === "string" && existsSync(before.work)
      ? before.work
      : join(folder, `{name}${WORK_SUFFIX}`);
  const was = existsSync(marker) && same(marker) ? runnerState(runner) : null;
  let result: { code: number; output: string[]; state?: string };
  const started = Date.now();

  if (was?.state === "running") {
    opts.onLine?.(`Already converting since ${new Date(was.started * 1000).toLocaleString()}: following it`);
    opts.onRunner?.(runner);
    result = await follow(runner, opts.onLine);
  } else if (was?.state === "done" && was.code === 0 && existsSync(work)) {
    result = { code: 0, output: [] }; // it ended while no one watched: finish it
  } else {
    const resume = was !== null && statSync(abs).isDirectory();

    if (!resume) rmSync(work, { recursive: true, force: true });
    mkdirSync(dirname(work), { recursive: true });
    writeFileSync(
      marker,
      JSON.stringify({ input: abs, fingerprint: print, options }, null, 2),
    );
    if (resume) opts.onLine?.(`Resuming the conversion in ${work}`);
    const args = [
      prepare,
      abs,
      work,
      "--work",
      baseline,
      // half the idle cores, 4–16, worked out again at each stage (meyes_common.idle_workers)
      "--workers",
      "auto",
      ...(options.sets ? ["--sets", options.sets.join(",")] : []),
      ...(options.labelsFrom ? ["--labels-from", options.labelsFrom] : []),
      ...(options.mosaics
        ? options.mosaics.length
          ? ["--mosaics", options.mosaics.join(",")]
          : ["--no-images"]
        : []),
      ...(options.score !== undefined ? ["--score", String(options.score)] : []),
      ...(options.finalSpots ? ["--final-spots", options.finalSpots] : []),
      ...(options.also ?? []).flatMap((p) => ["--also", p]),
      ...(options.keepZ ? ["--keep-z"] : []),
      ...Object.entries(options.decoded ?? {}).flatMap(([k, v]) => ["--decoded", `${k}=${v}`]),
      ...(options.masks ? ["--masks", options.masks] : []),
      ...(options.library ? ["--library", options.library] : []),
      ...(options.rawImages
        ? ["--raw-images", options.rawImages.length ? options.rawImages.join(",") : "none"]
        : []),
      ...(options.minMolecules ? ["--min-molecules", String(options.minMolecules)] : []),
      ...(options.strict ? ["--strict"] : []),
      ...(options.cluster ? ["--cluster"] : []),
      ...(options.mapmycells
        ? ["--mapmycells", options.mapmycells.reference, "--species", options.mapmycells.species]
        : []),
      ...(resume ? ["--resume"] : []),
    ];

    try {
      startDetached(runner, python, args, 10, `conversion of ${basename(abs)}`);
    } catch (e) {
      throw (e as NodeJS.ErrnoException).code === "ENOENT"
        ? new Error(
            `No Python found at "${python}" (MERFISHEYES_PYTHON). Unset it to let MERFISHEYES set up its own, or point it at a Python 3.12 with the pipeline's packages (pip install -r ${requirements}).`,
          )
        : e;
    }
    opts.onRunner?.(runner);
    result = await follow(runner, opts.onLine);
  }
  const { code, output } = result;

  if (code === -1)
    throw new Error(
      `The conversion of ${abs} was stopped (or the computer restarted) before it ended. What it wrote is kept in ${work}: call this again with the same options to resume.`,
    );
  // a raw run that failed keeps what it wrote (hours of molecules, images): the same call
  // again resumes it; anything else, or an empty start, is cleared
  const keep =
    code !== 0 && statSync(abs).isDirectory() && existsSync(work) && readdirSync(work).length > 0;

  if (code !== 0) {
    if (!keep) {
      rmSync(work, { recursive: true, force: true });
      rmSync(marker, { force: true });
    }
    const missing = output
      .map((l) => /No module named '([^']+)'/.exec(l)?.[1])
      .find(Boolean);

    if (missing)
      throw new Error(
        managed
          ? `MERFISHEYES's own Python lacks "${missing}" — delete ${dirname(python)}/.. and try again to rebuild it.`
          : `The Python at "${python}" (MERFISHEYES_PYTHON) lacks the pipeline's packages (no module "${missing}"). Unset MERFISHEYES_PYTHON to let MERFISHEYES set up its own, or install them there: pip install -r ${requirements}.`,
      );
    const reason = output
      .filter((l) => /^error: /.test(l))
      .map((l) => l.slice(7))
      .join(" ");

    throw new Error(
      `Could not convert ${abs}: ${reason || EXIT[code] || `prepare.py stopped (exit ${code})`}.${keep ? ` What it wrote is kept in ${work}: once that is fixed, the same call with the same options resumes there (a raw run keeps the sets and molecules already written).` : ""}\n${output.slice(-8).join("\n")}`,
    );
  }
  rmSync(marker, { force: true });
  // the result replaces what an earlier conversion wrote under the same
  // names (the store, mapping.json, stats.json); anything else the person
  // keeps in the folder stays
  for (const name of readdirSync(work)) {
    rmSync(join(folder, name), { recursive: true, force: true });
    renameSync(join(work, name), join(folder, name));
  }
  rmSync(work, { recursive: true, force: true });
  rmSync(join(folder, ".merfisheyes-source.json"), { force: true }); // an older conversion's
  writeFileSync(
    join(managedDir, "source.json"),
    JSON.stringify(
      {
        input: abs,
        fingerprint: print,
        options,
        converted_at: new Date().toISOString(),
      },
      null,
      2,
    ),
  );
  const rec = readConversion(folder);
  const leftOut = (rec?.left_out as Record<string, string>) ?? {};
  const fieldsSkipped = (rec?.fields_skipped as Record<string, string[]>) ?? {};
  const flagged = (rec?.flagged as Record<string, string>) ?? {};
  const notDone = (rec?.not_done as Record<string, string>) ?? {};

  return {
    folder,
    reused: false,
    seconds: (Date.now() - started) / 1000,
    kept: keptWork(folder),
    ...(Object.keys(leftOut).length ? { leftOut } : {}),
    ...(Object.keys(fieldsSkipped).length ? { fieldsSkipped } : {}),
    ...(Object.keys(flagged).length ? { flagged } : {}),
    ...(Object.keys(notDone).length ? { notDone } : {}),
    report: readReport(folder),
  };
}

/**
 * Add a raw run's mosaics to a store converted from it without them
 * (scripts/raw_merfish_images.py --add-to): the run, its work folder and its
 * locations are read from the store's conversion record, and nothing but the
 * images (and stats.json, metadata) is written. Runs apart from this server
 * like a conversion; a later call with the same options follows it, or
 * returns at once if it has finished.
 */
export async function addImages(folder: string, opts: ConvertOptions = {}): Promise<Converted> {
  const abs = resolve(folder);

  if (!readConversion(abs))
    throw new Error(
      `${abs} holds no store converted from a raw MERFISH run (it has no conversion record): convert the run with images instead.`,
    );
  if (opts.mosaics && !opts.mosaics.length)
    throw new Error("add_images with mosaics=[] adds nothing: name the mosaics, or leave mosaics out for all.");
  const prepare = findPrepare();

  if (!prepare) throw new Error(PIPELINE_MISSING);
  const { python } = await pipelinePython(join(prepare, "..", "requirements.txt"));
  const runner = join(abs, MANAGED, "images-job");
  const marker = join(abs, MANAGED, "images-job.json");
  const asked = JSON.stringify({ mosaics: opts.mosaics ? [...opts.mosaics].sort() : null, also: opts.also ?? [] });
  const sameAsk = existsSync(marker) && readFileSync(marker, "utf8") === asked;
  const was = runnerState(runner);
  const started = Date.now();
  let result: { code: number; output: string[] };

  if (sameAsk && was?.state === "running") {
    opts.onLine?.(`Already adding images since ${new Date(was.started * 1000).toLocaleString()}: following it`);
    opts.onRunner?.(runner);
    result = await follow(runner, opts.onLine);
  } else if (sameAsk && was?.state === "done" && was.code === 0) {
    return { folder: abs, reused: true, seconds: 0, kept: keptWork(abs) };
  } else {
    mkdirSync(join(abs, MANAGED), { recursive: true });
    writeFileSync(marker, asked);
    startDetached(
      runner,
      python,
      [
        join(dirname(prepare), "raw_merfish_images.py"),
        "--add-to",
        abs,
        "--workers",
        "auto",
        ...(opts.mosaics?.length ? ["--mosaics", opts.mosaics.join(",")] : []),
        ...(opts.also ?? []).flatMap((p) => ["--also", resolve(p)]),
      ],
      10,
      `images for ${basename(abs)}`,
    );
    opts.onRunner?.(runner);
    result = await follow(runner, opts.onLine);
  }
  if (result.code !== 0) {
    const reason = result.output
      .filter((l) => /^error: /.test(l))
      .map((l) => l.slice(7))
      .join(" ");

    throw new Error(
      `Could not add images to ${abs}: ${reason || EXIT[result.code] || `stopped (exit ${result.code})`}. The store's cells and molecules are as they were.\n${result.output.slice(-8).join("\n")}`,
    );
  }

  return { folder: abs, reused: false, seconds: (Date.now() - started) / 1000, kept: keptWork(abs) };
}

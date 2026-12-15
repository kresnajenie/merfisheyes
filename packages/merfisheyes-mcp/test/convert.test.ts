import {
  chmodSync,
  existsSync,
  mkdirSync,
  mkdtempSync,
  readdirSync,
  readFileSync,
  rmSync,
  utimesSync,
  writeFileSync,
} from "node:fs";
import { execFileSync } from "node:child_process";
import { createHash } from "node:crypto";
import { createServer } from "node:http";
import { tmpdir } from "node:os";
import { basename, dirname, join } from "node:path";

import { beforeAll, describe, expect, it } from "vitest";

import { workStarted } from "../src/tools/local.ts";

/**
 * D1b: what the viewer cannot read is converted once by the pipeline into
 * the cache, reused while the input is unchanged. A stand-in "Python" (node
 * running a stand-in prepare.py) keeps the test fast and Python-free.
 */
const root = mkdtempSync(join(tmpdir(), "meyes-convert-"));
const scripts = join(root, "scripts");
const runs = join(root, "runs.log");

beforeAll(() => {
  mkdirSync(scripts);
  // prepare.py INPUT OUT: writes OUT/mapping.json + a store; exits 2 for "junk"
  writeFileSync(
    join(scripts, "prepare.py"),
    `const fs = require("fs"), path = require("path");
const [input, out] = process.argv.slice(2);
fs.appendFileSync(${JSON.stringify(runs)}, input + "\\n");
if (input.endsWith("junk.txt")) { console.error("unrecognised"); process.exit(2); }
if (input.endsWith("nopkg.h5ad")) { console.error("ModuleNotFoundError: No module named 'spatialdata'"); process.exit(1); }
if (input.endsWith("failsrun") && !process.argv.includes("--resume")) {
  fs.mkdirSync(path.join(out, "s.zarr"), { recursive: true });
  fs.writeFileSync(path.join(out, "s.zarr", "hours.bin"), "molecules");
  console.log("error: MapMyCells failed (1): no reference"); process.exit(3);
}
if (process.argv.includes("--resume")) console.log("resumed with " + fs.readdirSync(path.join(out, "s.zarr")).join(","));
if (input.endsWith("rawrun")) console.log("rawrun: sets 1 → the baseline shape in " + process.argv[process.argv.indexOf("--work") + 1]);
fs.mkdirSync(path.join(out, "s.zarr"), { recursive: true });
fs.writeFileSync(path.join(out, "s.zarr", "zarr.json"), "{}");
fs.writeFileSync(path.join(out, "mapping.json"), '{"cells":"s.zarr"}');
console.log("OK done");
`,
  );
  // meyes_job.py DIR -- CMD…: the detached runner's protocol (status.json, log.txt), in node
  writeFileSync(
    join(scripts, "meyes_job.py"),
    `const fs = require("fs"), path = require("path"), { spawn } = require("child_process");
const argv = process.argv.slice(2), dir = argv[0], cmd = argv.slice(argv.indexOf("--") + 1);
fs.mkdirSync(dir, { recursive: true });
const log = fs.openSync(path.join(dir, "log.txt"), "a");
const st = { state: "running", pid: process.pid, started: Date.now() / 1000 };
const c = spawn(cmd[0], cmd.slice(1), { stdio: ["ignore", log, log] });
fs.writeFileSync(path.join(dir, "status.json"), JSON.stringify({ ...st, child: c.pid }));
c.on("close", (code) => fs.writeFileSync(path.join(dir, "status.json"),
  JSON.stringify({ ...st, state: code === 0 ? "done" : "failed", code, ended: Date.now() / 1000 })));
`,
  );
  process.env.MERFISHEYES_SCRIPTS_DIR = scripts;
  process.env.MERFISHEYES_PYTHON = process.execPath;
  process.env.MERFISHEYES_CACHE = join(root, "cache");
});

const { SetupNeeded, convert, findUv, setupPipeline, uvAsset, viewable } =
  await import("../src/local/convert.ts");
const { SCRIPTS } = await import("../scripts/bundle-python.mjs");
const conversions = () =>
  readFileSync(runs, "utf8").split("\n").filter(Boolean).length;

describe("opening what the viewer cannot read yet", () => {
  it("knows a store or MERFISHEYES folder from something to convert", () => {
    const store = join(root, "a.zarr");
    const holder = join(root, "holder");

    mkdirSync(store);
    writeFileSync(join(store, "zarr.json"), "{}");
    mkdirSync(join(holder, "x.zarr"), { recursive: true });
    writeFileSync(join(holder, "x.zarr", "zarr.json"), "{}");
    expect(viewable(store)).toBe(true);
    expect(viewable(holder)).toBe(true);
    const file = join(root, "cells.h5ad");

    writeFileSync(file, "h5");
    expect(viewable(file)).toBe(false);
    expect(viewable(root + "/missing")).toBe(false);
  });

  it("converts once into the cache, reuses it, and converts again after a change", async () => {
    const input = join(root, "sample.h5ad");

    writeFileSync(input, "v1");
    const first = await convert(input);

    expect(first.reused).toBe(false);
    expect(first.folder.startsWith(join(root, "cache"))).toBe(true);
    expect(viewable(first.folder)).toBe(true);
    expect(readFileSync(input, "utf8")).toBe("v1");
    expect((await convert(input)).reused).toBe(true);
    const before = conversions();

    writeFileSync(input, "v2, longer");
    utimesSync(input, new Date(), new Date(Date.now() + 5000));
    expect((await convert(input)).reused).toBe(false);
    expect(conversions()).toBe(before + 1);
  });

  it("says what is wrong instead of failing silently", async () => {
    const junk = join(root, "junk.txt");
    const nopkg = join(root, "nopkg.h5ad");

    writeFileSync(junk, "x");
    writeFileSync(nopkg, "x");
    await expect(convert(junk)).rejects.toThrow(
      /does not recognise this as spatial data/,
    );
    await expect(convert(nopkg)).rejects.toThrow(
      /lacks the pipeline's packages \(no module "spatialdata"\)/,
    );
    await expect(convert(join(root, "nope.h5ad"))).rejects.toThrow(
      /does not exist/,
    );
  });

  it("keeps a raw run's work folder in sight, beside the store", async () => {
    const input = join(root, "rawrun");
    const out = join(root, "rawrun-out");
    const lines: string[] = [];

    mkdirSync(input);
    writeFileSync(join(input, "x"), "x");
    // a work folder left from an earlier conversion does not make the output "not empty"
    mkdirSync(join(out, "old.work"), { recursive: true });
    await convert(input, { out, onLine: (l) => lines.push(l) });
    // prepare.py names it for the store: {name} is filled in there
    expect(lines).toContain(`rawrun: sets 1 → the baseline shape in ${join(out, "{name}.work")}`);
    // a plain prefix, not a RegExp: a Windows path's backslashes would be read as escapes
    expect(
      workStarted([`rawrun: sets 1 → the baseline shape in ${join(out, "run.work")}`])[0]
        .startsWith(`Its work folder is ${join(out, "run.work")}. Tell the person`),
    ).toBe(true);
    expect(workStarted(["starting"])).toEqual([]);
  });

  it("a conversion outlives its server: finished or resumed by a later call", async () => {
    // what a server that stopped mid-way leaves: the marker, the work folder and
    // its runner's state — a later call with the same input picks it up from there
    const input = join(root, "later.h5ad");

    writeFileSync(input, "x");
    const first = await convert(input);
    const folder = first.folder;
    // everything but the result is in the folder's .merfisheyes/: nothing beside it
    const managed = join(folder, ".merfisheyes");
    const work = join(managed, "partial");
    const runner = join(managed, "job");
    const stamp = JSON.parse(readFileSync(join(managed, "source.json"), "utf8"));

    expect(readdirSync(dirname(folder)).filter((n) => n.startsWith(`${basename(folder)}.`))).toEqual([]);
    expect(existsSync(join(folder, ".merfisheyes-source.json"))).toBe(false);
    expect(existsSync(work)).toBe(false);
    const leave = (state: string, pid: number) => {
      rmSync(folder, { recursive: true, force: true });
      mkdirSync(join(work, "s.zarr"), { recursive: true });
      writeFileSync(join(work, "s.zarr", "zarr.json"), "{}");
      writeFileSync(join(work, "mapping.json"), '{"cells":"s.zarr"}');
      writeFileSync(join(managed, "partial.json"), JSON.stringify({ input: stamp.input, fingerprint: stamp.fingerprint, options: stamp.options }));
      mkdirSync(runner, { recursive: true });
      writeFileSync(join(runner, "status.json"), JSON.stringify({ state, pid, started: 1, code: state === "done" ? 0 : undefined }));
      writeFileSync(join(runner, "log.txt"), `the run that ended ${state}\n`);
    };
    const before = conversions();

    // it ended while no one watched: finished now, not converted again
    leave("done", 999_999);
    const done = await convert(input);

    expect(done.reused).toBe(false);
    expect(viewable(done.folder)).toBe(true);
    expect(existsSync(join(done.folder, "mapping.json"))).toBe(true); // moved up out of partial/
    expect(conversions()).toBe(before);
    // its process vanished mid-way (the computer restarted): run again, the
    // earlier run's log kept beside the new one
    leave("running", 999_999);
    await convert(input);
    expect(conversions()).toBe(before + 1);
    expect(readFileSync(join(runner, "log.txt"), "utf8")).toContain("OK done");
    expect(readFileSync(join(runner, "earlier.txt"), "utf8")).toMatch(/=== a run started .*\(stopped\) ===\nthe run that ended running/);
  });

  it("a raw run that fails keeps what it wrote, and the same call resumes it", async () => {
    const run = join(root, "failsrun");

    mkdirSync(run, { recursive: true });
    writeFileSync(join(run, "spots.csv"), "x");
    const out = join(root, "failsrun-out");

    await expect(convert(run, { out })).rejects.toThrow(/MapMyCells failed .*What it wrote is kept in .*partial/s);
    expect(readFileSync(join(out, ".merfisheyes", "partial", "s.zarr", "hours.bin"), "utf8")).toBe("molecules");
    const again = await convert(run, { out });

    expect(again.folder).toBe(out);
    expect(readFileSync(join(out, ".merfisheyes", "job", "log.txt"), "utf8")).toContain("resumed with hours.bin");
    expect(existsSync(join(out, ".merfisheyes", "partial"))).toBe(false);
  });

  it("an analysis job is found again by its id after the server restarts", async () => {
    const { jobById, jobsRoot, listJobs, waitFor } = await import("../src/local/analysis.ts");
    const id = "profile-0000beef";
    const dir = join(jobsRoot(), id);

    mkdirSync(join(dir, "run"), { recursive: true });
    writeFileSync(join(dir, "out.json"), JSON.stringify({ ok: true, cells: 3 }));
    writeFileSync(join(dir, "run", "status.json"), JSON.stringify({ state: "done", pid: 1, started: 1, code: 0 }));
    writeFileSync(join(dir, "run", "log.txt"), "done\n");
    writeFileSync(
      join(dir, "job.json"),
      JSON.stringify({ id, step: "profile", started: Date.now(), runner: join(dir, "run"), out: join(dir, "out.json"), what: "/data/x.zarr" }),
    );
    const job = await waitFor(jobById(id), 5000);

    expect(job.status).toBe("done");
    expect(job.result).toMatchObject({ cells: 3 });
    expect(listJobs().join("\n")).toMatch(/profile-0000beef — profile of \/data\/x\.zarr: done/);
    expect(() => jobById("nope-1")).toThrow(/meyes_job without an id lists them/);
  });

  it("bundles every script prepare.py needs", () => {
    const repo = join(__dirname, "..", "..", "..", "scripts");
    // every local import of every bundled script, inside functions too
    // (prepare.py imports a raw run's readers only when it meets one)
    for (const script of SCRIPTS as string[]) {
      if (!script.endsWith(".py") || !existsSync(join(repo, script))) continue;
      const src = readFileSync(join(repo, script), "utf8");
      const imported = [...src.matchAll(/^\s*(?:from|import) (\w+)/gm)]
        .map((m) => `${m[1]}.py`)
        .filter((f) => existsSync(join(repo, f)));

      for (const f of imported) expect(SCRIPTS, `${script} imports ${f}`).toContain(f);
    }
  });

  it("bundles the metadata writer and what it imports", () => {
    // prepare.py imports it inside write_metadata; without it a store's
    // metadata was silently not written
    const repo = join(__dirname, "..", "..", "..", "scripts");
    const src = readFileSync(join(repo, "metadata", "build_metadata.py"), "utf8");

    expect(SCRIPTS).toContain("metadata/build_metadata.py");
    for (const [, m] of src.matchAll(/^\s*import (\w+)/gm))
      for (const f of [`metadata/${m}.py`, `${m}.py`])
        if (existsSync(join(repo, f))) expect(SCRIPTS).toContain(f);
  });
});

describe("MERFISHEYES's own Python: set up once, only when the person agrees", () => {
  it.skipIf(process.platform === "win32")(
    "asks first, then builds it with uv, then converts",
    async () => {
      const uvLog = join(root, "uv.log");
      const uv = join(root, "fake-uv");

      // venv DIR: a "python" that is node (it runs the stand-in prepare.py)
      writeFileSync(
        uv,
        `#!/bin/sh
echo "$@" >> ${uvLog}
case "$1" in
  --version) echo "uv 0.0.0" ;;
  venv) for d; do dir="$d"; done; mkdir -p "$dir/bin"; ln -sf ${process.execPath} "$dir/bin/python" ;;
  pip) exit 0 ;;
esac
`,
      );
      chmodSync(uv, 0o755);
      const saved = process.env.MERFISHEYES_PYTHON;

      delete process.env.MERFISHEYES_PYTHON;
      process.env.MERFISHEYES_UV = uv;
      try {
        writeFileSync(
          join(scripts, "requirements.txt"),
          "spatialdata==0.0.0\n",
        );
        const input = join(root, "managed.h5ad");

        writeFileSync(input, "x");
        // not set up: no conversion, an explanation of the download instead
        const asked = await convert(input).catch((e) => e);

        expect(asked).toBeInstanceOf(SetupNeeded);
        expect(asked.message).toMatch(/one-time setup.*about 1\.3 GB/);
        // the person agreed
        const lines: string[] = [];
        const python = await setupPipeline((l) => lines.push(l));

        expect(lines.join("\n")).toContain("Setting up MERFISHEYES's Python");
        expect(readFileSync(uvLog, "utf8")).toMatch(/venv .*--python 3\.12/);
        expect(readFileSync(uvLog, "utf8")).toMatch(
          /pip install .* -r .*requirements\.txt/,
        );
        const calls = readFileSync(uvLog, "utf8").split("\n").length;

        expect(await setupPipeline()).toBe(python);
        expect(readFileSync(uvLog, "utf8").split("\n").length).toBe(calls);
        expect(viewable((await convert(input)).folder)).toBe(true);
      } finally {
        process.env.MERFISHEYES_PYTHON = saved;
        delete process.env.MERFISHEYES_UV;
      }
    },
  );

  it("knows which uv to download for each computer", () => {
    expect(uvAsset("darwin", "arm64")).toBe("uv-aarch64-apple-darwin.tar.gz");
    expect(uvAsset("darwin", "x64")).toBe("uv-x86_64-apple-darwin.tar.gz");
    expect(uvAsset("linux", "x64")).toBe("uv-x86_64-unknown-linux-gnu.tar.gz");
    expect(uvAsset("win32", "x64")).toBe("uv-x86_64-pc-windows-msvc.zip");
    expect(uvAsset("linux", "ia32")).toBeNull();
  });

  it.skipIf(process.platform === "win32")(
    "downloads uv only when its checksum matches",
    async (ctx) => {
      const asset = uvAsset()!;
      const pack = join(root, "uvpack");
      const inner = join(pack, asset.replace(/\.tar\.gz$/, ""));

      mkdirSync(inner, { recursive: true });
      writeFileSync(join(inner, "uv"), `#!/bin/sh\necho "uv 9.9.9"\n`);
      chmodSync(join(inner, "uv"), 0o755);
      const tarball = join(root, asset);

      execFileSync("tar", [
        "-czf",
        tarball,
        "-C",
        pack,
        asset.replace(/\.tar\.gz$/, ""),
      ]);
      const bytes = readFileSync(tarball);
      let sum = createHash("sha256").update(bytes).digest("hex");
      const release = createServer((req, res) => {
        if (req.url!.endsWith(".sha256")) res.end(`${sum}  ${asset}\n`);
        else res.end(bytes);
      });

      await new Promise<void>((r) => release.listen(0, "127.0.0.1", r));
      process.env.MERFISHEYES_UV_RELEASE_URL = `http://127.0.0.1:${(release.address() as { port: number }).port}`;
      const saved = { ...process.env };

      // no uv where this test looks (system folders only), so setup downloads one
      process.env.PATH = "/usr/bin:/bin";
      process.env.HOME = join(root, "home");
      // a fresh cache: nothing set up yet
      process.env.MERFISHEYES_CACHE = join(root, "fresh", "converted");
      delete process.env.MERFISHEYES_UV;
      try {
        if (await findUv()) ctx.skip(); // this computer has a uv there
        sum = "0".repeat(64);
        await expect(findUv()).resolves.toBeNull();
        await expect(setupPipeline()).rejects.toThrow(
          /did not match its published checksum/,
        );
        sum = createHash("sha256").update(bytes).digest("hex");
        await expect(setupPipeline()).rejects.not.toThrow(/checksum/);
        // the downloaded uv is now the one MERFISHEYES finds
        expect(await findUv()).toMatch(/uv-0\.\d+\.\d+\/uv$/);
      } finally {
        process.env.PATH = saved.PATH;
        process.env.HOME = saved.HOME;
        process.env.MERFISHEYES_CACHE = saved.MERFISHEYES_CACHE;
        delete process.env.MERFISHEYES_UV_RELEASE_URL;
        release.close();
      }
    },
  );
});

describe("installing on every computer", () => {
  it("adjusts the Linux-locked pins on Macs, nowhere else", async () => {
    const { overridesFile } = await import("../src/local/convert.ts");
    const intel = overridesFile("darwin", "x64")!;
    const silicon = overridesFile("darwin", "arm64")!;

    expect(readFileSync(intel, "utf8")).toMatch(/^llvmlite==0\.45\.1$/m);
    expect(readFileSync(intel, "utf8")).toMatch(/^numba==0\.62\.1$/m);
    expect(readFileSync(intel, "utf8")).toMatch(/^numpy==2\.3\.\d+$/m);
    expect(readFileSync(silicon, "utf8")).toMatch(/^pyproj==3\.6\.1$/m);
    expect(overridesFile("linux", "x64")).toBeNull();
    expect(overridesFile("win32", "x64")).toBeNull();
  });

  it("says a Mac older than macOS 13 cannot convert, before downloading", async () => {
    const { unsupportedMac } = await import("../src/local/convert.ts");

    expect(unsupportedMac("darwin", 21)).toBe(true); // macOS 12
    expect(unsupportedMac("darwin", 22)).toBe(false); // macOS 13
    expect(unsupportedMac("linux", 5)).toBe(false);
  });
});

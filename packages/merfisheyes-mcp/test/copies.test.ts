import { mkdirSync, mkdtempSync, readFileSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";

import { afterAll, beforeAll, describe, expect, it } from "vitest";

import { VERSION } from "../src/config.ts";
import {
  _reset,
  appPid,
  deferText,
  guardCopies,
  isNewer,
  latestRelease,
  newerCopy,
  registerCopy,
  updateText,
} from "../src/copies.ts";

const cache = mkdtempSync(join(tmpdir(), "meyes-copies-"));
const before = process.env.MERFISHEYES_CACHE;

beforeAll(() => {
  process.env.MERFISHEYES_CACHE = join(cache, "converted");
});
afterAll(() => {
  _reset();
  if (before === undefined) delete process.env.MERFISHEYES_CACHE;
  else process.env.MERFISHEYES_CACHE = before;
});

describe("two copies in one app", () => {
  it("compares versions by their numbers", () => {
    expect(isNewer("0.5.10", "0.5.9")).toBe(true);
    expect(isNewer("0.5.9", "0.5.10")).toBe(false);
    expect(isNewer("1.0.0", "1.0.0-rc.1")).toBe(true);
    expect(isNewer("0.5.9", "0.5.9")).toBe(false);
  });

  it("finds the app: the nearest claude ancestor, or none", () => {
    const tree: Record<number, { ppid: number; comm: string }> = {
      50: { ppid: 40, comm: "sh" },
      40: { ppid: 30, comm: "npm exec @merfisheyes/mcp@latest" },
      30: { ppid: 20, comm: "/home/u/.config/Claude/claude-code/2.1.325/claude" },
      20: { ppid: 1, comm: "claude-desktop" },
      60: { ppid: 1, comm: "cursor" },
    };
    const look = (pid: number) => tree[pid] ?? null;

    expect(appPid(50, look)).toBe(30);
    expect(appPid(20, look)).toBe(20);
    expect(appPid(60, look)).toBeNull();
  });

  it("defers to a newer copy alive under the same app, never to one elsewhere", () => {
    registerCopy();
    const servers = join(cache, "servers");
    const me = process.pid;
    // a live pid that is not this one: the test runner's parent
    const other = process.ppid;

    mkdirSync(servers, { recursive: true });
    const app = JSON.parse(readFileSync(join(servers, `${me}.json`), "utf8")).app as number | null;

    if (app === null) return; // no claude above the test runner: this copy never defers (Windows, CI)
    writeFileSync(join(servers, `${other}.json`), JSON.stringify({ pid: other, version: "99.0.0", app: app + 1, entry: "x" }));
    expect(newerCopy()).toBeNull(); // another app's
    writeFileSync(join(servers, `${other}.json`), JSON.stringify({ pid: other, version: "99.0.0", app, entry: "/x/_npx/y" }));
    expect(newerCopy()?.version).toBe("99.0.0");
    writeFileSync(join(servers, "999999.json"), JSON.stringify({ pid: 999_999, version: "100.0.0", app, entry: "x" }));
    expect(newerCopy()?.version).toBe("99.0.0"); // the dead one is not counted (and is cleared)
    writeFileSync(join(servers, `${other}.json`), JSON.stringify({ pid: other, version: "0.0.1", app, entry: "x" }));
    expect(newerCopy()).toBeNull(); // older: this one answers
  });

  it("says where to go instead", () => {
    const t = deferText({ pid: 1, version: "0.6.0", app: 1, entry: "" }, "meyes_open_local");

    expect(t).toMatch(new RegExp(`is ${VERSION.replace(/\./g, "\\.")}; a newer one \\(0\\.6\\.0\\)`));
    expect(t).toMatch(/Call meyes_open_local on the newer one/);
  });
});

describe("a newer release", () => {
  it("is asked of npm at most once a day, and nothing is said offline", async () => {
    let calls = 0;
    const fake = (async () => {
      calls++;

      return new Response(JSON.stringify({ version: "9.9.9" }));
    }) as unknown as typeof fetch;

    expect(await latestRelease(fake, 1_000)).toBe("9.9.9");
    expect(await latestRelease(fake, 2_000)).toBe("9.9.9");
    expect(calls).toBe(1);
    const offline = (async () => {
      throw new Error("offline");
    }) as unknown as typeof fetch;

    expect(await latestRelease(offline, 1_000 + 2 * 86_400_000)).toBeNull();
    expect(updateText("9.9.9")).toMatch(/9\.9\.9 is out; this copy is/);
  });

  it("every tool answers through the guard", async () => {
    const tools: Record<string, (...a: unknown[]) => Promise<unknown>> = {};
    const server = {
      registerTool: (name: string, _c: unknown, cb: (...a: unknown[]) => Promise<unknown>) => {
        tools[name] = cb;
      },
    };

    guardCopies(server as never);
    (server.registerTool as (...a: unknown[]) => void)("meyes_x", {}, async () => ({
      content: [{ type: "text", text: "ok" }],
    }));
    const res = (await tools.meyes_x({})) as { content: { text: string }[] };

    expect(res.content[0].text).toBe("ok");
  });
});

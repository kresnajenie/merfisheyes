/**
 * The newest copy answers. One person can run two copies of MERFISHEYES in
 * one app: the Desktop extension (.mcpb) beside a `claude mcp add` or npx
 * entry, each loaded by the same Claude Code tab. Both offer the same tools
 * under two server names, and the agent may call either. So each copy records
 * itself (version, pid, the app it runs under) in MERFISHEYES's folder, and a
 * copy that finds a newer one alive under the same app answers every tool
 * with "use the newer one". Copies under different apps never defer: each app
 * has only the copies it loaded.
 *
 * And once a day each copy asks npm for the newest release, so the agent can
 * tell the person when theirs is out of date (MCP-PROTOCOL.md §3.6).
 */
import { execFileSync } from "node:child_process";
import {
  mkdirSync,
  readdirSync,
  readFileSync,
  rmSync,
  writeFileSync,
} from "node:fs";
import { basename, dirname, join } from "node:path";

import { NAME, SITE, VERSION } from "./config.ts";
import { cacheRoot } from "./local/convert.ts";

/** True when version a is newer than b (numeric parts, then a release over a pre-release). */
export function isNewer(a: string, b: string): boolean {
  const parse = (v: string) => {
    const [core, pre] = v.replace(/^v/, "").split("-", 2);

    return { n: core.split(".").map((x) => Number(x) || 0), pre: pre ?? null };
  };
  const x = parse(a);
  const y = parse(b);

  for (let i = 0; i < Math.max(x.n.length, y.n.length); i++) {
    const d = (x.n[i] ?? 0) - (y.n[i] ?? 0);

    if (d !== 0) return d > 0;
  }

  return x.pre === null && y.pre !== null;
}

const serversDir = () => join(dirname(cacheRoot()), "servers");

function alive(pid: number): boolean {
  try {
    process.kill(pid, 0);

    return true;
  } catch (e) {
    return (e as NodeJS.ErrnoException).code === "EPERM";
  }
}

/** The app this copy runs under: the nearest ancestor process named claude
 * (a Claude Code session, a Desktop Code tab) or claude-desktop / Claude (the
 * Desktop app itself). null where `ps` is missing (Windows) or none is found:
 * then this copy never defers. */
export function appPid(start = process.ppid, look = psParent): number | null {
  let pid = start;

  for (let i = 0; i < 8 && pid > 1; i++) {
    const p = look(pid);

    if (!p) return null;
    if (/^claude(-desktop)?(\.exe)?$/i.test(basename(p.comm.trim()))) return pid;
    pid = p.ppid;
  }

  return null;
}

function psParent(pid: number): { ppid: number; comm: string } | null {
  if (process.platform === "win32") return null;
  try {
    const out = execFileSync("ps", ["-o", "ppid=,comm=", "-p", String(pid)], {
      encoding: "utf8",
      timeout: 2000,
    }).trim();
    const m = /^(\d+)\s+(.+)$/.exec(out);

    return m ? { ppid: Number(m[1]), comm: m[2] } : null;
  } catch {
    return null;
  }
}

interface Copy {
  pid: number;
  version: string;
  app: number | null;
  entry: string;
}

let me: Copy | null = null;

/** Record this copy; the record goes when it exits (or, if it is killed, the next copy that looks clears it). */
export function registerCopy(): void {
  me = { pid: process.pid, version: VERSION, app: appPid(), entry: process.argv[1] ?? "" };
  try {
    mkdirSync(serversDir(), { recursive: true });
    const file = join(serversDir(), `${process.pid}.json`);

    writeFileSync(file, JSON.stringify(me));
    process.on("exit", () => rmSync(file, { force: true }));
  } catch {
    // a read-only cache: no record, no deferring
  }
}

/** A newer copy alive under the same app, or null. */
export function newerCopy(): Copy | null {
  if (!me?.app) return null;
  let best: Copy | null = null;

  try {
    for (const f of readdirSync(serversDir())) {
      const file = join(serversDir(), f);
      let c: Copy;

      try {
        c = JSON.parse(readFileSync(file, "utf8"));
      } catch {
        continue;
      }
      if (c.pid === me.pid) continue;
      if (!alive(c.pid)) {
        rmSync(file, { force: true });
        continue;
      }
      if (c.app === me.app && isNewer(c.version, me.version) && (!best || isNewer(c.version, best.version)))
        best = c;
    }
  } catch {
    return null;
  }

  return best;
}

/** How this copy was installed, for "remove the older one". */
function installedAs(entry: string): string {
  if (/Claude Extensions/i.test(entry)) return "the Desktop extension (Settings → Extensions)";
  if (/_npx|npm-cache/i.test(entry)) return "an npx entry (claude mcp remove <its name>)";

  return `the copy at ${entry}`;
}

/** What an older copy answers instead of running a tool. */
export function deferText(newer: Copy, tool: string): string {
  return `This copy of ${NAME} is ${VERSION}; a newer one (${newer.version}) runs in this app too. Call ${tool} on the newer one instead — the same tool name under its other server name — and use only its tools from now on. Tell the person once: two copies are installed; this older one is ${installedAs(me?.entry ?? "")} and can be removed.`;
}

/** The newest release on npm, asked at most once a day (cached beside the jobs). */
export async function latestRelease(
  fetcher: typeof fetch = fetch,
  now = Date.now(),
): Promise<string | null> {
  const file = join(dirname(cacheRoot()), "latest.json");

  try {
    const was = JSON.parse(readFileSync(file, "utf8")) as { version: string; at: number };

    if (now - was.at < 86_400_000) return was.version;
  } catch {
    // not asked yet
  }
  try {
    const r = await fetcher("https://registry.npmjs.org/@merfisheyes/mcp/latest", {
      signal: AbortSignal.timeout(3000),
    });

    if (!r.ok) return null;
    const { version } = (await r.json()) as { version?: string };

    if (!version) return null;
    mkdirSync(dirname(file), { recursive: true });
    writeFileSync(file, JSON.stringify({ version, at: now }));

    return version;
  } catch {
    return null; // offline: say nothing
  }
}

/** Said once per session when npm has a newer release than this copy. */
export function updateText(latest: string): string {
  return `(${NAME} ${latest} is out; this copy is ${VERSION}. Tell the person once: in Claude Desktop, download and open the new version (${SITE}/download/claude-extension); an npx entry with @latest updates when the app restarts.)`;
}

type Result = { content: { type: string; text?: string }[]; [k: string]: unknown };

/**
 * Every tool registered after this call answers through it: an older copy
 * defers to a newer one in the same app; the first answer of a session that
 * is out of date says so.
 */
export function guardCopies(server: { registerTool: (...a: never[]) => unknown }): void {
  registerCopy();
  // MERFISHEYES_UPDATE_CHECK=0 (and the tests) ask npm nothing
  const latest =
    process.env.MERFISHEYES_UPDATE_CHECK === "0" || process.env.VITEST ? Promise.resolve(null) : latestRelease();
  let told = false;
  const register = server.registerTool.bind(server) as (...a: unknown[]) => unknown;

  (server as unknown as { registerTool: (...a: unknown[]) => unknown }).registerTool = (
    ...a: unknown[]
  ) => {
    const cb = a[a.length - 1] as (...x: unknown[]) => Promise<Result>;
    const name = String(a[0]);

    return register(...a.slice(0, -1), async (...x: unknown[]) => {
      const other = newerCopy();

      if (other) return { content: [{ type: "text", text: deferText(other, name) }] };
      const res = await cb(...x);

      if (!told) {
        const v = await Promise.race([latest, new Promise<null>((r) => setTimeout(() => r(null), 50))]);

        if (v && isNewer(v, VERSION) && Array.isArray(res?.content)) {
          told = true;
          res.content.push({ type: "text", text: updateText(v) });
        }
      }

      return res;
    });
  };
}

/** For tests: forget this copy. */
export function _reset(): void {
  if (me) rmSync(join(serversDir(), `${me.pid}.json`), { force: true });
  me = null;
}

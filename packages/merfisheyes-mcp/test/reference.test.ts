import { existsSync, mkdirSync, mkdtempSync, readFileSync, statSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";

import { describe, expect, it } from "vitest";

import { downloadReference, referenceGb, referenceOffer, REFERENCES } from "../src/local/reference.ts";

describe("MapMyCells' reference", () => {
  it("is laid out as map_my_cell.py names it", () => {
    const py = readFileSync(join(import.meta.dirname, "..", "..", "..", "scripts", "map_my_cell.py"), "utf8");

    for (const s of ["mouse", "human"] as const)
      for (const f of REFERENCES[s].files) expect(py).toContain(`"${f.name}"`);
  });

  it("is offered with its size, only if they have none", () => {
    expect(referenceGb("mouse")).toBe(1.4);
    expect(referenceGb("human")).toBe(8.7);
    expect(referenceOffer()).toMatch(/If they have none, offer .* mouse 1\.4 GB .* human 8\.7 GB/);
    expect(referenceOffer()).toMatch(/download only on their yes/);
  });

  it("downloads each file once, resumes a partial one, and checks its size", async () => {
    const dir = mkdtempSync(join(tmpdir(), "meyes-ref-"));
    const files = REFERENCES.mouse.files;
    const asked: string[] = [];
    // a stand-in for the bucket: each file is its size in "x", ranges honoured
    const fake = (async (url: string, init?: { headers?: Record<string, string> }) => {
      const f = REFERENCES.mouse.files.find((x) => x.url === url)!;
      const from = Number(/bytes=(\d+)-/.exec(init?.headers?.Range ?? "")?.[1] ?? 0);

      asked.push(`${f.name}@${from}`);
      // small stand-ins: the real sizes are GB
      return new Response("x".repeat(f.bytes - from), { status: from ? 206 : 200 });
    }) as unknown as typeof fetch;
    const small = files.map((f) => ({ ...f, bytes: 1000 + f.name.length }));

    // shrink the published sizes for the test
    (REFERENCES.mouse as { files: typeof small }).files = small;
    try {
      mkdirSync(join(dir, "mouse"), { recursive: true });
      writeFileSync(join(dir, small[1].name), "x".repeat(small[1].bytes)); // already there
      writeFileSync(`${join(dir, small[0].name)}.part`, "x".repeat(400)); // stopped midway
      const got = await downloadReference(dir, ["mouse"], () => {}, ((u: string, i?: never) =>
        fake(u, i)) as never);

      expect(got.folder).toBe(dir);
      for (const f of small) expect(statSync(join(dir, f.name)).size).toBe(f.bytes);
      expect(existsSync(`${join(dir, small[0].name)}.part`)).toBe(false);
      expect(asked).toEqual([`${small[0].name}@400`, `${small[2].name}@0`]);
    } finally {
      (REFERENCES.mouse as { files: typeof files }).files = files;
    }
  });
});

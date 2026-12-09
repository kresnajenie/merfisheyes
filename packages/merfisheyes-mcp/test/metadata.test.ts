import { mkdirSync, mkdtempSync, readFileSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";

import { beforeAll, describe, expect, it } from "vitest";

/**
 * RAW-MERFISH step 4: what only the person knows is asked, then written into
 * the store by the pipeline's build_metadata.py. A stand-in writer (node
 * playing Python) records what it was given as build_metadata does: the
 * person's columns with source "input", tissue "unknown" and the folder's
 * name as the title otherwise.
 */
const root = mkdtempSync(join(tmpdir(), "meyes-metadata-"));
const scripts = join(root, "scripts");
const calls = join(root, "calls.log");

beforeAll(() => {
  mkdirSync(join(scripts, "metadata"), { recursive: true });
  writeFileSync(join(scripts, "prepare.py"), "");
  writeFileSync(join(scripts, "requirements.txt"), "");
  writeFileSync(
    join(scripts, "metadata", "build_metadata.py"),
    `const fs = require("fs"), path = require("path");
const [folder, flag, file] = process.argv.slice(2);
const given = JSON.parse(fs.readFileSync(file, "utf8"));
fs.appendFileSync(${JSON.stringify(calls)}, JSON.stringify(given) + "\\n");
const store = path.join(folder, "s.zarr", "zarr.json");
const root = JSON.parse(fs.readFileSync(store, "utf8"));
const answers = { unknown: "unknown", "n/a": "n/a" };
const notGiven = Object.fromEntries(Object.entries(given).filter(([, v]) => answers[v.toLowerCase()]).map(([k, v]) => [k, answers[v.toLowerCase()]]));
const values = Object.fromEntries(Object.entries(given).filter(([k]) => !(k in notGiven)));
const sources = Object.fromEntries(Object.keys(values).map((k) => [k, "input"]));
root.attributes.meyes_metadata = { title: "s", tissue: "unknown", disease: "unknown", technology: "merfish", n_obs: 3, ...values };
root.attributes.meyes_provenance = { sources: { technology: "store", ...sources }, not_given: notGiven };
fs.writeFileSync(store, JSON.stringify(root));
`,
  );
  process.env.MERFISHEYES_SCRIPTS_DIR = scripts;
  process.env.MERFISHEYES_PYTHON = process.execPath;
});

const { askForMetadata, describeMetadata, readMetadata, writeMetadata } =
  await import("../src/local/metadata.ts");

function prepared(name: string, stats = true): string {
  const folder = join(root, name);

  mkdirSync(join(folder, "s.zarr"), { recursive: true });
  writeFileSync(
    join(folder, "s.zarr", "zarr.json"),
    JSON.stringify({
      attributes: {
        meyes_metadata: { title: "s", tissue: "unknown", technology: "merfish", n_obs: 3 },
        meyes_provenance: { sources: { technology: "store" } },
      },
    }),
  );
  writeFileSync(join(folder, "mapping.json"), '{"cells":"s.zarr"}');
  if (stats) writeFileSync(join(folder, "stats.json"), "{}");

  return folder;
}

describe("a store's metadata: asked once, recorded as said", () => {
  it("says what was never asked and how to ask — the folder's name is not a title", () => {
    const meta = readMetadata(prepared("fresh"));

    expect(meta.unasked).toEqual([
      "title", "organism", "tissue", "age", "sex", "genotype",
      "condition", "license", "doi", "description",
    ]);
    expect(meta.facts).toEqual({ technology: "merfish", n_obs: 3 });
    expect(describeMetadata(meta)).toMatch(/from the data itself: technology merfish/);
    const ask = askForMetadata(meta);

    expect(ask).toMatch(/Ask the person once, in one message, one line per field/);
    expect(ask).toMatch(/^- organism: organism \(mouse, human, …\)$/m);
    expect(ask).toMatch(/"unknown" \(they do not know\) or "N\/A"/);
    expect(ask).toContain(`path="${meta.folder}"`);
    // the store itself names the same folder
    expect(readMetadata(join(meta.folder, "s.zarr")).folder).toBe(meta.folder);
  });

  it("keeps earlier answers; 'unknown' and 'N/A' are answers, never asked again", async () => {
    const folder = prepared("answers");

    let meta = await writeMetadata(folder, { organism: "mouse", tissue: "brain", age: "P56" });

    expect(meta.values).toMatchObject({ organism: "mouse", tissue: "brain", age: "P56" });
    meta = await writeMetadata(folder, { tissue: "Unknown", sex: " male ", doi: "n/a", license: "not applicable" });
    expect(meta.values).toMatchObject({ organism: "mouse", tissue: null, age: "P56", sex: "male", doi: null });
    expect(meta.said).toEqual({
      organism: "mouse", tissue: "unknown", age: "P56", sex: "male", doi: "N/A", license: "N/A",
    });
    expect(meta.unasked).toEqual(["title", "genotype", "condition", "description"]);
    // written under the index's column names, the answers carried over
    const last = readFileSync(calls, "utf8").trim().split("\n").at(-1)!;

    expect(JSON.parse(last)).toEqual({
      organism: "mouse", tissue: "unknown", timepoint: "P56", meyes_sex: "male", doi: "N/A", license: "N/A",
    });
    const text = describeMetadata(meta);

    expect(text).toMatch(/the person does not know: tissue/);
    expect(text).toMatch(/N\/A \(does not apply or not to be stored\): license, doi/);
    expect(askForMetadata(meta)).not.toMatch(/organism|tissue|doi/);
    // "" takes an answer back: it is asked again
    meta = await writeMetadata(folder, { doi: "" });
    expect(meta.unasked).toContain("doi");
  });

  it("leaves a store MERFISHEYES did not prepare alone", async () => {
    const folder = prepared("theirs", false);

    expect(() => readMetadata(folder)).toThrow(/not prepared by MERFISHEYES's pipeline/);
    await expect(writeMetadata(folder, { organism: "mouse" })).rejects.toThrow(/left alone/);
  });
});

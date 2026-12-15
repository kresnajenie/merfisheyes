import { mkdirSync, mkdtempSync, readFileSync, writeFileSync } from "node:fs";
import { request } from "node:http";
import { tmpdir } from "node:os";
import { join } from "node:path";

import { afterAll, beforeAll, describe, expect, it } from "vitest";

process.env.MERFISHEYES_URL = "https://www.merfisheyes.com";
const dir = mkdtempSync(join(tmpdir(), "meyes-preview-"));

// no earlier conversion of anything here is found
process.env.MERFISHEYES_CACHE = join(dir, "cache");

const { LocalServer, ConversionNeeded } = await import("../src/local/serve.js");
const { PREVIEW_LIST, previewKind } = await import("../src/local/preview.js");

function get(url: string): Promise<{ status: number; body: string }> {
  const u = new URL(url);

  return new Promise((ok, fail) => {
    request({ host: "127.0.0.1", port: u.port, path: u.pathname }, (res) => {
      let body = "";

      res.on("data", (c) => (body += c));
      res.on("end", () => ok({ status: res.statusCode!, body }));
    })
      .on("error", fail)
      .end();
  });
}

const srv = new LocalServer({ viewerDir: null });
const put = (path: string, body = "x") => {
  mkdirSync(join(path, ".."), { recursive: true });
  writeFileSync(path, body);
};

beforeAll(() => {
  put(join(dir, "loose", "sample.h5ad"), "HDF5");
  put(join(dir, "loose", "notes.txt"), "private");
  put(join(dir, "molecules.parquet"));
  put(join(dir, "xenium", "cells.csv.gz"));
  put(join(dir, "xenium", "cell_feature_matrix.h5"));
  put(join(dir, "xenium", "transcripts.parquet"));
  put(join(dir, "xenium", ".hidden", "x.txt"));
  put(join(dir, "merscope", "cell_metadata.csv"));
  put(join(dir, "merscope", "cell_by_gene.csv"));
  put(join(dir, "visium", "spatial", "tissue_positions.csv"));
});

afterAll(() => srv.close());

describe("browser preview of raw data", () => {
  it("knows what the browser preview reads, and what only a conversion shows", () => {
    expect(previewKind(join(dir, "loose", "sample.h5ad"))).toBe("h5ad");
    expect(previewKind(join(dir, "loose"))).toBe("h5ad");
    expect(previewKind(join(dir, "molecules.parquet"))).toBe("molecules");
    expect(previewKind(join(dir, "xenium"))).toBe("xenium");
    expect(previewKind(join(dir, "merscope"))).toBe("merscope");
    expect(previewKind(join(dir, "visium"))).toBeNull();
  });

  it("opens an .h5ad as a preview: its file only, listed, nothing converted", async () => {
    const { share, converted } = await srv.open(join(dir, "loose", "sample.h5ad"));

    expect(converted).toBeNull();
    expect(share.preview).toBe("h5ad");
    expect(srv.link(share)).toContain("&preview=1");
    const list = await get(`${share.url}/${PREVIEW_LIST}`);

    expect(JSON.parse(list.body)).toEqual({
      name: "loose",
      kind: "h5ad",
      files: [{ path: "sample.h5ad", size: 4 }],
    });
    expect((await get(`${share.url}/sample.h5ad`)).body).toBe("HDF5");
    // its folder's other files are not served
    expect((await get(`${share.url}/notes.txt`)).status).toBe(404);
  });

  it("lists a Xenium export's files, never its hidden folders", async () => {
    const { share } = await srv.open(join(dir, "xenium"));
    const files = JSON.parse((await get(`${share.url}/${PREVIEW_LIST}`)).body)
      .files.map((f: { path: string }) => f.path)
      .sort();

    expect(share.preview).toBe("xenium");
    expect(files).toEqual([
      "cell_feature_matrix.h5",
      "cells.csv.gz",
      "transcripts.parquet",
    ]);
  });

  it("does not convert without being asked; a store needs no preview", async () => {
    await expect(srv.open(join(dir, "visium"))).rejects.toBeInstanceOf(
      ConversionNeeded,
    );
    const store = join(dir, "store");

    put(join(store, "zarr.json"), "{}");
    const { share } = await srv.open(store);

    expect(share.preview).toBeUndefined();
    expect(srv.link(share)).not.toContain("preview");
  });

  it("refuses an analysis on a preview, saying to ask before converting", async () => {
    await srv.open(join(dir, "merscope"));
    expect(() => srv.dataset(join(dir, "merscope"))).toThrow(
      /preview of the raw files.*convert=true/,
    );
  });

  it("serves the listing under the name the site's page reads", () => {
    const site = readFileSync(
      join(import.meta.dirname, "../../../lib/local/raw-preview.ts"),
      "utf8",
    );

    expect(site).toContain(`PREVIEW_LIST = "${PREVIEW_LIST}"`);
  });
});

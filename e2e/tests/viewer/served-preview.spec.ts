import {
  test,
  expect,
  datasetsByTier,
  absPath,
  annotate,
  assertCount,
  assertEqual,
  readHooks,
  assertCanvasRendered,
} from "../../fixtures/merfish-fixtures";

/**
 * Raw data served from "the person's computer" by the MCP package
 * (packages/merfisheyes-mcp, `meyes_open_local` without convert) and previewed
 * by the site as it is: `/open?url=<served>&preview=1` reads the files the
 * drag-and-drop adapters read (lib/local/open-preview.ts) and opens the same
 * from-local viewer, with the same counts as a dropped file. Nothing is
 * converted, so no Python is needed.
 */

const RAW = new Set(["h5ad", "xenium", "merscope", "single-molecule"]);
const datasets = datasetsByTier("tiny").filter((d) => RAW.has(d.format));

type Server = {
  open(path: string): Promise<{ share: { url: string; preview?: string } }>;
  close(): Promise<void>;
};
let srv: Server;

test.beforeAll(async ({ baseURL }) => {
  // the package answers CORS for the site it talks to: this test's server
  process.env.MERFISHEYES_URL = baseURL!;
  const { LocalServer } = await import(
    "../../../packages/merfisheyes-mcp/src/local/serve.ts"
  );

  srv = new LocalServer({ viewerDir: null }) as unknown as Server;
});

test.afterAll(async () => {
  await srv?.close();
});

for (const ds of datasets) {
  test(`@quick served preview: ${ds.id} (${ds.format})`, async ({ page }, testInfo) => {
    annotate(testInfo, ds.id, ds.format);
    const { share } = await srv.open(absPath(ds));

    expect(share.preview, "served as a preview, not converted").toBeTruthy();

    await test.step("open the served raw data in the site's viewer", async () => {
      await page.goto(`/open?url=${encodeURIComponent(share.url)}&preview=1`);
      await page.waitForURL(
        ds.dataType === "single_molecule" ? "**/sm-viewer/from-local**" : "**/viewer/from-local**",
        { timeout: 120_000 },
      );
    });

    await test.step("the counts a dropped file gives", async () => {
      await expect
        .poll(async () => (await readHooks(page))?.stats?.dataType ?? null, { timeout: 60_000 })
        .toBe(ds.dataType);
      const hooks = await readHooks(page);
      const ctx = { dataset: ds.id, format: ds.format, step: "served preview counts" };

      assertEqual(hooks!.stats!.dimensions, ds.expected.dimensions, ctx);
      assertCount(hooks!.stats!.geneCount ?? -1, ds.expected.genes, ctx);
      if (ds.dataType === "single_cell" && ds.expected.cells != null)
        assertCount(hooks!.stats!.pointCount ?? -1, ds.expected.cells, ctx);
    });

    await test.step("it draws", async () => {
      await assertCanvasRendered(page, ds);
    });
  });
}

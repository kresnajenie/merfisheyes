import {
  expect,
  SELECTORS,
  startSpatialDataServer,
  storeUrl,
  test,
} from "../../fixtures/merfish-fixtures";
import { firstContent, layer, settledAfter } from "../../helpers/budgets";
import { type FixtureServer } from "../../helpers/fixture-server";

/**
 * A store whose cell outlines carry a tile index (SpatialData RFC 4, as
 * the reference implementation writes it: make-tiny-tiled-shapes.py). The
 * viewer finds the file beside the index and reads it by row group, never
 * whole. Tagged @quick.
 */

let server: FixtureServer;

test.beforeAll(async () => {
  server = await startSpatialDataServer();
});
test.afterAll(() => server.close());

test("@quick tiled cell shapes (RFC 4) are read by row group and drawn", async ({
  page,
}) => {
  await page.goto(
    `/spatialdata-viewer/from-s3?url=${encodeURIComponent(
      storeUrl(server, { cells: true, shapes: "tiled" }),
    )}`,
  );
  await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
    timeout: 120_000,
  });
  await firstContent(page, "table");
  // The tiny store is under the width at which polygons are drawn
  const at = await firstContent(page, "shapes");

  await settledAfter(page, "shapes", at - 1);
  // All 30 cells have an outline, in the file's four row groups
  expect((await layer(page, "shapes"))!.drawn).toBe(30);

  const file = server.requests.filter((r) =>
    r.path.endsWith("/shapes/cell_boundaries/spatial/shapes.parquet"),
  );

  // The footer, then the row groups (reads this close are merged into one)
  expect(file.length).toBeGreaterThanOrEqual(2);
  expect(file.every((r) => r.range && r.status === 206)).toBe(true);
  // The plain element's file is not asked for
  expect(
    server.requests.filter((r) =>
      r.path.endsWith("/shapes/cell_boundaries/shapes.parquet"),
    ),
  ).toEqual([]);
});

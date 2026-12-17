import {
  expect,
  SELECTORS,
  startSpatialDataServer,
  storeUrl,
  test,
} from "../../fixtures/merfish-fixtures";
import { type FixtureServer } from "../../helpers/fixture-server";

/**
 * A selection can span cluster columns: what is picked in one column is
 * kept when another is opened, the legend lists it, "Any" / "All" choose
 * the union or the intersection, and the link carries it. Tagged @quick.
 */

let server: FixtureServer;

test.beforeAll(async () => {
  server = await startSpatialDataServer();
});
test.afterAll(() => server.close());

test("@quick A selection spans columns, as a union or an intersection", async ({
  page,
}) => {
  const state = () => {
    const v = new URL(page.url()).searchParams.get("v");

    return v ? Buffer.from(v, "base64url").toString() : "";
  };
  const kept = page.getByTestId("other-selection-chip");

  await page.goto(
    `/spatialdata-viewer/from-s3?url=${encodeURIComponent(
      storeUrl(server, { cells: true }),
    )}`,
  );
  await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
    timeout: 120_000,
  });

  // Switched on in the cell type panel; off, a column starts afresh
  await page.locator('button:text-is("Celltype")').click();
  await page.getByTestId("select-across-columns").click();

  // One cell type, then another column: the cell type is kept
  await page.getByRole("checkbox", { name: "microglia" }).check();
  await expect(page.getByTestId("celltype-chip")).toHaveCount(1);

  const column = page.getByRole("combobox", { name: "Cluster Column" });

  // The store's other column is a number per cell, read here as categories
  await column.fill("area");
  await page.getByRole("option", { name: "area", exact: true }).click();
  await page.getByRole("button", { name: "Treat as Categorical" }).click();
  await expect(kept).toHaveCount(1);
  await expect(kept).toHaveText("microglia");
  await expect(page.getByTestId("celltype-chip")).toHaveCount(0);
  // One of its values too: a selection in two columns
  await page.getByRole("checkbox").first().check();
  await expect(page.getByTestId("celltype-chip")).toHaveCount(1);
  await expect.poll(state).toContain('"os":{"celltype":["microglia"]}');

  // The intersection by default, and in the link; the union when chosen
  const all = page.getByRole("button", { name: "All", exact: true });
  const any = page.getByRole("button", { name: "Any", exact: true });

  await expect(all).toHaveAttribute("aria-pressed", "true");
  await expect.poll(state).toContain('"sc":"all"');
  await any.click();
  await expect.poll(state).toContain('"sc":"any"');

  // The link opens with it
  await page.reload();
  await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
    timeout: 120_000,
  });
  await expect(kept).toHaveText("microglia");
  await expect(any).toHaveAttribute("aria-pressed", "true");

  // Its chip opens the column it belongs to, selection and all
  await kept.click();
  await expect(page.getByTestId("celltype-chip")).toHaveText(/microglia/);
  await expect(kept).toHaveCount(1);
  await expect(kept).not.toHaveText("microglia");
});

test("@quick A continuous column colours the cells while cell types are ticked", async ({
  page,
}) => {
  const state = () => {
    const v = new URL(page.url()).searchParams.get("v");

    return v ? Buffer.from(v, "base64url").toString() : "";
  };
  const coloured = page.getByTestId("color-column-chip");

  await page.goto(
    `/spatialdata-viewer/from-s3?url=${encodeURIComponent(
      storeUrl(server, { cells: true }),
    )}`,
  );
  await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
    timeout: 120_000,
  });

  // "area" is a number per cell: picked under Colour by, the cell type
  // column stays open and its types can still be ticked
  await page.locator('button:text-is("Celltype")').click();
  const colourBy = page.getByTestId("color-by-column");

  // Only the continuous column is offered, known before it is read
  await expect(colourBy.locator("option")).toHaveText(["Colour by…", "area"]);
  await colourBy.selectOption("area");
  await expect(coloured).toHaveText(/area/);
  await expect(page.getByTestId("gene-scalebar")).toBeVisible();
  await page.getByRole("checkbox", { name: "microglia" }).check();
  await expect(page.getByTestId("celltype-chip")).toHaveCount(1);
  await expect.poll(state).toContain('"cc":"area"');
  await expect.poll(state).toContain('"ct":["microglia"]');

  // The link opens with both
  await page.reload();
  await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
    timeout: 120_000,
  });
  await expect(coloured).toHaveText(/area/);
  await expect(page.getByTestId("celltype-chip")).toHaveText(/microglia/);

  // Its chip removes it: the cells are their cell type colours again
  await coloured.click();
  await expect(coloured).toHaveCount(0);
  await expect(page.getByTestId("gene-scalebar")).toHaveCount(0);
  await expect.poll(state).not.toContain('"cc"');
});

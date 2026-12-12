import type { Page } from "@playwright/test";

import {
  test,
  expect,
  startSpatialDataServer,
  storeUrl,
  cellsUrl,
  libraryStoreUrl,
  SELECTORS,
} from "../../fixtures/merfish-fixtures";
import { type FixtureServer } from "../../helpers/fixture-server";

/**
 * Split-screen sync between the viewers as they are now: a cell folder, a
 * SpatialData store, an image. The button is offered when both panels have
 * something in common (lib/stores/splitScreenStore.ts syncCapabilities) and
 * what it offers works. It used to compare the viewers instead, so a cell
 * folder beside a store showed no button, and two stores or two images
 * showed one that synced nothing. Of an image, sync carries which channels
 * are on. Tagged @quick: committed tiny fixtures on a local stand-in for the
 * bucket.
 */

let server: FixtureServer;

test.beforeAll(async () => {
  server = await startSpatialDataServer();
});
test.afterAll(() => server.close());

/** The left page with the right panel opened from a URL, as a shared link does. */
function split(left: string, right: string, type: string, sync = false) {
  const url = new URL(left, "http://x");

  url.searchParams.set("splitS3Url", encodeURIComponent(right));
  url.searchParams.set("splitType", type);
  if (sync) url.searchParams.set("sync", "1");

  return url.pathname + url.search;
}

const store = (parts: Parameters<typeof storeUrl>[1]) =>
  `/spatialdata-viewer/from-s3?url=${encodeURIComponent(storeUrl(server, parts))}`;

const syncButton = (page: Page) =>
  page.getByRole("button", { name: /^(Enable|Disable) sync$/ });

/** Choose a gene in the left panel's gene list. */
async function chooseGeneOnLeft(page: Page, gene: string) {
  await page.locator(SELECTORS.geneModeButton).first().click();
  const search = page.locator(SELECTORS.geneSearchInput).first();

  await expect(search).toBeVisible();
  await search.fill(gene);
  await page.getByRole("radio", { name: gene, exact: true }).first().click();
}

const badges = (page: Page, gene: string) =>
  page.locator(`${SELECTORS.selectedGeneBadge}[data-gene="${gene}"]`);

test("@quick a cell folder beside a SpatialData store with cells offers sync", async ({
  page,
}) => {
  await page.goto(
    split(
      `/viewer/from-s3?url=${encodeURIComponent(cellsUrl(server, "split-sync"))}`,
      storeUrl(server, { cells: true }),
      "spatialdata",
    ),
  );

  await expect(syncButton(page)).toBeVisible({ timeout: 120_000 });
  await expect(syncButton(page)).toHaveAttribute("aria-pressed", "false");
});

test("@quick two SpatialData stores sync a gene chosen on the left", async ({
  page,
}) => {
  await page.goto(
    split(
      store({ cells: true }),
      storeUrl(server, { cells: true }),
      "spatialdata",
    ),
  );

  const button = syncButton(page);

  await expect(button).toBeVisible({ timeout: 120_000 });
  await button.click();
  await expect(button).toHaveAttribute("aria-pressed", "true");

  await chooseGeneOnLeft(page, "gene2");
  // The left panel's legend and the right one's both show it
  await expect(badges(page, "gene2")).toHaveCount(2, { timeout: 30_000 });
  await expect(page).toHaveURL(/[?&]sync=1/);
});

test("@quick a shared link with sync=1 opens with sync on, and it syncs", async ({
  page,
}) => {
  await page.goto(
    split(
      store({ cells: true }),
      storeUrl(server, { cells: true }),
      "spatialdata",
      true,
    ),
  );

  const button = syncButton(page);

  await expect(button).toBeVisible({ timeout: 120_000 });
  await expect(button).toHaveAttribute("aria-pressed", "true");
  // A restored sync lets both panels apply their own link first: the hooks
  // only propagate 3 s after both have loaded (useSyncVisualization)
  await page.waitForTimeout(4_000);
  await chooseGeneOnLeft(page, "gene1");
  await expect(badges(page, "gene1")).toHaveCount(2, { timeout: 30_000 });
});

test("@quick two images on their own offer sync", async ({ page }) => {
  await page.goto(
    split(
      store({ image: true }),
      storeUrl(server, { image: true }),
      "spatialdata",
    ),
  );

  await expect(page.locator(SELECTORS.imageCanvas)).toHaveCount(2, {
    timeout: 120_000,
  });
  await expect(syncButton(page)).toBeVisible();
});

test("@quick two images sync which channels are on, and keep it in the link", async ({
  page,
}) => {
  const codex = libraryStoreUrl(server, "codex");

  await page.goto(
    split(
      `/spatialdata-viewer/from-s3?url=${encodeURIComponent(codex)}`,
      codex,
      "spatialdata",
    ),
  );

  const button = syncButton(page);

  await expect(button).toBeVisible({ timeout: 120_000 });
  await button.click();
  await expect(button).toHaveAttribute("aria-pressed", "true");

  // The claim banner is sized to the window, so in a half-width panel it
  // covers the rail's Image button: put it away, as a user would
  for (const dismiss of await page
    .getByRole("button", { name: "Dismiss" })
    .all()) {
    await dismiss.click();
  }

  // One panel's channel list at a time (a click elsewhere closes it); the
  // left panel's Image button comes first in the page
  const imageButtons = page.locator(SELECTORS.imageButton);
  const cd3 = page.getByLabel("Show CD3", { exact: true });
  const openList = async (panel: 0 | 1) => {
    await imageButtons.nth(panel).click();
    await expect(cd3).toHaveCount(1);
  };

  await expect(imageButtons).toHaveCount(2);

  // On, on the left: on, on the right, and in the right panel's link
  await openList(0);
  await expect(cd3).not.toBeChecked();
  await cd3.check();
  await openList(1);
  await expect(cd3).toBeChecked();
  await expect(page).toHaveURL(/[?&]rimg=/);

  // Off, on the right: off, on the left
  await cd3.uncheck();
  await openList(0);
  await expect(cd3).not.toBeChecked();
});

/** A panel's cell settings, as its link keeps them (`v` left, `rv` right). */
function linkState(page: Page, param: "v" | "rv"): Record<string, unknown> {
  const raw = new URL(page.url()).searchParams.get(param);

  return raw ? JSON.parse(Buffer.from(raw, "base64url").toString()) : {};
}

test("@quick two stores sync each layer's settings: cells, shapes and image", async ({
  page,
}) => {
  const parts = { cells: true, shapes: true, image: true };

  await page.goto(split(store(parts), storeUrl(server, parts), "spatialdata"));
  await expect(page.locator(SELECTORS.scCanvas)).toHaveCount(2, {
    timeout: 120_000,
  });
  const button = syncButton(page);

  await expect(button).toBeVisible({ timeout: 120_000 });
  await button.click();
  await expect(button).toHaveAttribute("aria-pressed", "true");
  for (const dismiss of await page
    .getByRole("button", { name: "Dismiss" })
    .all()) {
    await dismiss.click();
  }

  // Cells: the left panel's dot size, on the right too (each panel's link
  // keeps its own)
  const dotSize = page.getByRole("slider", { name: "Dot size" }).first();

  await dotSize.focus();
  await page.keyboard.press("ArrowUp");
  await page.keyboard.press("ArrowUp");
  await expect.poll(() => linkState(page, "v").sz).toBeDefined();
  await expect
    .poll(() => linkState(page, "rv").sz)
    .toBe(linkState(page, "v").sz);

  // Shapes: filled and fainter on the left, the same on the right
  const shapesButtons = page.getByTestId("shapes-button");

  await expect(shapesButtons).toHaveCount(2);
  await shapesButtons.nth(0).click();
  const shapesPanel = page.getByTestId("shapes-panel");

  await shapesPanel
    .getByRole("button", { name: "Filled", exact: true })
    .click();
  await shapesPanel.getByLabel("Shape opacity").fill("30");
  await shapesButtons.nth(1).click();
  await expect(shapesPanel.getByLabel("Shape opacity")).toHaveValue("30");
  await expect(
    shapesPanel.getByRole("button", { name: "Filled", exact: true }),
  ).toHaveClass(/bg-default-200/);
  // And back the other way: hidden on the right, hidden on the left
  await shapesPanel.getByLabel("Show cell shapes").uncheck();
  await shapesButtons.nth(0).click();
  await expect(shapesPanel.getByLabel("Show cell shapes")).not.toBeChecked();
  await shapesButtons.nth(0).click();

  // Image: a channel's colour, by label, on both
  const imageButtons = page.locator(SELECTORS.imageButton);

  await expect(imageButtons).toHaveCount(2);
  await imageButtons.nth(0).click();
  const colour = page.getByLabel(/colour, hex$/).first();
  const label = (await colour.getAttribute("aria-label"))!;

  await colour.fill("#ff8800");
  await colour.press("Enter");
  await imageButtons.nth(1).click();
  await expect(page.getByLabel(label, { exact: true })).toHaveValue(
    /#?ff8800/i,
  );
});

test("@quick two stores' molecules sync opacity and dot size", async ({
  page,
}) => {
  const parts = { points: true };

  await page.goto(split(store(parts), storeUrl(server, parts), "spatialdata"));
  await expect(page.locator(SELECTORS.smCanvas)).toHaveCount(2, {
    timeout: 120_000,
  });
  const button = syncButton(page);

  await expect(button).toBeVisible({ timeout: 120_000 });
  await button.click();
  await expect(button).toHaveAttribute("aria-pressed", "true");

  // Left first in the page, right second
  const opacity = page.getByRole("slider", { name: "Molecule opacity" });

  await expect(opacity).toHaveCount(2);
  await opacity.nth(0).focus();
  await page.keyboard.press("Home");
  const left = await opacity.nth(0).inputValue();

  expect(Number(left)).toBeLessThan(1);
  await expect(opacity.nth(1)).toHaveValue(left);

  const size = page.getByRole("slider", { name: "Dot size" });

  await expect(size).toHaveCount(2);
  await size.nth(1).focus();
  await page.keyboard.press("ArrowUp");
  await page.keyboard.press("ArrowUp");
  const right = await size.nth(1).inputValue();

  await expect(size.nth(0)).toHaveValue(right);
  expect(Number(right)).not.toBe(1);
});

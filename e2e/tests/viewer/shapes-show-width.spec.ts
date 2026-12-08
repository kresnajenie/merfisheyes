import {
  expect,
  SELECTORS,
  startSpatialDataServer,
  storeUrl,
  test,
} from "../../fixtures/merfish-fixtures";
import { type FixtureServer } from "../../helpers/fixture-server";

/**
 * How far out the cells' shapes are drawn is "Shapes shown up to" in
 * Advanced settings: 2 mm across unless changed, and kept in the link.
 * (That the layer honours the width is a unit test: the tiny store is
 * narrower than the least the slider goes to.) Tagged @quick.
 */

let server: FixtureServer;

test.beforeAll(async () => {
  server = await startSpatialDataServer();
});
test.afterAll(() => server.close());

test("@quick Shapes shown up to is set in Advanced settings and kept in the link", async ({
  page,
}) => {
  await page.goto(
    `/spatialdata-viewer/from-s3?url=${encodeURIComponent(
      storeUrl(server, { cells: true, shapes: true }),
    )}`,
  );
  await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
    timeout: 120_000,
  });
  const advanced = page.getByRole("button", { name: "Advanced settings" });

  await advanced.click();
  const slider = page.getByRole("slider", {
    name: "Shapes shown up to (mm across)",
  });

  await expect(slider).toHaveValue("2");
  await slider.focus();
  await page.keyboard.press("End");
  await expect(slider).toHaveValue("20");
  await expect
    .poll(() => {
      const v = new URL(page.url()).searchParams.get("v");

      return v ? Buffer.from(v, "base64url").toString() : "";
    })
    .toContain('"shapesShowWidthMm":20');

  // The link opens with it, and the shapes panel has no "zoom in" to say
  await page.reload();
  await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
    timeout: 120_000,
  });
  await advanced.click();
  await expect(slider).toHaveValue("20");
  await page.keyboard.press("Escape");
  await page.getByTestId("shapes-button").click();
  await expect(page.getByLabel("Show cell shapes")).toBeChecked();
  await expect(page.getByText(/Zoom in to under/)).toHaveCount(0);
});

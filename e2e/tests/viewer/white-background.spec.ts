import {
  expect,
  SELECTORS,
  startSpatialDataServer,
  storeUrl,
  test,
} from "../../fixtures/merfish-fixtures";
import { type FixtureServer } from "../../helpers/fixture-server";

/**
 * "White background" in Advanced settings turns the scene behind the cells
 * white, and the browser keeps the choice. Tagged @quick.
 */

let server: FixtureServer;

test.beforeAll(async () => {
  server = await startSpatialDataServer();
});
test.afterAll(() => server.close());

test("@quick The scene's background can be white, and stays so", async ({
  page,
}) => {
  const canvas = page.locator(SELECTORS.scCanvas).first();
  const open = async () => {
    await page.goto(
      `/spatialdata-viewer/from-s3?url=${encodeURIComponent(
        storeUrl(server, { cells: true }),
      )}`,
    );
    await expect(canvas).toBeVisible({ timeout: 120_000 });
  };
  // A pixel of the scene away from the cells and the panels, left of centre
  const background = async () => {
    const png = (await canvas.screenshot()).toString("base64");

    return page.evaluate(async (b64) => {
      const img = new Image();

      img.src = `data:image/png;base64,${b64}`;
      await img.decode();
      const c = document.createElement("canvas");

      c.width = img.width;
      c.height = img.height;
      const g = c.getContext("2d")!;

      g.drawImage(img, 0, 0);

      return Array.from(
        g
          .getImageData(
            Math.floor(img.width * 0.25),
            Math.floor(img.height * 0.5),
            1,
            1,
          )
          .data.slice(0, 3),
      );
    }, png);
  };
  // The gear at the top right, found by its icon
  const advanced = page
    .locator("button")
    .filter({ has: page.locator('path[d^="M9.594 3.94"]') });
  const toggle = page.getByTestId("white-background");

  await open();
  await expect.poll(background).toEqual([0, 0, 0]);

  await advanced.click();
  await toggle.click();
  await expect.poll(background).toEqual([255, 255, 255]);

  // Opened again, it is still white
  await open();
  await expect.poll(background).toEqual([255, 255, 255]);
});

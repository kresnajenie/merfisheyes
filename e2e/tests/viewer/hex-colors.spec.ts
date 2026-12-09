import {
  expect,
  SELECTORS,
  startSpatialDataServer,
  storeUrl,
  test,
} from "../../fixtures/merfish-fixtures";
import { type FixtureServer } from "../../helpers/fixture-server";

/**
 * Colours as hex: a chip's picker shows its colour as hex and takes a typed
 * or pasted one, and the legend's "Colours { }" box gives the colours as
 * JSON and takes a pasted mapping (JSON or a Python dict). Tagged @quick.
 */

let server: FixtureServer;

test.beforeAll(async () => {
  server = await startSpatialDataServer();
});
test.afterAll(() => server.close());

test("@quick cell type colours are set by hex and by a pasted mapping", async ({
  page,
}) => {
  await page.goto(
    `/spatialdata-viewer/from-s3?url=${encodeURIComponent(
      storeUrl(server, { cells: true }),
    )}`,
  );
  await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
    timeout: 120_000,
  });
  await page.locator('button:text-is("Celltype")').click();
  await page.getByRole("checkbox", { name: "microglia" }).check();
  await page.keyboard.press("Escape");

  const chip = page.getByTestId("celltype-chip");

  await expect(chip).toHaveCount(1);

  // The picker's field is the hex, and typing one sets the colour
  await chip.click();
  const hex = page.getByRole("textbox", { name: "Hex colour" });

  await expect(hex).toHaveValue(/^#[0-9A-Fa-f]{6}$/);
  await hex.fill("12ab34");
  await expect(chip).toHaveCSS("background-color", "rgb(18, 171, 52)");
  // Half a hex changes nothing
  await hex.fill("#ff00");
  await expect(chip).toHaveCSS("background-color", "rgb(18, 171, 52)");
  await page.getByRole("button", { name: "Close" }).click();
  await expect(hex).toBeHidden();

  // The box opens with the colours as JSON, the one just set among them
  await page.getByRole("button", { name: "Colours { }" }).click();
  const box = page.getByRole("textbox", { name: "Colours as JSON" });

  await expect(box).toHaveValue(/"microglia": "#12ab34"/i);

  // A Python dict, with a name this column does not have
  await box.fill("{'microglia': '#0000FF', 'nope': '#111111', 'bad': 'blue',}");
  await page.getByRole("button", { name: "Apply" }).click();
  await expect(chip).toHaveCSS("background-color", "rgb(0, 0, 255)");
  await expect(page.getByRole("status")).toContainText("1 set");
  await expect(page.getByRole("status")).toContainText("1 not here: nope");
  await expect(page.getByRole("status")).toContainText(
    "1 not a hex colour: bad",
  );

  // Not a mapping at all
  await box.fill("microglia #0000ff");
  await page.getByRole("button", { name: "Apply" }).click();
  await expect(page.getByRole("status")).toContainText("Not a mapping");
});

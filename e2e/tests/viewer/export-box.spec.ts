import {
  expect,
  SELECTORS,
  startSpatialDataServer,
  storeUrl,
  test,
} from "../../fixtures/merfish-fixtures";
import { type FixtureServer } from "../../helpers/fixture-server";

/**
 * The export box: its own button at the top right (and B), a frame of an
 * exact size laid on the tissue that follows it through pans and zooms, is
 * resized by its handles or by typing, and saves what it frames as a PNG.
 * Tagged @quick.
 */

let server: FixtureServer;

test.beforeAll(async () => {
  server = await startSpatialDataServer();
});
test.afterAll(() => server.close());

test("@quick the export box frames a region, follows it and saves it", async ({
  page,
}) => {
  await page.goto(
    `/spatialdata-viewer/from-s3?url=${encodeURIComponent(
      storeUrl(server, { cells: true }),
    )}`,
  );
  const canvas = page.locator(SELECTORS.scCanvas).first();

  await expect(canvas).toBeVisible({ timeout: 120_000 });
  await page.waitForFunction(
    () => (window as any).__merfish?.renderComplete != null,
    undefined,
    { timeout: 120_000 },
  );

  const box = page.getByTestId("export-box");
  const width = page.getByRole("textbox", { name: "Width (mm)" });
  const height = page.getByRole("textbox", { name: "Height (mm)" });
  const rect = async () => (await box.boundingBox())!;
  const mm = async () => [
    Number(await width.inputValue()),
    Number(await height.inputValue()),
  ];

  // The button shows it, in the middle of the view, square
  await expect(box).toHaveCount(0);
  await page.getByRole("button", { name: "Export box" }).click();
  await expect(box).toBeVisible();
  const view = (await canvas.boundingBox())!;
  const first = await rect();
  const [w0, h0] = await mm();

  expect(w0).toBeGreaterThan(0);
  expect(h0).toBe(w0);
  expect(Math.abs(first.width - first.height)).toBeLessThan(2);
  expect(
    Math.abs(first.x + first.width / 2 - (view.x + view.width / 2)),
  ).toBeLessThan(3);

  // Dragging the right edge widens it; the left edge stays put
  const handle = page.getByTestId("export-box-handle-1,0");
  const grip = (await handle.boundingBox())!;

  await page.mouse.move(grip.x + grip.width / 2, grip.y + grip.height / 2);
  await page.mouse.down();
  await page.mouse.move(grip.x + grip.width / 2 + 60, grip.y + 5, { steps: 5 });
  await page.mouse.up();
  const wider = await rect();
  const [w1, h1] = await mm();

  expect(wider.width).toBeGreaterThan(first.width + 50);
  expect(Math.abs(wider.x - first.x)).toBeLessThan(2);
  expect(w1).toBeGreaterThan(w0);
  expect(h1).toBe(h0);

  // It is hollow: the scene is what is under the pointer inside it
  expect(
    await page.evaluate(
      ([x, y]) => document.elementFromPoint(x, y)?.tagName,
      [wider.x + wider.width / 2, wider.y + wider.height / 2],
    ),
  ).toBe("CANVAS");

  // The grip in its bar moves it
  const move = (await page.getByTestId("export-box-grip").boundingBox())!;

  await page.mouse.move(move.x + move.width / 2, move.y + move.height / 2);
  await page.mouse.down();
  await page.mouse.move(move.x + move.width / 2 - 40, move.y + 30, {
    steps: 5,
  });
  await page.mouse.up();
  const moved = await rect();

  expect(Math.abs(moved.x - (wider.x - 40))).toBeLessThan(3);
  expect(Math.abs(moved.width - wider.width)).toBeLessThan(2);

  // Zooming in: the same mm, more pixels — it stays on its region
  // (with the pointer inside the box: the wheel goes to the scene)
  await page.mouse.move(
    moved.x + moved.width / 2,
    moved.y + moved.height / 2,
  );
  for (let i = 0; i < 3; i++) await page.mouse.wheel(0, -120);
  await expect
    .poll(async () => (await rect()).width)
    .toBeGreaterThan(wider.width * 1.2);
  expect(await mm()).toEqual([w1, h1]);

  // Typing a size sets it
  const zoomed = await rect();

  await width.fill(String(w1 / 2));
  await width.press("Enter");

  await expect
    .poll(async () => (await rect()).width)
    .toBeLessThan(zoomed.width * 0.6);

  // F puts it back in the middle of the view, whole
  await page.keyboard.press("f");
  await expect
    .poll(async () => {
      const r = await rect();

      return (
        Math.abs(r.x + r.width / 2 - (view.x + view.width / 2)) < 3 &&
        r.x > view.x &&
        r.y > view.y &&
        r.y + r.height < view.y + view.height
      );
    })
    .toBe(true);

  // Save: a PNG of the framed pixels
  const framed = await rect();
  const [download] = await Promise.all([
    page.waitForEvent("download"),
    page.keyboard.press("ControlOrMeta+s"),
  ]);

  expect(download.suggestedFilename()).toMatch(/^box-.*mm-.*\.png$/);
  const stream = await download.createReadStream();
  const chunks: Buffer[] = [];

  for await (const chunk of stream) chunks.push(chunk as Buffer);
  const png = Buffer.concat(chunks);
  const dpr = await page.evaluate(() => window.devicePixelRatio);

  // IHDR: width and height at bytes 16 and 20
  expect(Math.abs(png.readUInt32BE(16) - framed.width * dpr)).toBeLessThan(3);
  expect(Math.abs(png.readUInt32BE(20) - framed.height * dpr)).toBeLessThan(3);

  // B hides it; the camera panel no longer has a section for it
  await page.keyboard.press("b");
  await expect(box).toHaveCount(0);
  await page.keyboard.press("b");
  await expect(box).toBeVisible();
});

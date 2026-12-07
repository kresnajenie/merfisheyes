import {
  expect,
  SELECTORS,
  startSpatialDataServer,
  storeUrl,
  test,
} from "../../fixtures/merfish-fixtures";
import { type FixtureServer } from "../../helpers/fixture-server";

/**
 * The camera is part of the link: once the view is moved, the link carries
 * where it stands, and opening that link lands on the same view. Before any
 * move there is no camera in the link. Tagged @quick.
 */

let server: FixtureServer;

test.beforeAll(async () => {
  server = await startSpatialDataServer();
});
test.afterAll(() => server.close());

type Page = import("@playwright/test").Page;

/** Camera position x, y, z, fov, aspect, then target x, y, z. */
const camera = (page: Page) =>
  page.evaluate(() => (window as any).__merfish.camera() as number[]);

/** The `cam` field of the link's `v=`, or null. */
const linkCamera = (page: Page): number[] | null => {
  const v = new URL(page.url()).searchParams.get("v");

  if (!v) return null;
  const json = Buffer.from(
    v.replace(/-/g, "+").replace(/_/g, "/"),
    "base64",
  ).toString("utf8");

  return (JSON.parse(json).cam as number[] | undefined) ?? null;
};

async function expectCameraToSurviveTheLink(page: Page, canvas: string) {
  await expect(page.locator(canvas).first()).toBeVisible({ timeout: 120_000 });
  await page.waitForFunction(
    () => typeof (window as any).__merfish?.camera === "function",
    undefined,
    { timeout: 120_000 },
  );
  // Let the scene's own framing and the first link write go by: no camera yet
  await page.waitForTimeout(1500);
  expect(linkCamera(page)).toBeNull();
  const opened = await camera(page);

  // Zoom in off-centre, so both the position and the target move
  const box = (await page.locator(canvas).first().boundingBox())!;

  await page.mouse.move(box.x + box.width * 0.7, box.y + box.height * 0.35);
  for (let i = 0; i < 4; i++) await page.mouse.wheel(0, -120);

  await expect.poll(() => linkCamera(page)).not.toBeNull();
  // The link follows the camera until it rests
  let moved = await camera(page);

  await expect
    .poll(async () => {
      const now = await camera(page);
      const cam = linkCamera(page)!;
      const still = now.every((v, i) => Math.abs(v - moved[i]) < 1e-6);

      moved = now;

      return (
        still &&
        Math.abs(cam[2] - now[2]) <= Math.abs(now[2]) * 1e-4 &&
        Math.abs(cam[0] - now[0]) <= Math.abs(now[2]) * 1e-4
      );
    })
    .toBe(true);
  expect(moved[2]).toBeLessThan(opened[2] * 0.9);

  // Open the link afresh: the same view, not the default framing
  const link = page.url();

  await page.goto("about:blank");
  await page.goto(link);
  await expect(page.locator(canvas).first()).toBeVisible({ timeout: 120_000 });
  const tolerance = Math.abs(moved[2]) * 1e-3;

  await expect
    .poll(
      async () => {
        const now = await page.evaluate(
          () => (window as any).__merfish?.camera?.() as number[] | undefined,
        );

        return (
          !!now &&
          [0, 1, 2, 5, 6, 7].every(
            (i) => Math.abs(now[i] - moved[i]) <= tolerance,
          )
        );
      },
      { timeout: 120_000 },
    )
    .toBe(true);
  // and it stays in the link
  expect(linkCamera(page)).not.toBeNull();
}

test("@quick the cell viewer's camera survives the link", async ({ page }) => {
  await page.goto(
    `/spatialdata-viewer/from-s3?url=${encodeURIComponent(
      storeUrl(server, { cells: true }),
    )}`,
  );
  await expectCameraToSurviveTheLink(page, SELECTORS.scCanvas);
});

test("@quick the molecule viewer's camera survives the link", async ({
  page,
}) => {
  await page.goto(
    `/sm-viewer/from-s3?url=${encodeURIComponent(`${server.url}/molecules`)}`,
  );
  await expectCameraToSurviveTheLink(page, SELECTORS.smCanvas);
});

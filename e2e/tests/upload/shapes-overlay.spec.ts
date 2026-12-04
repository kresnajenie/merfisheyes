import {
  test,
  expect,
  getDataset,
  annotate,
  loadLocalDataset,
  uploadAndSave,
  openSavedDataset,
  startSpatialDataServer,
  storeUrl,
} from "../../fixtures/merfish-fixtures";
import { signInDev } from "../../helpers/auth";
import { type FixtureServer } from "../../helpers/fixture-server";

/**
 * The owner of a single cell dataset overlays the cell outlines of a public
 * SpatialData store on it, by the store's link, from the Overlay dialog.
 * Tagged @upload (needs Postgres + S3); the store is served by a local
 * stand-in for a public bucket.
 */

const UPLOAD_ENABLED = process.env.E2E_UPLOAD === "1";

test.describe("@upload shapes overlay", () => {
  test.skip(
    !UPLOAD_ENABLED,
    "Set E2E_UPLOAD=1 (and start docker infra) to run upload tests.",
  );

  let server: FixtureServer;

  test.beforeAll(async () => {
    server = await startSpatialDataServer();
  });
  test.afterAll(() => server?.close());

  test("owner draws a public store's cell outlines with their cells", async ({
    page,
  }, testInfo) => {
    // Its cells keep their raw coordinates, which outlines are placed in
    const ds = getDataset("h5ad-tiny");
    const store = storeUrl(server, { cells: true, shapes: true });

    annotate(testInfo, ds.id, ds.format);
    await signInDev(page, `e2e-shapes-${Date.now()}@example.com`);
    await loadLocalDataset(page, ds);
    const { datasetId } = await uploadAndSave(page, ds, {
      name: "e2e-shapes-overlay",
    });
    const stored = async () =>
      (
        await (
          await page.request.get(`/api/datasets/${datasetId}/overlay`)
        ).json()
      ).shapes;

    await openSavedDataset(page, ds, datasetId);
    // No outlines of its own: no shapes button yet
    await expect(page.getByTestId("shapes-button")).toHaveCount(0);

    await test.step("a link with no cell outlines is refused", async () => {
      await page.getByRole("button", { name: "Manage overlays" }).click();
      const section = page.getByTestId("shapes-overlay");

      await section
        .getByRole("textbox", { name: "Shapes by link" })
        .fill(storeUrl(server, { cells: true }));
      await section.getByRole("button", { name: "Add shapes by link" }).click();
      await expect(page.getByText(/No cell outlines there/)).toBeVisible();
      expect(await stored()).toBeNull();
    });

    await test.step("the store's link is saved, and its outlines are a layer", async () => {
      const section = page.getByTestId("shapes-overlay");

      await section
        .getByRole("textbox", { name: "Shapes by link" })
        .fill(store);
      await section.getByRole("button", { name: "Add shapes by link" }).click();
      // The viewer reopens with the overlay
      await expect.poll(stored).toBe(store);
      await expect(page.getByTestId("shapes-button")).toBeVisible({
        timeout: 120_000,
      });
    });

    await test.step("removed, the layer is gone", async () => {
      await page.getByRole("button", { name: "Manage overlays" }).click();
      await page.getByRole("button", { name: "Remove shapes overlay" }).click();
      await expect.poll(stored).toBeNull();
      await expect(page.getByTestId("shapes-button")).toHaveCount(0, {
        timeout: 120_000,
      });
    });
  });
});

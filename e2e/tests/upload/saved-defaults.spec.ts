import {
  test,
  expect,
  makeBundle,
  SELECTORS,
} from "../../fixtures/merfish-fixtures";
import { signInDev } from "../../helpers/auth";

/**
 * "Save current view as default" on a SpatialData store, which is what a
 * server upload becomes: the saved view is the one the dataset opens with
 * next time (https://github.com/kresnajenie/merfisheyes/issues/206). Tagged
 * @upload (needs Postgres + S3).
 */

const UPLOAD_ENABLED = process.env.E2E_UPLOAD === "1";

test.describe("@upload a store's saved view", () => {
  test.skip(
    !UPLOAD_ENABLED,
    "Set E2E_UPLOAD=1 (and start docker infra) to run upload tests.",
  );

  test("is the view the store opens with next time", async ({ page }) => {
    const name = `e2e-defaults-${Date.now()}`;

    await signInDev(page, `e2e-defaults-${Date.now()}@example.com`);
    await page.goto("/", { waitUntil: "domcontentloaded" });
    await page
      .locator("#sc-file-input-folder")
      .setInputFiles(makeBundle({ cells: "spatialdata" }));
    await page.waitForURL(/\/viewer\/from-local/, { timeout: 120_000 });
    await page.locator(SELECTORS.uploadSaveButton).first().click();
    await page.getByLabel(/Project name|Dataset name/).fill(name);
    await page.getByRole("button", { name: "Upload", exact: true }).click();
    await expect(page.getByTestId("bundle-saved")).toBeVisible({
      timeout: 180_000,
    });
    await page.getByText("Open the saved dataset").click();
    await page.waitForURL(/\/spatialdata-viewer\/ds_/, { timeout: 60_000 });
    await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
      timeout: 120_000,
    });

    const camera = page.getByRole("button", { name: "Camera controls" });
    const mode = (m: "2D" | "3D") =>
      page.getByRole("button", { name: m, exact: true });
    const flipX = page.getByRole("button", { name: /Horizontal/ });

    await test.step("it opens in 2D, not flipped", async () => {
      await camera.click();
      await expect(mode("2D")).toHaveAttribute("aria-pressed", "true");
    });

    await test.step("save 3D and a flip as the default", async () => {
      await mode("3D").click();
      await expect(mode("3D")).toHaveAttribute("aria-pressed", "true");
      await flipX.click();
      await page
        .getByRole("button", { name: "Save current view as default" })
        .click();
      await expect(
        page.getByText("Saved as this dataset's defaults."),
      ).toBeVisible();
    });

    await test.step("opened again from a clean link, it is 3D", async () => {
      const id = new URL(page.url()).pathname.split("/").pop()!;

      // The link alone: no view state carried over in the URL
      await page.goto(`/spatialdata-viewer/${id}`);
      await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
        timeout: 120_000,
      });
      const record = await (
        await page.request.get(`/api/datasets/${id}`)
      ).json();

      expect(record.viewerConfig).toMatchObject({
        viewMode: "3D",
        flipX: true,
      });
      await camera.click();
      await expect(mode("3D")).toHaveAttribute("aria-pressed", "true");
    });

    await test.step("a saved column other than the store's own first pick is drawn", async () => {
      const id = new URL(page.url()).pathname.split("/").pop()!;

      // The store opens with "celltype" loaded; "area" has to be fetched
      expect(
        (
          await page.request.patch(`/api/ingest/mine/${id}`, {
            data: { viewerConfig: { version: 1, priorityColumn: "area" } },
          })
        ).ok(),
      ).toBe(true);
      await page.goto(`/spatialdata-viewer/${id}`);
      await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
        timeout: 120_000,
      });
      // Its values are there: the panel knows it is a number column. With
      // only the name it showed an empty cell-type list, and no cells
      await page.locator('button:text-is("Celltype")').click();
      await expect(
        page.getByRole("button", { name: "Treat as Categorical" }),
      ).toBeVisible({ timeout: 30_000 });
    });

    await test.step("a saved view that names no column opens on the best one", async () => {
      const id = new URL(page.url()).pathname.split("/").pop()!;

      // What the upload's "open in 3D" alone saves; the column was "undefined"
      expect(
        (
          await page.request.patch(`/api/ingest/mine/${id}`, {
            data: { viewerConfig: { version: 1, viewMode: "3D" } },
          })
        ).ok(),
      ).toBe(true);
      await page.goto(`/spatialdata-viewer/${id}`);
      await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
        timeout: 120_000,
      });
      await page.locator('button:text-is("Celltype")').click();
      // Its cell types are listed; with no column the list was empty
      await expect(page.getByText("microglia", { exact: true })).toBeVisible({
        timeout: 30_000,
      });
    });

    await test.step("selected cell types and the camera pose are saved and come back", async () => {
      const id = new URL(page.url()).pathname.split("/").pop()!;
      const chips = page.getByTestId("celltype-chip");
      const saveView = async () => {
        await page
          .getByRole("button", { name: "Save current view as default" })
          .click();
        await expect(
          page.getByText("Saved as this dataset's defaults."),
        ).toBeVisible();

        return (await (await page.request.get(`/api/datasets/${id}`)).json())
          .viewerConfig;
      };

      // One cell type of the many, and the 3D view turned off its default
      await page.getByRole("checkbox", { name: "microglia" }).check();
      await expect(chips).toHaveCount(1);
      await page.keyboard.press("Escape");

      const box = (await page
        .locator(SELECTORS.scCanvas)
        .first()
        .boundingBox())!;
      const x = box.x + box.width * 0.7;
      const y = box.y + box.height * 0.6;

      await page.mouse.move(x, y);
      await page.mouse.down();
      await page.mouse.move(x + 120, y + 60, { steps: 10 });
      await page.mouse.up();

      await camera.click();
      const saved = await saveView();

      expect(saved.selectedCelltypes).toEqual(["microglia"]);
      // Turned: the default looks straight down, position above the target
      expect(
        Math.abs(saved.camera.position[0] - saved.camera.target[0]) +
          Math.abs(saved.camera.position[1] - saved.camera.target[1]),
      ).toBeGreaterThan(0);

      await page.goto(`/spatialdata-viewer/${id}`);
      await expect(page.locator(SELECTORS.scCanvas).first()).toBeVisible({
        timeout: 120_000,
      });
      await expect(chips).toHaveCount(1);
      await expect(chips.first()).toContainText("microglia");

      // Saved again untouched, the pose is the one it opened on
      await camera.click();
      const again = await saveView();

      for (const key of ["position", "target", "up"] as const) {
        again.camera[key].forEach((v: number, i: number) =>
          expect(v).toBeCloseTo(saved.camera[key][i], 3),
        );
      }
    });
  });
});

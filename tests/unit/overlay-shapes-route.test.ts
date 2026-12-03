import { beforeEach, describe, expect, it, vi } from "vitest";

/**
 * PATCH /api/datasets/[id]/overlay with { shapes }: an owner overlays the
 * cell outlines of a public SpatialData store on their cells by its link.
 * The link is checked where it lives; the store itself is what is saved.
 */

const auth = vi.fn();
const ownedDataset = vi.fn();
const writeOverlayShapes = vi.fn();
const writeOverlayImage = vi.fn();
const shapesUrlTarget = vi.fn();

vi.mock("@/lib/auth", () => ({ auth }));
vi.mock("@/lib/ingest/overlay", () => ({
  ownedDataset,
  writeOverlayShapes,
  writeOverlayImage,
  getOverlayShapes: vi.fn(),
  getOverlaySmId: vi.fn(),
  getOverlayUrl: vi.fn(),
  writeOverlayUrl: vi.fn(),
  writeOverlay: vi.fn(),
  hasMolecules: vi.fn(),
  getOverlayImage: vi.fn(),
  imageOverlayFor: vi.fn(),
  removeOverlay: vi.fn(),
  groupInProject: vi.fn(),
}));
vi.mock("@/lib/overlays/shapesSource", async (actual) => ({
  ...(await actual<typeof import("@/lib/overlays/shapesSource")>()),
  shapesUrlTarget,
}));

const { PATCH } = await import("@/app/api/datasets/[datasetId]/overlay/route");

const STORE = "https://bucket.example/sample/sample.zarr";

const patch = (body: unknown) =>
  PATCH(
    new Request("http://localhost/api/datasets/ds_1/overlay", {
      method: "PATCH",
      body: JSON.stringify(body),
    }) as never,
    { params: Promise.resolve({ datasetId: "ds_1" }) },
  );

beforeEach(() => {
  vi.clearAllMocks();
  auth.mockResolvedValue({ user: { id: "u1", role: "USER" } });
  ownedDataset.mockResolvedValue({ id: "ds_1", datasetType: "single_cell" });
});

describe("PATCH overlay { shapes }", () => {
  it("saves the store a folder link leads to", async () => {
    shapesUrlTarget.mockResolvedValue({ url: STORE, name: "cell_boundaries" });
    const res = await patch({ shapes: "https://bucket.example/sample/" });

    expect(res.status).toBe(200);
    expect(await res.json()).toEqual({ ok: true, shapes: STORE });
    expect(writeOverlayShapes).toHaveBeenCalledWith("ds_1", STORE);
    // The image overlay is not touched
    expect(writeOverlayImage).not.toHaveBeenCalled();
  });

  it("refuses a link with no cell outlines, and writes nothing", async () => {
    shapesUrlTarget.mockResolvedValue(null);
    const res = await patch({ shapes: STORE });

    expect(res.status).toBe(400);
    expect(writeOverlayShapes).not.toHaveBeenCalled();
  });

  it("null removes it, without reading any link", async () => {
    const res = await patch({ shapes: null });

    expect(await res.json()).toEqual({ ok: true, shapes: null });
    expect(shapesUrlTarget).not.toHaveBeenCalled();
    expect(writeOverlayShapes).toHaveBeenCalledWith("ds_1", null);
  });

  it("is the owner's to change", async () => {
    shapesUrlTarget.mockResolvedValue({ url: STORE, name: "cell_boundaries" });
    ownedDataset.mockResolvedValue(null);

    expect((await patch({ shapes: STORE })).status).toBe(404);
    auth.mockResolvedValue(null);
    expect((await patch({ shapes: STORE })).status).toBe(401);
    expect(writeOverlayShapes).not.toHaveBeenCalled();
  });
});

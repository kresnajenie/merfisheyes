import * as THREE from "three";
import { describe, expect, it, vi } from "vitest";

import { LayerHost } from "@/lib/scene/LayerHost";
import { asDrawn, ShapesLayer } from "@/lib/spatialdata/ShapesLayer";

/**
 * The cells' shapes follow the selection: a cell outside it has its shape at
 * "Unselected shapes alpha" (0: not drawn), and a cell with a border (a
 * selection across columns) has its outline in the border's colour.
 */

const flush = () => new Promise((r) => setTimeout(r, 0));
const VIEW = { minX: -50, minY: -50, maxX: 50, maxY: 50 };

/** Two square cells; the second is outside the selection. */
async function shapes(
  unselected: number,
  mode: "outline" | "filled",
  unselectedCellAlpha = -0.5,
) {
  const camera = new THREE.PerspectiveCamera(75, 1, 0.1, 1000);
  const attrs = {
    alpha: new THREE.BufferAttribute(
      Float32Array.from([1, unselectedCellAlpha]),
      1,
    ),
    // Cell 0 has a red border, cell 1 none
    border: new THREE.BufferAttribute(
      Uint8Array.from([255, 0, 0, 255, 0, 0, 0, 0]),
      4,
      true,
    ),
  };
  const colors = new THREE.BufferAttribute(
    Float32Array.from([0, 1, 0, 0.5, 0.5, 0.5]),
    3,
  );
  const group = new THREE.Group();
  const host = new LayerHost(
    group,
    camera,
    { domElement: { width: 800, height: 600 } } as never,
    vi.fn(),
    () => colors,
    true,
    {
      cellAttribute: (name) => attrs[name],
      unselectedShapesAlpha: () => unselected,
    },
  );
  const layer = new ShapesLayer(async () => ({
    coords: Float32Array.from([
      0, 0, 10, 0, 10, 10, 0, 10, 20, 0, 30, 0, 30, 10, 20, 10,
    ]),
    starts: Uint32Array.from([0, 4, 8]),
    cell: Int32Array.from([0, 1]),
  }));

  layer.mode = mode;
  host.attach(layer);
  // The first tick fetches the polygons, the next builds them
  layer.tick({ frame: 1, now: 0, view: VIEW as never });
  await flush();
  layer.tick({ frame: 2, now: 1000, view: VIEW as never });

  const find = (type: string) =>
    group.getObjectsByProperty("type", type)[0] as
      | THREE.Mesh
      | THREE.LineSegments
      | undefined;
  const rgba = (o?: THREE.Mesh | THREE.LineSegments) =>
    o ? Array.from(o.geometry.getAttribute("color").array as Float32Array) : [];

  return {
    outline: rgba(find("LineSegments")),
    fill: rgba(find("Mesh")),
  };
}

describe("shapes and the selection", () => {
  it("outline: the border's colour where a cell has one, its own otherwise", async () => {
    const { outline } = await shapes(0.25, "outline");

    // 4 edges x 2 vertices per square, rgba each
    expect(outline.length).toBe(2 * 4 * 2 * 4);
    expect(outline.slice(0, 4)).toEqual([1, 0, 0, 1]);
    // The unselected cell: its own grey, at the unselected opacity
    // (a mid value is stored so that the screen shows it as the dot's: three
    // encodes a vertex colour for the screen, which made shapes lighter)
    const grey = asDrawn(0.5);

    expect(grey).toBeCloseTo(0.214, 3);
    outline.slice(32, 35).forEach((v) => expect(v).toBeCloseTo(grey, 5));
    expect(outline[35]).toBe(0.25);
  });

  it("at 0, the shapes of unselected cells are not drawn", async () => {
    const { outline } = await shapes(0, "outline");

    expect(outline.length).toBe(4 * 2 * 4);
  });

  it("at 0, they are not drawn when the unselected cells are hidden too", async () => {
    // "Greyed-out alpha" at 0 marks an unselected cell with -0
    const { outline } = await shapes(0, "outline", -0);

    expect(outline.length).toBe(4 * 2 * 4);
  });

  it("filled: the cell's colour inside, its border's as an outline", async () => {
    const { fill, outline } = await shapes(0, "filled");

    expect(fill.slice(0, 4)).toEqual([0, 1, 0, 1]);
    expect(fill.length).toBe(4 * 4);
    expect(outline.slice(0, 4)).toEqual([1, 0, 0, 1]);
  });
});

import * as THREE from "three";
import { describe, expect, it, vi } from "vitest";

import { LayerHost } from "@/lib/scene/LayerHost";
import { ShapesLayer, SHAPES_SHOW_WIDTH } from "@/lib/spatialdata/ShapesLayer";
import { createVisualizationStoreInstance } from "@/lib/stores/createVisualizationStore";
import {
  decodeCellVizState,
  encodeCellVizState,
} from "@/lib/utils/url-visualization-state";

/**
 * "Shapes shown up to": the widest view that still draws the cells' shapes
 * is a setting, read from the scene each frame; 2 mm unless set.
 */

function layerWith(showWidth?: () => number) {
  const host = new LayerHost(
    new THREE.Group(),
    new THREE.PerspectiveCamera(75, 1, 0.1, 1000),
    { domElement: { width: 800, height: 600 } } as never,
    vi.fn(),
    () => null,
    true,
    showWidth ? { shapesShowWidth: showWidth } : {},
  );
  const layer = new ShapesLayer(async () => ({
    coords: Float32Array.from([0, 0, 10, 0, 10, 10, 0, 10]),
    starts: Uint32Array.from([0, 4]),
    cell: Int32Array.from([0]),
  }));

  host.attach(layer);
  const across = (um: number) => {
    layer.tick({
      frame: 1,
      now: 0,
      view: { minX: 0, minY: 0, maxX: um, maxY: um } as never,
    });

    return layer.zoomedIn;
  };

  return { layer, across };
}

describe("how far out the cells' shapes are drawn", () => {
  it("is 2 mm across unless the scene says otherwise", () => {
    const { layer, across } = layerWith();

    expect(layer.showWidth).toBe(SHAPES_SHOW_WIDTH);
    expect(across(1900)).toBe(true);
    expect(across(2100)).toBe(false);
  });

  it("follows the setting as it changes", () => {
    let um = 5000;
    const { layer, across } = layerWith(() => um);

    expect(across(4000)).toBe(true);
    expect(across(6000)).toBe(false);
    expect(layer.showWidth).toBe(5000);
    um = 8000;
    expect(across(6000)).toBe(true);
  });

  it("is kept in the link when it is not the default", () => {
    const store = createVisualizationStoreInstance();

    expect(store.getState().shapesShowWidthMm).toBe(2);
    expect(encodeCellVizState(store.getState())).toBeNull();
    store.getState().setAdvancedViz("shapesShowWidthMm", 6);
    expect(
      decodeCellVizState(encodeCellVizState(store.getState())!)?.av,
    ).toEqual({ shapesShowWidthMm: 6 });
  });
});

"use client";

import type { LayersStore } from "../stores/createLayersStore";
import type { ShapesLayer, ShapesMode } from "../spatialdata/ShapesLayer";

import { useEffect } from "react";
import { useStore } from "zustand";

import { layersStore } from "../stores/layersStore";
import { useSplitScreenStore } from "../stores/splitScreenStore";

type ShapesSettings = { visible: boolean; mode: ShapesMode; opacity: number };

/** What to change in `to` so its cell outlines are drawn as `from`'s are. */
export function shapesChanges(
  from: ShapesSettings,
  to: ShapesSettings,
): Partial<ShapesSettings> {
  const patch: Partial<ShapesSettings> = {};

  if (from.visible !== to.visible) patch.visible = from.visible;
  if (from.mode !== to.mode) patch.mode = from.mode;
  if (from.opacity !== to.opacity) patch.opacity = from.opacity;

  return patch;
}

/**
 * Bidirectional sync of the cell polygons' settings (shown, outline or
 * filled, opacity) between the left panel's shapes layer and the right
 * one's. The settings live on the layer, not in a store, so this follows
 * the layers as useSyncImageChannels does. Active when syncEnabled and both
 * panels draw shapes; a link with sync=1 first lets each panel settle (3 s).
 */
export function useSyncShapesLayer(rightLayersStore: LayersStore) {
  const syncEnabled = useSplitScreenStore((s) => s.syncEnabled);
  const left = useStore(layersStore, (s) => s.layers.shapes) as
    | ShapesLayer
    | undefined;
  const right = useStore(rightLayersStore, (s) => s.layers.shapes) as
    | ShapesLayer
    | undefined;

  const isActive = syncEnabled && !!left && !!right;

  useEffect(() => {
    if (!isActive || !left || !right) return;

    let settling = useSplitScreenStore.getState().syncFromUrl;
    let applying = false;

    const mirror = (from: ShapesLayer, to: ShapesLayer) => {
      if (settling || applying) return;
      const patch = shapesChanges(from, to);

      if (!Object.keys(patch).length) return;
      applying = true;
      try {
        if (patch.mode !== undefined) to.mode = patch.mode;
        if (patch.opacity !== undefined) to.opacity = patch.opacity;
        if (patch.visible !== undefined) to.visible = patch.visible;
      } finally {
        applying = false;
      }
    };

    // A layer pushes every change it makes (polygons in, a zoom); the
    // comparison makes the ones that change no setting cost nothing
    const offLeft = left.subscribe(() => mirror(left, right));
    const offRight = right.subscribe(() => mirror(right, left));
    let settleTimer: ReturnType<typeof setTimeout> | undefined;

    if (settling) {
      // The other sync hooks clear syncFromUrl when they settle
      settleTimer = setTimeout(() => {
        settling = false;
      }, 3000);
    } else {
      mirror(left, right);
    }

    return () => {
      offLeft();
      offRight();
      if (settleTimer) clearTimeout(settleTimer);
    };
  }, [isActive, left, right]);
}

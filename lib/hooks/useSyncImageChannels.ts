"use client";

import type { LayersStore } from "../stores/createLayersStore";
import type { ImageChannel, ImageLayer } from "../spatialdata/ImageLayer";

import { useEffect } from "react";
import { useStore } from "zustand";

import { layersStore } from "../stores/layersStore";
import { useSplitScreenStore } from "../stores/splitScreenStore";
import { encodeImageState } from "../spatialdata/imageUrlState";
import { scheduleUrlUpdate } from "../utils/url-state-writer";

type SyncedChannel = Pick<
  ImageChannel,
  "label" | "visible" | "color" | "min" | "max" | "range"
>;

/**
 * What to change in `to` so its channels are drawn as `from`'s are (on or
 * off, colour, display window and the sliders' span), matched by label: two
 * different images share what they have in common (DAPI is DAPI in both),
 * and a channel only one has is left as it is.
 */
export function channelChanges(
  from: SyncedChannel[],
  to: SyncedChannel[],
): { index: number; patch: Partial<ImageChannel> }[] {
  const byLabel = new Map(from.map((c) => [c.label, c]));

  return to.flatMap((c, index) => {
    const source = byLabel.get(c.label);

    if (!source) return [];
    const patch: Partial<ImageChannel> = {};

    if (source.visible !== c.visible) patch.visible = source.visible;
    if (source.color !== c.color) patch.color = source.color;
    if (source.min !== c.min) patch.min = source.min;
    if (source.max !== c.max) patch.max = source.max;
    if (
      source.range &&
      (source.range[0] !== c.range?.[0] || source.range[1] !== c.range?.[1])
    ) {
      patch.range = [source.range[0], source.range[1]];
    }

    return Object.keys(patch).length ? [{ index, patch }] : [];
  });
}

/**
 * Bidirectional sync of how image channels are drawn (on or off, colour,
 * display window), between the left panel's image layer and the right one's.
 * Active when syncEnabled and both panels have an image (`available`, from
 * useSyncCapabilities). The camera stays each panel's own.
 *
 * As the other sync hooks: turning sync on brings the right panel to the
 * left's; a link with sync=1 first lets each panel apply its own img= / rimg=
 * for 3 s. A change made here is written to the changed panel's link too, as
 * the image controls write the ones made by hand.
 */
export function useSyncImageChannels(
  rightLayersStore: LayersStore,
  available: boolean,
) {
  const syncEnabled = useSplitScreenStore((s) => s.syncEnabled);
  const left = useStore(layersStore, (s) => s.layers.image) as
    | ImageLayer
    | undefined;
  const right = useStore(rightLayersStore, (s) => s.layers.image) as
    | ImageLayer
    | undefined;

  const isActive = syncEnabled && available && !!left && !!right;

  useEffect(() => {
    if (!isActive || !left || !right) return;

    let settling = useSplitScreenStore.getState().syncFromUrl;
    let applying = false;

    const mirror = (
      from: ImageLayer,
      to: ImageLayer,
      slot: "image" | "rightImage",
    ) => {
      if (settling || applying) return;
      const changes = channelChanges(from.channels, to.channels);

      if (!changes.length) return;
      applying = true;
      try {
        // Channels turned off first: one turned on with every slot taken
        // would otherwise push out a channel of `to`'s own choosing
        const offFirst = [...changes].sort(
          (a, b) =>
            Number(a.patch.visible !== false) -
            Number(b.patch.visible !== false),
        );

        for (const { index, patch } of offFirst) {
          to.setChannel(index, patch);
        }
      } finally {
        applying = false;
      }
      scheduleUrlUpdate(slot, encodeImageState(to));
    };

    // A layer pushes every change it makes (contrast found, a tile in); the
    // comparison makes the ones that change nothing drawn cost nothing,
    // and a mirrored change coming back finds nothing left to do
    const offLeft = left.subscribe(() => mirror(left, right, "rightImage"));
    const offRight = right.subscribe(() => mirror(right, left, "image"));
    let settleTimer: ReturnType<typeof setTimeout> | undefined;

    if (settling) {
      settleTimer = setTimeout(() => {
        settling = false;
        useSplitScreenStore.getState().setSyncFromUrl(false);
      }, 3000);
    } else {
      mirror(left, right, "rightImage");
    }

    return () => {
      offLeft();
      offRight();
      if (settleTimer) clearTimeout(settleTimer);
    };
  }, [isActive, left, right]);
}

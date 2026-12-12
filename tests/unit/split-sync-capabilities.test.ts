import { describe, expect, it } from "vitest";

import type { PanelContent } from "@/lib/stores/splitScreenStore";

import {
  canSync,
  hasCells,
  hasImage,
  hasMolecules,
  syncCapabilities,
} from "@/lib/stores/splitScreenStore";
import { createDatasetStoreInstance } from "@/lib/stores/createDatasetStore";
import { createLayersStoreInstance } from "@/lib/stores/createLayersStore";
import { createSingleMoleculeStoreInstance } from "@/lib/stores/createSingleMoleculeStore";
import { channelChanges } from "@/lib/hooks/useSyncImageChannels";

/**
 * Split-screen sync is offered for what the two panels have open, never for
 * which viewer each is. The button shows exactly when some sync hook will run
 * (the container hands each hook its kind and the button canSync of all), so
 * the two can no longer disagree, as they did when the button compared the
 * viewers: a cell folder beside a SpatialData store showed no button, and two
 * stores, or two images, showed one that synced nothing.
 */

const none = { cells: false, molecules: false, labelled: false, image: false };

/** Each kind of panel, by what its stores hold once it has loaded. */
const PANELS: Record<string, PanelContent> = {
  "cell folder (/viewer)": { ...none, cells: true },
  "cell folder with linked molecules": {
    ...none,
    cells: true,
    molecules: true,
  },
  "store with cells": { ...none, cells: true },
  "store with cells and points": { ...none, cells: true, molecules: true },
  "store with cells and an image": { ...none, cells: true, image: true },
  "store with points only": { ...none, molecules: true },
  "molecule folder (/sm-viewer)": { ...none, molecules: true },
  "image (/image-viewer, or a store with only one)": { ...none, image: true },
  "labelled molecules (/lm-viewer)": { ...none, labelled: true },
};

const names = Object.keys(PANELS);
const pairs = names.flatMap((l) => names.map((r) => [l, r] as const));

describe("split-screen sync follows what each panel has open", () => {
  it.each(pairs)("%s | %s", (left, right) => {
    const l = PANELS[left];
    const r = PANELS[right];
    const caps = syncCapabilities(l, r);

    // Each hook runs exactly when both panels have its kind
    expect(caps).toEqual({
      cells: l.cells && r.cells,
      molecules: l.molecules && r.molecules,
      labelled: l.labelled && r.labelled,
      image: l.image && r.image,
      // A gene across kinds: cells beside molecules without cells
      genes:
        (l.cells && !r.cells && r.molecules) ||
        (r.cells && !l.cells && l.molecules),
    });
    // The button shows exactly when some hook runs
    expect(canSync(caps)).toBe(
      caps.cells || caps.molecules || caps.labelled || caps.image || caps.genes,
    );
    // Order doesn't matter
    expect(syncCapabilities(r, l)).toEqual(caps);
  });

  it.each([
    // Hidden before: the viewers differed though both have cells
    ["cell folder (/viewer)", "store with cells", "cells"],
    ["store with cells", "cell folder (/viewer)", "cells"],
    // Shown before but synced nothing: neither panel was "cell" or "sm"
    ["store with cells", "store with cells", "cells"],
    ["store with points only", "store with points only", "molecules"],
    // Hidden before: molecules in a store beside a molecule folder
    ["store with points only", "molecule folder (/sm-viewer)", "molecules"],
    [
      "cell folder with linked molecules",
      "store with cells and points",
      "molecules",
    ],
    // Shown before but synced nothing: an image's channels
    [
      "image (/image-viewer, or a store with only one)",
      "image (/image-viewer, or a store with only one)",
      "image",
    ],
    [
      "store with cells and an image",
      "image (/image-viewer, or a store with only one)",
      "image",
    ],
    // Hidden before: cells beside molecules share their genes
    ["store with cells", "molecule folder (/sm-viewer)", "genes"],
    ["molecule folder (/sm-viewer)", "cell folder (/viewer)", "genes"],
    ["cell folder (/viewer)", "store with points only", "genes"],
    [
      "cell folder with linked molecules",
      "molecule folder (/sm-viewer)",
      "genes",
    ],
  ] as const)("%s beside %s syncs %s", (left, right, kind) => {
    const caps = syncCapabilities(PANELS[left], PANELS[right]);

    expect(caps[kind]).toBe(true);
    expect(canSync(caps)).toBe(true);
  });

  it("offers nothing between panels with nothing in common", () => {
    const image = PANELS["image (/image-viewer, or a store with only one)"];

    for (const other of names.filter((n) => !PANELS[n].image)) {
      expect(canSync(syncCapabilities(image, PANELS[other]))).toBe(false);
    }
  });

  it("leaves the gene to the cells when both panels have cells", () => {
    const caps = syncCapabilities(
      PANELS["store with cells"],
      PANELS["store with cells and points"],
    );

    expect(caps.cells).toBe(true);
    expect(caps.genes).toBe(false);
  });
});

describe("a panel's content is read from its stores as the sync hooks read them", () => {
  // Shaped as the hooks tell them apart: cells carry `clusters`
  const cells = {
    id: "c",
    name: "c",
    type: "h5ad",
    clusters: [],
    getSummary: () => ({}),
  };
  const molecules = {
    id: "m",
    name: "m",
    type: "spatialdata_points",
    uniqueGenes: ["A"],
    getSummary: () => ({}),
  };

  it("has nothing until a dataset is added", () => {
    expect(hasCells(createDatasetStoreInstance().getState())).toBe(false);
    expect(hasMolecules(createSingleMoleculeStoreInstance().getState())).toBe(
      false,
    );
  });

  it("has cells once a cell dataset is current", () => {
    const store = createDatasetStoreInstance();

    store.getState().addDataset(cells as any);
    expect(hasCells(store.getState())).toBe(true);
  });

  it("does not count a molecule dataset in the cell store as cells", () => {
    const store = createDatasetStoreInstance();

    store.getState().addDataset(molecules as any);
    expect(hasCells(store.getState())).toBe(false);
  });

  it("has molecules once a molecule dataset is current", () => {
    const store = createSingleMoleculeStoreInstance();

    store.getState().addDataset(molecules as any);
    expect(hasMolecules(store.getState())).toBe(true);
  });

  it("has an image while the scene draws an image layer", () => {
    const store = createLayersStoreInstance();
    const layer = { kind: "image" } as any;

    expect(hasImage(store.getState())).toBe(false);
    store.getState().setLayer("image", layer);
    expect(hasImage(store.getState())).toBe(true);
    store.getState().setLayer("image", null);
    expect(hasImage(store.getState())).toBe(false);
  });
});

describe("image sync carries how channels are drawn, matched by label", () => {
  const ch = (label: string, visible: boolean) => ({
    label,
    visible,
    color: "#ffffff",
    min: 0,
    max: 255,
  });

  it("turns the other image's channels on and off as this one's", () => {
    expect(
      channelChanges(
        [ch("DAPI", true), ch("CD3", true), ch("CD8", false)],
        [ch("DAPI", true), ch("CD3", false), ch("CD8", true)],
      ),
    ).toEqual([
      { index: 1, patch: { visible: true } },
      { index: 2, patch: { visible: false } },
    ]);
  });

  it("matches by label, so two images share what they have in common", () => {
    // A 3-channel panel beside a 6-channel one, in another order
    expect(
      channelChanges(
        [ch("CD3", true), ch("DAPI", false), ch("CD8", false)],
        [
          ch("DAPI", true),
          ch("Ki67", true),
          ch("CD20", false),
          ch("CD3", false),
          ch("CD8", false),
          ch("CD45", true),
        ],
      ),
    ).toEqual([
      { index: 0, patch: { visible: false } },
      { index: 3, patch: { visible: true } },
    ]);
  });

  it("carries a channel's colour, display window and slider span", () => {
    expect(
      channelChanges(
        [
          {
            ...ch("DAPI", true),
            color: "#3d7dff",
            min: 120,
            max: 900,
            range: [0, 2000] as [number, number],
          },
        ],
        [ch("DAPI", true)],
      ),
    ).toEqual([
      {
        index: 0,
        patch: { color: "#3d7dff", min: 120, max: 900, range: [0, 2000] },
      },
    ]);
  });

  it("leaves a channel only one image has as it is", () => {
    expect(channelChanges([ch("CD3", true)], [ch("Ki67", false)])).toEqual([]);
  });

  it("has nothing to do when both already agree, so a mirrored change stops", () => {
    const same = [ch("DAPI", true), ch("CD3", false)];

    expect(channelChanges(same, same)).toEqual([]);
  });
});

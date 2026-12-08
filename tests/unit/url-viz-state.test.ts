import { describe, expect, it } from "vitest";

import {
  decodeCameraPose,
  decodeCellVizState,
  decodeSMVizState,
  encodeCameraPose,
  encodeCellVizState,
  encodeSMVizState,
  toBase64Url,
} from "@/lib/utils/url-visualization-state";
import { createVisualizationStoreInstance } from "@/lib/stores/createVisualizationStore";

const gene = (g: string) => ({
  gene: g,
  color: "#00d8ff",
  localScale: 1,
  showAssigned: true,
  showUnassigned: true,
  unassignedColor: "#00d8ff",
  unassignedLocalScale: 1,
  colorSynced: true,
});

const base = {
  selectedGenes: new Map([["Gad1", gene("Gad1")]]),
  geneDataCache: new Map([["Gad1", gene("Gad1")]]),
  globalScale: 1,
  viewMode: "2D" as const,
  showAssigned: true,
  showUnassigned: true,
};

describe("molecule viewer link state", () => {
  it("keeps molecule opacity in the link, and leaves it out at 1", () => {
    const at = decodeSMVizState(
      encodeSMVizState({ ...base, moleculeOpacity: 0.35 })!,
    );

    expect(at?.op).toBe(0.35);
    expect(
      decodeSMVizState(encodeSMVizState({ ...base, moleculeOpacity: 1 })!)?.op,
    ).toBeUndefined();
  });

  it("reads a link written by an agent (merfisheyes-mcp meyes_open_view)", () => {
    const state = { genes: [["Slc17a7", "#00d8ff", 1, true]], op: 0.35 };

    expect(decodeSMVizState(toBase64Url(state))).toEqual(state);
  });

  it("refuses an opacity that is not a number", () => {
    expect(decodeSMVizState(toBase64Url({ op: "faint" }))).toBeNull();
  });
});

describe("camera in the link", () => {
  const pose = {
    position: [1234.56789, -20.5, 3000] as [number, number, number],
    target: [1234.56789, -20.5, 0] as [number, number, number],
  };

  it("carries the molecule camera, for the view mode it was taken in", () => {
    const at = decodeSMVizState(
      encodeSMVizState({ ...base, linkCamera: { ...pose, viewMode: "2D" } })!,
    );

    expect(decodeCameraPose(at?.cam)).toEqual({
      position: [1234.57, -20.5, 3000],
      target: [1234.57, -20.5, 0],
    });
    // a pose taken in 3D says nothing about the 2D view
    expect(
      decodeSMVizState(
        encodeSMVizState({ ...base, linkCamera: { ...pose, viewMode: "3D" } })!,
      )?.cam,
    ).toBeUndefined();
    // and no camera until the user moves it
    expect(decodeSMVizState(encodeSMVizState(base)!)?.cam).toBeUndefined();
  });

  it("keeps the up vector of a rolled 3D view", () => {
    const up = [0, 0.6, 0.8] as [number, number, number];

    expect(
      decodeCameraPose(encodeCameraPose({ ...pose, up })),
    ).toEqual({ position: [1234.57, -20.5, 3000], target: [1234.57, -20.5, 0], up });
  });

  it("drops a malformed camera and keeps the rest of the link", () => {
    const at = decodeSMVizState(toBase64Url({ op: 0.5, cam: [1, 2, "x"] }));

    expect(at).toEqual({ op: 0.5 });
    expect(decodeCameraPose([1, 2, 3])).toBeNull();
    expect(decodeCameraPose([1, 2, 3, 4, 5, NaN])).toBeNull();
  });

  it("writes the cell viewer's view mode with its camera", () => {
    const store = createVisualizationStoreInstance();

    expect(encodeCellVizState(store.getState())).toBeNull();
    store.getState().setLinkCamera({ ...pose, viewMode: "2D" });
    const at = decodeCellVizState(encodeCellVizState(store.getState())!);

    expect(at?.vm).toBe("2D");
    expect(decodeCameraPose(at?.cam)?.target).toEqual([1234.57, -20.5, 0]);
    // switching mode leaves the old mode's pose out
    store.getState().setViewMode("3D");
    expect(
      decodeCellVizState(encodeCellVizState(store.getState())!)?.cam,
    ).toBeUndefined();
  });
});

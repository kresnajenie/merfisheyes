import { describe, expect, it } from "vitest";

import { createVisualizationStoreInstance } from "@/lib/stores/createVisualizationStore";
import { borderColors, selectionMask } from "@/lib/utils/multi-selection";
import {
  defaultAdvanced,
  updateNumericalCelltypeVisualization,
} from "@/lib/webgl/visualization-utils";
import {
  decodeCellVizState,
  encodeCellVizState,
} from "@/lib/utils/url-visualization-state";

/**
 * A selection across several cluster columns: the union ("any") or the
 * intersection ("all") of what is picked in each, with the second column's
 * colour as the cells' border.
 */

// Five cells: their cell type and their region
const dataset = {
  getPointCount: () => 5,
  clusters: [
    {
      column: "celltype",
      values: ["microglia", "microglia", "neuron", "neuron", "astro"],
      palette: { microglia: "#ff0000", neuron: "#00ff00", astro: "#0000ff" },
    },
    {
      column: "region",
      values: ["hippocampus", "cortex", "hippocampus", "cortex", "cortex"],
      palette: { hippocampus: "#102030", cortex: "#fff" },
    },
  ],
} as any;

const microglia: [string, Set<string>] = ["celltype", new Set(["microglia"])];
const hippocampus: [string, Set<string>] = ["region", new Set(["hippocampus"])];

describe("a selection across columns", () => {
  it("any: cells that match one column or another", () => {
    expect([
      ...selectionMask(dataset, [microglia, hippocampus], "any")!,
    ]).toEqual([1, 1, 1, 0, 0]);
  });

  it("all: only cells that match every column", () => {
    expect([
      ...selectionMask(dataset, [microglia, hippocampus], "all")!,
    ]).toEqual([1, 0, 0, 0, 0]);
  });

  it("a column with nothing picked, or not loaded, does not count", () => {
    expect([
      ...selectionMask(
        dataset,
        [["celltype", new Set()], hippocampus, ["missing", new Set(["x"])]],
        "all",
      )!,
    ]).toEqual([1, 0, 1, 0, 0]);
    expect(selectionMask(dataset, [["celltype", new Set()]], "any")).toBeNull();
  });

  it("borders: the second column's colour, on selected cells that match it", () => {
    const mask = selectionMask(dataset, [microglia, hippocampus], "any");
    const rgba = borderColors(dataset, "region", hippocampus[1], mask)!;

    // Cells 0 and 2 are in the hippocampus: #102030, opaque
    expect([...rgba.slice(0, 4)]).toEqual([0x10, 0x20, 0x30, 255]);
    expect([...rgba.slice(8, 12)]).toEqual([0x10, 0x20, 0x30, 255]);
    // Cell 1 is selected (microglia) but in the cortex: no border
    expect(rgba[7]).toBe(0);
    expect(rgba[15]).toBe(0);
  });
});

describe("a continuous column colouring the cells, with cell types selected", () => {
  const scored = {
    ...dataset,
    clusters: [
      ...dataset.clusters,
      { column: "score", values: [0, 1, 2, 3, 4], type: "numerical" },
    ],
  } as any;
  const draw = (mask: Uint8Array | null) =>
    updateNumericalCelltypeVisualization(
      scored,
      "score",
      1,
      1,
      0,
      4,
      undefined,
      undefined,
      {
        ...defaultAdvanced,
        selectionMask: mask,
      },
    )!;

  it("draws the gradient on the selected cells and greys out the rest", () => {
    const mask = selectionMask(scored, [microglia], "any");
    const all = draw(null);
    const some = draw(mask);

    expect([...mask!]).toEqual([1, 1, 0, 0, 0]);
    // Cells 0 and 1 (microglia) keep the gradient's colour and alpha
    expect([...some.colors.slice(0, 6)]).toEqual([...all.colors.slice(0, 6)]);
    expect(some.alphas[1]).toBe(all.alphas[1]);
    // Cell 4 is grey and marked unselected (its alpha negated)
    expect(some.colors[12]).toBeCloseTo(128 / 255);
    expect(some.colors[13]).toBeCloseTo(128 / 255);
    expect(some.alphas[4]).toBeLessThanOrEqual(0);
    expect(Object.is(some.alphas[4], all.alphas[4])).toBe(false);
  });

  it("is drawn on every cell when nothing is kept", () => {
    expect([...draw(null).alphas].every((a) => a >= 0)).toBe(true);
  });
});

describe("the continuous column in the link", () => {
  it("travels with the column and its cell types, and stays as columns change", () => {
    const store = createVisualizationStoreInstance();

    store.getState().setSelectedColumn("celltype");
    store.getState().toggleCelltype("microglia");
    store.getState().setColorColumn("score");
    const decoded = decodeCellVizState(encodeCellVizState(store.getState()));

    expect(decoded?.cc).toBe("score");
    expect(decoded?.ct).toEqual(["microglia"]);
    store.getState().setSelectedColumn("region");
    expect(store.getState().colorColumn).toBe("score");
    expect(decodeCellVizState('{"cc":3}')).toBeNull();
  });
});

describe("the store, as columns are opened", () => {
  it("starts a new selection in each column unless told to keep them", () => {
    const store = createVisualizationStoreInstance();
    const s = () => store.getState();

    expect(s().selectAcrossColumns).toBe(false);
    s().setSelectedColumn("celltype");
    s().toggleCelltype("microglia");
    s().setSelectedColumn("region");
    expect(s().selectedCelltypes.size).toBe(0);
    expect(s().otherSelections).toEqual({});

    // Switched off again, what was kept goes; a new dataset keeps the choice
    s().setSelectAcrossColumns(true);
    s().toggleCelltype("hippocampus");
    s().setSelectedColumn("celltype");
    expect(s().otherSelections).toEqual({ region: ["hippocampus"] });
    s().reset();
    expect(s().selectAcrossColumns).toBe(true);
    s().setOtherSelections({ region: ["hippocampus"] });
    s().setSelectAcrossColumns(false);
    expect(s().otherSelections).toEqual({});
  });

  it("a link that carries selections in other columns shows them", () => {
    const store = createVisualizationStoreInstance();

    store.getState().setOtherSelections({ celltype: ["microglia"] });
    expect(store.getState().selectAcrossColumns).toBe(true);
  });

  it("keeps what was picked in the column left, and brings it back", () => {
    const store = createVisualizationStoreInstance();
    const s = () => store.getState();

    s().setSelectAcrossColumns(true);
    s().setSelectedColumn("celltype");
    s().toggleCelltype("microglia");
    s().setSelectedColumn("region");
    expect(s().selectedCelltypes.size).toBe(0);
    expect(s().otherSelections).toEqual({ celltype: ["microglia"] });

    s().toggleCelltype("hippocampus");
    s().setSelectedColumn("celltype");
    expect([...s().selectedCelltypes]).toEqual(["microglia"]);
    expect(s().otherSelections).toEqual({ region: ["hippocampus"] });

    s().clearOtherSelection("region");
    expect(s().otherSelections).toEqual({});
  });

  it("re-picking the open column clears its selection, as before", () => {
    const store = createVisualizationStoreInstance();
    const s = () => store.getState();

    s().setSelectedColumn("celltype");
    s().toggleCelltype("microglia");
    s().setSelectedColumn("celltype");
    expect(s().selectedCelltypes.size).toBe(0);
    expect(s().otherSelections).toEqual({});
  });

  it("travels in the link", () => {
    const store = createVisualizationStoreInstance();
    const s = () => store.getState();

    s().setSelectAcrossColumns(true);
    s().setSelectedColumn("celltype");
    s().toggleCelltype("microglia");
    s().setSelectedColumn("region");
    s().setSelectionCombine("all");

    const decoded = decodeCellVizState(encodeCellVizState(s() as any)!);

    expect(decoded?.os).toEqual({ celltype: ["microglia"] });
    expect(decoded?.sc).toBe("all");
  });

  it("matches All by default once switched on, and says Any in the link", () => {
    const store = createVisualizationStoreInstance();
    const s = () => store.getState();

    s().setSelectionCombine("any");
    s().setSelectAcrossColumns(true);
    expect(s().selectionCombine).toBe("all");

    s().setSelectedColumn("celltype");
    s().toggleCelltype("microglia");
    s().setSelectedColumn("region");
    s().setSelectionCombine("any");

    expect(decodeCellVizState(encodeCellVizState(s() as any)!)?.sc).toBe("any");
  });
});

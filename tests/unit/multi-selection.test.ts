import { describe, expect, it } from "vitest";

import { createVisualizationStoreInstance } from "@/lib/stores/createVisualizationStore";
import { borderColors, selectionMask } from "@/lib/utils/multi-selection";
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
const hippocampus: [string, Set<string>] = [
  "region",
  new Set(["hippocampus"]),
];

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

    const decoded = decodeCellVizState(
      encodeCellVizState(s() as any)!,
    );

    expect(decoded?.os).toEqual({ celltype: ["microglia"] });
    expect(decoded?.sc).toBe("all");
  });
});

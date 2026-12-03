import { describe, expect, it } from "vitest";

import { createVisualizationStoreInstance } from "@/lib/stores/createVisualizationStore";

/**
 * The white background is the viewer's setting, not the dataset's: opening
 * another dataset resets the store, and the background stays as it was.
 */
describe("the scene's white background", () => {
  it("is off to start with, and survives a reset", () => {
    const store = createVisualizationStoreInstance();

    expect(store.getState().whiteBackground).toBe(false);
    store.getState().setWhiteBackground(true);
    store.getState().setSelectedGene("Gfap");
    store.getState().reset();

    expect(store.getState().selectedGene).toBeNull();
    expect(store.getState().whiteBackground).toBe(true);
  });
});

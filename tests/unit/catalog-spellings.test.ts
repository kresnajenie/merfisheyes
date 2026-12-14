import { describe, expect, it } from "vitest";

import { fixTitle, planSpellingFixes } from "@/lib/catalog/spelling-fixes";

const row = (
  id: string,
  over: Partial<{
    title: string;
    source: string;
    species: string | null;
    tissue: string | null;
    platform: string | null;
  }> = {},
) => ({
  id,
  title: `Row ${id}`,
  source: "curated",
  species: null,
  tissue: null,
  platform: null,
  ...over,
});

describe("catalog spelling fixes", () => {
  it("writes each value as the vocabulary's label, and one spelling per unknown value", () => {
    const { changes } = planSpellingFixes([
      row("a", { species: "Mice", tissue: "Spinal Cord", platform: "merfish" }),
      row("b", { species: "Mouse", tissue: "Spinal cord", platform: "MERFISH" }),
      row("c", { platform: "10x_xenium", tissue: "Olfactory Bulb" }),
      row("d", { platform: "MERFISH+", tissue: "olfactory bulb" }),
      row("e", { species: "Drosophila melanogaster" }),
    ]);
    const got = changes.map((c) => [c.id, c.field, c.from, c.to]);

    expect(got).toEqual(
      expect.arrayContaining([
        ["a", "species", "Mice", "Mouse"],
        ["a", "tissue", "Spinal Cord", "Spinal cord"],
        ["c", "platform", "10x_xenium", "Xenium"],
        ["d", "tissue", "olfactory bulb", "Olfactory Bulb"],
      ]),
    );
    // Already the label, or another thing (MERFISH+), or named in full: unchanged.
    expect(got.filter(([id]) => id === "b")).toEqual([]);
    expect(got.some(([id, f]) => id === "d" && f === "platform")).toBe(false);
  });

  it("clears values that record nothing and flags two values in one field", () => {
    const { changes, flags } = planSpellingFixes([
      row("a", { tissue: "Unknown" }),
      row("b", { tissue: "Whole embryo, heart" }),
    ]);

    expect(changes).toEqual([
      { id: "a", title: "Row a", field: "tissue", from: "Unknown", to: null },
    ]);
    expect(flags.map((f) => [f.id, f.value])).toEqual([
      ["b", "Whole embryo, heart"],
    ]);
  });

  it("fixes known title typos in our own rows only, keeping the case", () => {
    expect(fixTitle("Mouse Brain Saggital 10 Slices")).toBe(
      "Mouse Brain Sagittal 10 Slices",
    );
    expect(fixTitle("SAGGITAL and saggital")).toBe("SAGITTAL and sagittal");
    expect(fixTitle("Saggitally")).toBe("Saggitally");

    const { changes } = planSpellingFixes([
      row("ours", { title: "Mouse Brain Saggital 10 Slices" }),
      row("theirs", { title: "Saggital section", source: "sddb" }),
    ]);

    expect(changes.map((c) => [c.id, c.to])).toEqual([
      ["ours", "Mouse Brain Sagittal 10 Slices"],
    ]);
  });
});

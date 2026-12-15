import { readFileSync } from "node:fs";

import { describe, expect, it } from "vitest";

import {
  canonical,
  facetLabels,
  sameValue,
  spellingsMatching,
} from "@/lib/catalog/vocabulary";

const CASES = JSON.parse(
  readFileSync("tests/fixtures/vocabulary-cases.json", "utf8"),
) as {
  canonical: [string, string, string | null][];
  groups: [string, string[], string[]][];
};

describe("the catalog's vocabulary", () => {
  it.each(CASES.canonical)("%s %s → %s", (field, raw, key) => {
    expect(canonical(field, raw)?.key ?? null).toBe(key);
  });

  it.each(CASES.groups)("%s %j shows as %j", (field, raws, labels) => {
    expect(facetLabels(field, raws)).toEqual(labels);
  });

  it("filters on every spelling of the value chosen", () => {
    const raws = ["Mouse", "Mice", "Human", "mouse"];

    expect(spellingsMatching("species", "Mouse", raws).sort()).toEqual(["Mice", "Mouse", "mouse"]);
    expect(sameValue("platform", "Xenium", "10x_xenium")).toBe(true);
    expect(sameValue("platform", "MERFISH", "MERFISH+")).toBe(false);
  });
});

import type { IndexSide, PostgresSide } from "@/lib/explore/index-filter";

import { describe, expect, it } from "vitest";

import { filterThroughIndex, hasIndexFilters } from "@/lib/explore/index-filter";

/**
 * Explore through the index (docs/plans/METADATA.md step 6, M16): the
 * index's matches, plus rows newer than its build on their Postgres columns,
 * or Postgres alone for a value the index has no term for.
 */

// The index's build holds i1..i4; n1, n2 are Explore rows added since.
const INDEXED = new Set(["i1", "i2", "i3", "i4"]);

function fakeIndex(over: Partial<IndexSide> = {}): IndexSide {
  return {
    has: (id) => INDEXED.has(id),
    async match(field, value) {
      const table: Record<string, Record<string, string[]>> = {
        organism: { mouse: ["i1", "i2", "i3"], Mice: ["i1", "i2", "i3"] },
        // "Brain" includes the hippocampus row (i3) by descent
        tissue: { Brain: ["i1", "i3"] },
        technology: { MERSCOPE: ["i1", "i4"] },
      };
      const hit = table[field]?.[value];

      return hit
        ? { ids: new Set(hit) }
        : { ids: new Set(), unknown: `No ${field} named "${value}"` };
    },
    async prefix(p) {
      if (p.toLowerCase() !== "ntrk") return { bySymbol: new Map(), truncated: false };

      return {
        bySymbol: new Map([
          ["Ntrk1", new Set(["i1"])],
          ["Ntrk2", new Set(["i1", "i2"])],
        ]),
        truncated: false,
      };
    },
    exact: async (s) => new Set(s.toLowerCase() === "gad1" ? ["i2", "i3"] : []),
    ...over,
  };
}

function fakePostgres(over: Partial<PostgresSide> = {}): PostgresSide {
  return {
    async equals(column, value) {
      const table: Record<string, string[]> = {
        "species:Mice": ["i1", "n1"],
        "tissue:Brain": ["i1", "n1", "n2"],
        "tissue:Skin": ["i4", "n2"],
        "platform:MERSCOPE": ["i1", "n2"],
      };

      return new Set(table[`${column}:${value}`] ?? []);
    },
    genePrefix: async (t) => new Set(t.toLowerCase().startsWith("ntrk") ? ["n1"] : t === "x" ? ["i2", "n2"] : []),
    geneExact: async (s) => new Set(s.toLowerCase() === "gad1" ? ["n2"] : []),
    ...over,
  };
}

const run = (q: Parameters<typeof filterThroughIndex>[0], idx = fakeIndex(), pg = fakePostgres()) =>
  filterThroughIndex(q, idx, pg);

describe("filterThroughIndex", () => {
  it("does nothing without a species, tissue, platform or gene filter", async () => {
    expect(hasIndexFilters({})).toBe(false);
    expect(hasIndexFilters({ genes: [], genesExact: [] })).toBe(false);
    expect(await run({})).toBeNull();
  });

  it("takes the index's rows plus Postgres's rows the index does not hold", async () => {
    const r = await run({ tissue: "Brain" });

    // i3 (hippocampus, by descent) comes from the index; n1, n2 pass through;
    // i1 is in both. Postgres's own i-rows are not re-added: the index decides them.
    expect([...r!.ids].sort()).toEqual(["i1", "i3", "n1", "n2"]);
  });

  it("does not let Postgres add back an indexed row the index left out", async () => {
    const r = await run({ species: "Mice" }, fakeIndex({ match: async () => ({ ids: new Set(["i2"]) }) }));

    // Postgres says i1 is "Mice"; the index (which holds i1) says otherwise.
    expect([...r!.ids].sort()).toEqual(["i2", "n1"]);
  });

  it("uses Postgres alone for a value the index has no term for", async () => {
    const r = await run({ tissue: "Skin" });

    expect([...r!.ids].sort()).toEqual(["i4", "n2"]);
    expect(r!.notes.join(" ")).toMatch(/not an index term/);
  });

  it("intersects filters", async () => {
    const r = await run({ species: "Mice", tissue: "Brain", platform: "MERSCOPE" });

    // species {i1,i2,i3,n1} ∩ tissue {i1,i3,n1,n2} ∩ platform {i1,i4,n2}
    expect([...r!.ids]).toEqual(["i1"]);
  });

  it("matches a typed gene as a prefix and keeps the symbols for the cards", async () => {
    const r = await run({ genes: ["ntrk"] });

    expect([...r!.ids].sort()).toEqual(["i1", "i2", "n1"]);
    expect(r!.matchedGenes.get("i1")).toEqual(["Ntrk1", "Ntrk2"]);
    expect(r!.matchedGenes.get("i2")).toEqual(["Ntrk2"]);
    // A pass-through row's chips come from Postgres, not from here
    expect(r!.matchedGenes.has("n1")).toBe(false);
  });

  it("leaves a one-letter token, or an index without prefixes, to Postgres", async () => {
    expect([...(await run({ genes: ["x"] }))!.ids].sort()).toEqual(["i2", "n2"]);
    const noPrefix = fakeIndex({ prefix: async () => null });

    expect([...(await run({ genes: ["ntrk"] }, noPrefix))!.ids]).toEqual(["n1"]);
  });

  it("says when a prefix was cut short", async () => {
    const many = fakeIndex({
      prefix: async () => ({ bySymbol: new Map([["Abc1", new Set(["i1"])]]), truncated: true }),
    });

    expect((await run({ genes: ["ab"] }, many))!.notes.join(" ")).toMatch(/many genes/);
  });

  it("matches a chip exactly, from the index and from rows it does not hold", async () => {
    const r = await run({ genesExact: ["Gad1"] });

    expect([...r!.ids].sort()).toEqual(["i2", "i3", "n2"]);
    expect(r!.matchedGenes.get("i3")).toEqual(["Gad1"]);
  });

  it("returns no rows, not an error, when nothing matches", async () => {
    const r = await run({ genesExact: ["Nope"], species: "Mice" });

    expect(r!.ids.size).toBe(0);
  });
});

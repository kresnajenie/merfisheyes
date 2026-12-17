import type { FacetRow, FacetSource } from "@/lib/explore/index-facets";

import { describe, expect, it } from "vitest";

import {
  formatGene,
  hasSidebar,
  indexOnly,
  parseGene,
  parseSidebar,
  sidebarParams,
  toLibraryFilters,
  without,
} from "@/lib/explore/index-query";
import {
  imageFacet,
  sidebarFacets,
  tissueTree,
} from "@/lib/explore/index-facets";

/**
 * The Explore sidebar's filters and counts (docs/plans/METADATA.md steps 6
 * and 8): URL parameters both ways, and each facet counted over the
 * datasets matching every other filter.
 */

describe("sidebar parameters", () => {
  it("reads repeated values, ages, sex and genes", () => {
    const f = parseSidebar(
      new URLSearchParams(
        "organism=mouse&organism=human&within_tissue=brain&disease=cerebral%20arteriopathy%2C%20type%201" +
          "&sex=Male&age_min_days=56&age_max_days=&with_gene=Gad2&with_gene=Rab3b:5&metadata_from=store",
      ),
    );

    expect(f).toEqual({
      organism: ["mouse", "human"],
      tissue: ["brain"],
      disease: ["cerebral arteriopathy, type 1"],
      sex: "male",
      ageMinDays: 56,
      genes: [
        { gene: "Gad2", minFraction: 0 },
        { gene: "Rab3b", minFraction: 0.05 },
      ],
      metadataFrom: ["store"],
    });
  });

  it("leaves today's dropdown parameters alone", () => {
    // `tissue`, `species`, `platform`, `genes` belong to the Postgres dropdowns
    expect(
      hasSidebar(parseSidebar(new URLSearchParams("tissue=Brain&species=Mouse&genes=ntrk"))),
    ).toBe(false);
  });

  it("drops what it cannot read", () => {
    const f = parseSidebar(
      new URLSearchParams("sex=other&age_min_days=-3&with_gene=Gad1:150&with_gene=:5&organism="),
    );

    expect(f).toEqual({});
    expect(hasSidebar(f)).toBe(false);
  });

  it("writes what it reads", () => {
    const q =
      "organism=mouse&organism=human&within_tissue=brain&technology=vizgen_merscope&sex=female&age_min_days=56&with_gene=Gad2&with_gene=Rab3b%3A12.5";

    expect(sidebarParams(parseSidebar(new URLSearchParams(q))).toString()).toBe(q);
  });

  it("spells genes as gene or gene:percent", () => {
    expect(parseGene("Gad2")).toEqual({ gene: "Gad2", minFraction: 0 });
    expect(parseGene("Gad2:5")).toEqual({ gene: "Gad2", minFraction: 0.05 });
    expect(formatGene({ gene: "Gad2", minFraction: 0.05 })).toBe("Gad2:5");
    expect(formatGene({ gene: "Gad2", minFraction: 0 })).toBe("Gad2");
  });

  it("knows which filters only the index can judge", () => {
    expect(indexOnly({ organism: ["mouse"], tissue: ["brain"], genes: [{ gene: "Gad2", minFraction: 0 }] })).toBe(false);
    expect(indexOnly({ disease: ["normal"] })).toBe(true);
    expect(indexOnly({ ageMaxDays: 30 })).toBe(true);
    expect(indexOnly({ genes: [{ gene: "Gad2", minFraction: 0.05 }] })).toBe(true);
  });

  it("maps onto the package reader's filters, every row kept", () => {
    expect(
      toLibraryFilters({ tissue: ["brain"], ageMinDays: 56, genes: [{ gene: "Gad2", minFraction: 0.05 }] }),
    ).toMatchObject({
      tissue: ["brain"],
      age_days_min: 56,
      genes: [{ gene: "Gad2", min_fraction: 0.05 }],
      collapse_rereleases: false,
    });
    expect(without({ ageMinDays: 1, ageMaxDays: 2, sex: "male" }, "age")).toEqual({ sex: "male" });
  });
});

// Six index rows; the fake `match` applies organism / tissue (by organ or
// term) / technology / sex like the index would.
const ROWS: Record<string, FacetRow> = {
  a: { organism: "mouse", tissue_system: "nervous system", tissue_organ: "brain", tissue: "hypothalamus", technology: "vizgen_merscope", meyes_sex: "male", timepoint_kind: "age", timepoint_days: 70, meyes_metadata_from: "store" },
  b: { organism: "mouse", tissue_system: "nervous system", tissue_organ: "brain", tissue: "brain", technology: "10x_visium", disease: "normal", meyes_metadata_from: "sddb" },
  c: { organism: "mouse", tissue_system: "nervous system", tissue_organ: "spinal cord", tissue: "spinal cord", technology: "10x_visium", meyes_sex: "female", timepoint_kind: "age", timepoint_days: 400, meyes_metadata_from: "sddb" },
  d: { organism: "human", tissue_system: "nervous system", tissue_organ: "brain", tissue: "cerebral cortex", technology: "10x_xenium", disease: "Alzheimer disease", meyes_metadata_from: "sddb" },
  e: { organism: "human", tissue_system: "digestive system", tissue_organ: "colon", tissue: "colon", technology: "10x_visium", disease: "colorectal cancer", meyes_metadata_from: "sddb" },
  f: { organism: "rat", technology: "merfish", meyes_metadata_from: "explore" },
};

const fakeSource: FacetSource = {
  release: "meyes-index-test",
  row: (id) => ROWS[id],
  technologyLabel: (id) => ({ vizgen_merscope: "Vizgen MERSCOPE", "10x_visium": "10x Visium" })[id],
  async match(f) {
    if (f.organism?.includes("unicorn"))
      return { ids: new Set(), notes: [], unknown: 'No organism "unicorn"' };
    const ids = Object.entries(ROWS)
      .filter(([, r]) => !f.organism || f.organism.includes(r.organism as string))
      .filter(([, r]) => !f.tissue || f.tissue.some((t) => t === r.tissue_organ || t === r.tissue))
      .filter(([, r]) => !f.technology || f.technology.includes(r.technology as string))
      .filter(([, r]) => !f.sex || r.meyes_sex === f.sex)
      .map(([id]) => id);

    return { ids: new Set(ids), notes: f.tissue ? [`"${f.tissue}" with everything inside`] : [] };
  },
};

describe("sidebar counts", () => {
  it("counts each facet over the datasets matching the other filters, every value kept", async () => {
    const r = await sidebarFacets(fakeSource, { organism: ["mouse"], tissue: ["brain"] });

    expect(r.total).toBe(2); // a, b
    expect(r.notes).toEqual(['"brain" with everything inside']);
    // organism counted without the organism filter: brain rows of every
    // organism; rat stays, at 0, in the whole index's order
    expect(r.organism.values).toEqual([
      { value: "mouse", count: 2 },
      { value: "human", count: 1 },
      { value: "rat", count: 0 },
    ]);
    // technology among mouse brain, labelled; the others kept at 0
    expect(r.technology.values).toEqual([
      { value: "10x_visium", label: "10x Visium", count: 1 },
      { value: "10x_xenium", count: 0 },
      { value: "merfish", count: 0 },
      { value: "vizgen_merscope", label: "Vizgen MERSCOPE", count: 1 },
    ]);
    // disease: one normal, one not recorded; the rest kept at 0
    expect(r.disease).toEqual({
      values: [
        { value: "Alzheimer disease", count: 0 },
        { value: "colorectal cancer", count: 0 },
        { value: "normal", count: 1 },
      ],
      unrecorded: 1,
    });
    // tissue counted without the tissue filter: every mouse row; the whole
    // tree kept
    expect(r.tissue.tree).toEqual([
      {
        name: "nervous system",
        count: 3,
        children: [
          {
            name: "brain",
            count: 2,
            children: [
              { name: "cerebral cortex", count: 0, children: [] },
              { name: "hypothalamus", count: 1, children: [] },
            ],
          },
          { name: "spinal cord", count: 1, children: [] },
        ],
      },
      { name: "digestive system", count: 0, children: [{ name: "colon", count: 0, children: [] }] },
    ]);
    expect(r.age).toEqual({ recorded: 1, unrecorded: 1, minDays: 70, maxDays: 70 });
  });

  it("puts a row with no tissue aside and one with only a technology under other tissues", () => {
    const t = tissueTree([
      ROWS.f,
      { tissue: "blood" },
      { tissue: "unknown", tissue_organ: "unknown", tissue_system: "unknown" },
    ]);

    // "unknown" everywhere is not recorded, not a system called "unknown"
    expect(t.unrecorded).toBe(2);
    expect(t.tree).toEqual([
      { name: "other tissues", count: 1, children: [{ name: "blood", count: 1, children: [] }] },
    ]);
  });

  it("passes an unknown value on", async () => {
    const r = await sidebarFacets(fakeSource, { organism: ["unicorn"] });

    expect(r.total).toBe(0);
    expect(r.unknown).toMatch(/unicorn/);
  });
});

describe("modality and images", () => {
  it("reads one modality and the image kinds it knows", () => {
    const f = parseSidebar(
      new URLSearchParams("modality=protein&image=he&image=if&image=xray"),
    );

    expect(f).toEqual({ modality: "protein", images: ["he", "if"] });
    expect(indexOnly(f)).toBe(true);
    expect(sidebarParams(f).toString()).toBe("modality=protein&image=he&image=if");
    expect(toLibraryFilters(f)).toMatchObject({ modality: "protein", image: ["he", "if"] });
  });

  it("counts a dataset of several modalities under each, and images where recorded", async () => {
    const rows: Record<string, FacetRow> = {
      r1: { modality: "RNA", hne_image: true, if_image: false },
      r2: { modality: "RNA|protein", hne_image: "True", if_image: "True" },
      r3: { modality: "protein", hne_image: false },
      r4: { modality: "unknown" },
    };
    const src: FacetSource = {
      release: "t",
      row: (id) => rows[id],
      technologyLabel: () => undefined,
      match: async () => ({ ids: new Set(Object.keys(rows)), notes: [] }),
    };
    const r = await sidebarFacets(src, {});

    expect(r.modality).toEqual({
      // equal counts: alphabetical, case aside
      values: [
        { value: "protein", count: 2 },
        { value: "RNA", count: 2 },
      ],
      unrecorded: 1,
    });
    expect(r.image).toEqual({
      values: [
        { value: "he", label: "H&E image", count: 2 },
        { value: "if", label: "Immunofluorescence image", count: 1 },
      ],
      unrecorded: 1,
    });
  });

  it("never splits a value by case: counted under the spelling seen most", async () => {
    const rows: Record<string, FacetRow> = {
      r1: { disease: "Breast cancer" },
      r2: { disease: "breast cancer" },
      r3: { disease: "Breast cancer" },
      r4: { disease: "Unknown" },
    };
    const src: FacetSource = {
      release: "t",
      row: (id) => rows[id],
      technologyLabel: () => undefined,
      match: async () => ({ ids: new Set(Object.keys(rows)), notes: [] }),
    };

    expect((await sidebarFacets(src, {})).disease).toEqual({
      values: [{ value: "Breast cancer", count: 3 }],
      unrecorded: 1,
    });
  });

  it("offers no image values while the index has no image columns", () => {
    expect(imageFacet([{ organism: "mouse" }, { organism: "human" }])).toEqual({
      values: [],
      unrecorded: 2,
    });
  });
});

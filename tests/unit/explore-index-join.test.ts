import { describe, expect, it, vi } from "vitest";

vi.mock("@/lib/prisma", () => ({ prisma: {} }));

import { joinCatalog, toCatalogIds } from "@/lib/explore/index-source";

// The index carries production's CatalogDataset ids; another database (dev)
// holds the same datasets under other ids, found by SpatialData-DB uid or BIL
// code (2026-12-15: every sidebar search on dev answered nothing).
describe("joinCatalog", () => {
  const index = [
    { meyes_id: "prod-sddb", uid: "U1", bil_code: null },
    { meyes_id: "prod-bil", uid: "U2", bil_code: "ace-dip-vat" },
    { meyes_id: "same", uid: null, bil_code: null },
    { meyes_id: "gone", uid: "U9", bil_code: "ace-zzz-zzz" },
  ];

  it("matches by id first, then uid, then BIL code", () => {
    const join = joinCatalog(index, [
      { id: "dev-sddb", sddbUid: "U1", bilCode: null },
      { id: "dev-bil", sddbUid: null, bilCode: "ACE-DIP-VAT" },
      { id: "same", sddbUid: null, bilCode: null },
      { id: "dev-new", sddbUid: null, bilCode: null },
    ]);

    expect(join.toCatalog("prod-sddb")).toBe("dev-sddb");
    expect(join.toCatalog("prod-bil")).toBe("dev-bil");
    expect(join.toCatalog("same")).toBe("same");
    expect(join.toCatalog("gone")).toBeUndefined();
    expect([...join.covered].sort()).toEqual(["dev-bil", "dev-sddb", "same"]);
  });

  it("prefers the id when the database is the one the index was built from", () => {
    const join = joinCatalog(index, [
      { id: "prod-sddb", sddbUid: "U1", bilCode: null },
      { id: "other", sddbUid: "U2", bilCode: null },
      { id: "prod-bil", sddbUid: null, bilCode: "ace-dip-vat" },
    ]);

    expect(join.toCatalog("prod-sddb")).toBe("prod-sddb");
    expect(join.toCatalog("prod-bil")).toBe("prod-bil");
  });

  it("translates a match set, dropping rows this database lacks", () => {
    const join = joinCatalog(index, [
      { id: "dev-sddb", sddbUid: "U1", bilCode: null },
    ]);

    expect([...toCatalogIds(join, ["prod-sddb", "gone", "same"])]).toEqual([
      "dev-sddb",
    ]);
  });
});

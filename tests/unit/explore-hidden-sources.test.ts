import { describe, expect, it } from "vitest";

import {
  HIDDEN_SOURCES,
  catalogFeaturedWhere,
  catalogListWhere,
  catalogRowWhere,
  sourceHidden,
} from "@/lib/explore/visibility";

// SpatialData-DB is hidden on the site while its hosting is down
// (2026-12-15). Every list, the featured row and a single row opened by id
// carry the condition; emptying HIDDEN_SOURCES removes it everywhere.
describe("hidden sources", () => {
  const hidden = { source: { notIn: [...HIDDEN_SOURCES] } };

  it("hides SpatialData-DB for now", () => {
    expect(HIDDEN_SOURCES).toContain("sddb");
    expect(sourceHidden("sddb")).toBe(true);
    expect(sourceHidden("bil")).toBe(false);
    expect(sourceHidden(null)).toBe(false);
  });

  it("is in every rule, for admins too", () => {
    for (const isAdmin of [false, true]) {
      expect(catalogRowWhere(isAdmin).AND).toContainEqual(hidden);
      expect(JSON.stringify(catalogFeaturedWhere(isAdmin))).toContain(
        JSON.stringify(hidden),
      );
      for (const cat of ["all", "featured", "bil", "sddb", "community"] as const)
        expect(catalogListWhere(cat, isAdmin).AND).toContainEqual(hidden);
    }
  });
});

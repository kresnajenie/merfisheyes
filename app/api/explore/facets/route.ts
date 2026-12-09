import { NextRequest, NextResponse } from "next/server";

import { sidebarFacets } from "@/lib/explore/index-facets";
import { parseSidebar } from "@/lib/explore/index-query";
import { facetSource } from "@/lib/explore/index-source";
import {
  INDEX_ONLY_TIMEOUT_MS,
  indexSearchOn,
  withIndex,
} from "@/lib/explore/search";

// GET /api/explore/facets — the Explore sidebar's counts from the published
// index (docs/plans/METADATA.md step 8): for organism, technology, disease,
// sex and metadata source, the datasets matching every OTHER filter per
// value; tissue as a system → organ → tissue tree; how many record an age.
// Same filter parameters as /api/explore (lib/explore/index-query.ts).
// 404 while the index search is switched off (EXPLORE_SEARCH), so the page
// shows no sidebar; 503 when the index cannot be read just now.
export async function GET(req: NextRequest) {
  if (!indexSearchOn())
    return NextResponse.json({ enabled: false }, { status: 404 });
  const filters = parseSidebar(new URL(req.url).searchParams);
  const facets = await withIndex(
    async (signal) => sidebarFacets(await facetSource(signal), filters),
    INDEX_ONLY_TIMEOUT_MS,
  );

  if (!facets)
    return NextResponse.json(
      { enabled: true, error: "The index could not be read; try again." },
      { status: 503 },
    );

  return NextResponse.json(
    { enabled: true, ...facets },
    // The index changes when it is rebuilt, not per request
    {
      headers: {
        "Cache-Control": "public, s-maxage=300, stale-while-revalidate=600",
      },
    },
  );
}

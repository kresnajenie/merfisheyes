import { NextRequest, NextResponse } from "next/server";

import { parseSidebar } from "@/lib/explore/index-query";
import { geneSuggestions } from "@/lib/explore/index-source";
import {
  INDEX_ONLY_TIMEOUT_MS,
  indexSearchOn,
  withIndex,
} from "@/lib/explore/search";
import { PREFIX_MIN } from "@/packages/merfisheyes-mcp/src/library/data.ts";

// GET /api/explore/genes?prefix=ntrk — the sidebar's gene box: symbols
// starting with the prefix (lower case, as the index keys them), each with
// how many datasets matching the other filters measure it, most first; at
// most 50 (`truncated` says more matched). Shorter than two characters:
// nothing. Same filter parameters as /api/explore.
export async function GET(req: NextRequest) {
  if (!indexSearchOn())
    return NextResponse.json({ enabled: false }, { status: 404 });
  const params = new URL(req.url).searchParams;
  const prefix = (params.get("prefix") ?? "").trim();

  if (prefix.length < PREFIX_MIN)
    return NextResponse.json({ enabled: true, genes: [], truncated: false });
  const filters = parseSidebar(params);

  // The gene box is the subject: its own genes do not narrow its suggestions
  delete filters.genes;
  const found = await withIndex(
    (signal) => geneSuggestions(prefix, filters, signal),
    INDEX_ONLY_TIMEOUT_MS,
  );

  if (!found)
    return NextResponse.json(
      { enabled: true, error: "The index could not be read; try again." },
      { status: 503 },
    );

  return NextResponse.json(
    { enabled: true, ...found },
    {
      headers: {
        "Cache-Control": "public, s-maxage=300, stale-while-revalidate=600",
      },
    },
  );
}

import { Suspense } from "react";

import { prisma } from "@/lib/prisma";
import { CARD_SELECT, FEATURED_FIRST_ORDER_BY } from "@/lib/explore/query";
import { catalogListWhere } from "@/lib/explore/visibility";
import { indexSearchOn } from "@/lib/explore/search";
import { title } from "@/components/primitives";
import { ExplorePageClient } from "@/components/explore/explore-page-client";
import { ExploreBackground } from "@/components/explore/explore-background";
import { facetLabels } from "@/lib/catalog/vocabulary";

// Revalidate every 60 seconds — cached page served instantly, rebuilt in
// background. This only works because the page fetches public data only and
// never touches auth() (which would force per-request dynamic rendering).
// Admin-only internal datasets are loaded client-side via /api/auth/role +
// /api/explore?tab=internal, so they don't break the cache.
export const revalidate = 60;

// The main "All" grid: curated content PLUS approved community submissions,
// as a non-admin sees it (lib/explore/visibility.ts).
const allBase = catalogListWhere("all", false);

// Fetch all initial public data in a single DB round-trip. Card-slim rows
// only (CARD_SELECT — no genes arrays): this payload is embedded in the
// cached HTML, so its size directly gates first paint.
async function loadPublicData() {
  // The first page as the unfiltered "All" view orders it: featured first
  // (lib/explore/search.ts asks the same for page 2 on)
  const [items, total, speciesRaw, tissueRaw, platformRaw] = await Promise.all([
    prisma.catalogDataset.findMany({
      where: allBase,
      select: CARD_SELECT,
      orderBy: FEATURED_FIRST_ORDER_BY,
      take: 20,
    }),
    prisma.catalogDataset.count({ where: allBase }),
    prisma.catalogDataset.findMany({
      where: { ...allBase, species: { not: null } },
      select: { species: true },
      distinct: ["species"],
      orderBy: { species: "asc" },
    }),
    prisma.catalogDataset.findMany({
      where: { ...allBase, tissue: { not: null } },
      select: { tissue: true },
      distinct: ["tissue"],
      orderBy: { tissue: "asc" },
    }),
    prisma.catalogDataset.findMany({
      where: { ...allBase, platform: { not: null } },
      select: { platform: true },
      distinct: ["platform"],
      orderBy: { platform: "asc" },
    }),
  ]);

  return {
    items,
    total,
    // one label per value (lib/catalog/vocabulary.ts), as catalogFacets
    filters: {
      species: facetLabels(
        "species",
        speciesRaw.map((r) => r.species).filter(Boolean) as string[],
      ),
      tissues: facetLabels(
        "tissue",
        tissueRaw.map((r) => r.tissue).filter(Boolean) as string[],
      ),
      platforms: facetLabels(
        "platform",
        platformRaw.map((r) => r.platform).filter(Boolean) as string[],
      ),
    },
  };
}

export default async function ExplorePage() {
  // Degrade gracefully if the DB is briefly unreachable during the ISR
  // (build-time) render: serve an empty shell instead of failing the build.
  // The `ssrFailed` flag tells the client to hydrate from /api/explore, and
  // ISR regenerates a correct page within `revalidate` once the DB recovers.
  let data: Awaited<ReturnType<typeof loadPublicData>> | null = null;

  try {
    data = await loadPublicData();
  } catch (err) {
    // eslint-disable-next-line no-console
    console.error(
      "[explore] initial data load failed; serving empty shell",
      err,
    );
  }

  const ssrFailed = data === null;
  const items = data?.items ?? [];
  const total = data?.total ?? 0;
  const filters = data?.filters ?? { species: [], tissues: [], platforms: [] };

  // Serialize dates for client
  const serialize = (list: unknown) => JSON.parse(JSON.stringify(list));

  return (
    <>
      <ExploreBackground />
      <div className="w-full relative z-10">
        <div className="mb-8">
          <h1 className={title({ size: "lg" })}>
            <span className={title({ color: "violet", size: "lg" })}>
              Explore
            </span>{" "}
            Datasets
          </h1>
          <p className="text-default-500 mt-4">
            Browse and visualize our curated collection of spatial
            transcriptomics datasets
          </p>
        </div>

        <Suspense>
          <ExplorePageClient
            indexOn={indexSearchOn()}
            initialFilters={filters}
            initialItems={serialize(items)}
            initialTotal={total}
            ssrFailed={ssrFailed}
          />
        </Suspense>
      </div>
    </>
  );
}

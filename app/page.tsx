import { HomeContent } from "@/components/home/home-content";
import { CARD_SELECT } from "@/lib/explore/query";
import { catalogFeaturedWhere } from "@/lib/explore/visibility";
import { prisma } from "@/lib/prisma";

// Served from cache and rebuilt in the background, as /explore is: the
// example datasets arrive with the page instead of after it. Public rows
// only, and no auth() here, which would make the page per-request.
export const revalidate = 60;

export default async function Home() {
  // The examples are an extra: a database that cannot answer must not take
  // the upload page down with it.
  const featured = await prisma.catalogDataset
    .findMany({
      where: catalogFeaturedWhere(false),
      select: CARD_SELECT,
      orderBy: { sortOrder: "asc" },
    })
    .catch(() => []);

  return <HomeContent featured={JSON.parse(JSON.stringify(featured))} />;
}

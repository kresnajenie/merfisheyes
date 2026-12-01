import type { Prisma } from "@prisma/client";

import { prisma } from "@/lib/prisma";
import {
  CARD_ORDER_BY,
  CARD_SELECT,
  findGeneMatchIds,
  findMatchedGenes,
  parseGeneTokens,
} from "@/lib/explore/query";
import {
  type IndexFilterResult,
  type IndexQuery,
  filterThroughIndex,
  hasIndexFilters,
} from "@/lib/explore/index-filter";
import { indexSide, postgresSide } from "@/lib/explore/index-source";
import {
  type ExploreCategory,
  catalogFacetWhere,
  catalogFeaturedWhere,
  catalogListWhere,
} from "@/lib/explore/visibility";

/**
 * The Explore search — one implementation for /api/explore and the agent API
 * (/api/agent/v1/catalog/search). Visibility is lib/explore/visibility.ts.
 *
 * With EXPLORE_SEARCH=index (docs/plans/METADATA.md step 6, M16) the species
 * / tissue / platform / gene filters are answered by the published index —
 * the same reader the MCP's meyes_find_datasets uses — and Postgres keeps
 * free text, dataset type, visibility, order, paging and the cards.
 */

export interface CatalogSearch {
  search?: string;
  species?: string;
  tissue?: string;
  platform?: string;
  /** Tokens, comma or space separated: every token must match — as a
   * substring on Postgres, as a symbol prefix through the index. */
  genes?: string;
  /** Comma-separated symbols, each matched exactly (case-insensitive). */
  genesExact?: string;
  datasetType?: string;
  category?: ExploreCategory;
  skip: number;
  take: number;
}

const escapeIlike = (s: string) => s.replace(/[\\%_]/g, (m) => `\\${m}`);

export async function searchCatalog(q: CatalogSearch, isAdmin: boolean) {
  const conditions: Prisma.CatalogDatasetWhereInput[] = [
    catalogListWhere(q.category ?? "all", isAdmin),
  ];

  const search = q.search?.trim() ?? "";

  if (search) {
    // Tokenize on whitespace: each token must match SOME searched field
    // (title / description / bil_code / a tag element / metadata.investigator),
    // tokens AND'd together. Lets "mouse brain" match a row where one field
    // contains "mouse" and another contains "brain".
    const tokens = search.split(/\s+/).filter(Boolean).slice(0, 10);

    if (tokens.length > 0) {
      const args = tokens.map((t) => `%${escapeIlike(t)}%`);
      const perTokenSql = tokens
        .map((_, i) => {
          const p = `$${i + 1}`;

          return `(
            title ILIKE ${p} ESCAPE '\\' OR
            description ILIKE ${p} ESCAPE '\\' OR
            bil_code ILIKE ${p} ESCAPE '\\' OR
            metadata->>'investigator' ILIKE ${p} ESCAPE '\\' OR
            EXISTS (SELECT 1 FROM unnest(tags) tg WHERE tg ILIKE ${p} ESCAPE '\\')
          )`;
        })
        .join(" AND ");
      const matchingIds = await prisma.$queryRawUnsafe<{ id: string }[]>(
        `SELECT id FROM catalog_datasets WHERE ${perTokenSql}`,
        ...args,
      );

      conditions.push({ id: { in: matchingIds.map((r) => r.id) } });
    }
  }
  if (q.datasetType)
    conditions.push({ entries: { some: { datasetType: q.datasetType } } });

  const geneTokens = parseGeneTokens(q.genes?.trim() ?? "");
  const geneList = (q.genesExact ?? "")
    .split(",")
    .map((g) => g.trim())
    .filter(Boolean);

  // Through the index when switched on; null when not switched on, nothing
  // for it to filter, or it failed — then today's Postgres rules.
  const viaIndex =
    process.env.EXPLORE_SEARCH === "index"
      ? await indexFilters({
          species: q.species,
          tissue: q.tissue,
          platform: q.platform,
          genes: geneTokens,
          genesExact: geneList,
        })
      : null;

  if (viaIndex) conditions.push({ id: { in: [...viaIndex.ids] } });
  else await pushPostgresFilters(conditions, q, geneTokens, geneList);

  const where: Prisma.CatalogDatasetWhereInput = { AND: conditions };

  const [items, total] = await Promise.all([
    prisma.catalogDataset.findMany({
      where,
      select: CARD_SELECT,
      orderBy: CARD_ORDER_BY,
      skip: q.skip,
      take: q.take,
    }),
    prisma.catalogDataset.count({ where }),
  ]);

  // Which genes actually matched, per card, for the current page only. The
  // exact chips are included so their hits show up too. Rows the index
  // answered carry the symbols it matched; the rest ask Postgres.
  const highlightTokens = [...geneTokens, ...geneList];
  const fromIndex = viaIndex?.matchedGenes ?? new Map<string, string[]>();
  const rest = items.map((i) => i.id).filter((id) => !fromIndex.has(id));
  const matchedByItem: Record<string, string[]> =
    highlightTokens.length > 0
      ? {
          ...(rest.length > 0
            ? await findMatchedGenes(rest, highlightTokens)
            : {}),
          ...Object.fromEntries(fromIndex),
        }
      : {};
  const itemsOut = items.map((i) =>
    highlightTokens.length > 0
      ? { ...i, matchedGenes: matchedByItem[i.id] ?? [] }
      : i,
  );

  return { items: itemsOut, total };
}

/** Today's Postgres rules for species / tissue / platform and genes. */
async function pushPostgresFilters(
  conditions: Prisma.CatalogDatasetWhereInput[],
  q: CatalogSearch,
  geneTokens: string[],
  geneList: string[],
) {
  if (q.species)
    conditions.push({ species: { equals: q.species, mode: "insensitive" } });
  if (q.tissue)
    conditions.push({ tissue: { equals: q.tissue, mode: "insensitive" } });
  if (q.platform)
    conditions.push({ platform: { equals: q.platform, mode: "insensitive" } });

  // Gene search: live as-you-type, case-insensitive substring per token.
  // "ntrk, bdnf" (or "ntrk bdnf") = datasets whose gene list matches BOTH
  // "ntrk" and "bdnf" somewhere. Each token's ILIKE hits the pg_trgm GIN
  // index on catalog_genes_text(genes).
  if (geneTokens.length > 0) {
    const ids = await findGeneMatchIds(geneTokens);

    conditions.push({ id: { in: ids } });
  }

  if (geneList.length > 0) {
    const matchingIds = await prisma.$queryRawUnsafe<{ id: string }[]>(
      `SELECT id FROM catalog_datasets WHERE ${geneList
        .map(
          (_, i) =>
            `EXISTS (SELECT 1 FROM unnest(genes) g WHERE g ILIKE $${i + 1})`,
        )
        .join(" AND ")}`,
      ...geneList,
    );

    conditions.push({ id: { in: matchingIds.map((r) => r.id) } });
  }
}

/** How long a search waits on the index before using Postgres (M16: a cold
 * load is ~1.1 s and crosses regions to S3). */
const INDEX_TIMEOUT_MS = 3000;

async function indexFilters(q: IndexQuery): Promise<IndexFilterResult | null> {
  if (!hasIndexFilters(q)) return null;
  const controller = new AbortController();
  let timer: ReturnType<typeof setTimeout> | undefined;

  try {
    return await Promise.race([
      (async () =>
        filterThroughIndex(
          q,
          await indexSide(controller.signal),
          postgresSide,
        ))(),
      new Promise<never>((_, reject) => {
        timer = setTimeout(() => {
          controller.abort();
          reject(new Error(`the index took over ${INDEX_TIMEOUT_MS} ms`));
        }, INDEX_TIMEOUT_MS);
      }),
    ]);
  } catch (e) {
    // eslint-disable-next-line no-console
    console.warn("[explore] index search failed; using Postgres:", e);

    return null;
  } finally {
    clearTimeout(timer);
  }
}

/** The featured carousel. */
export function featuredCatalog(isAdmin: boolean) {
  return prisma.catalogDataset.findMany({
    where: catalogFeaturedWhere(isAdmin),
    select: CARD_SELECT,
    orderBy: { sortOrder: "asc" },
  });
}

/** Distinct species / tissue / platform values over the rows "all" shows. */
export async function catalogFacets(isAdmin: boolean) {
  const where = catalogFacetWhere(isAdmin);
  const [speciesRaw, tissueRaw, platformRaw] = await Promise.all([
    prisma.catalogDataset.findMany({
      where: { AND: [where, { species: { not: null } }] },
      select: { species: true },
      distinct: ["species"],
      orderBy: { species: "asc" },
    }),
    prisma.catalogDataset.findMany({
      where: { AND: [where, { tissue: { not: null } }] },
      select: { tissue: true },
      distinct: ["tissue"],
      orderBy: { tissue: "asc" },
    }),
    prisma.catalogDataset.findMany({
      where: { AND: [where, { platform: { not: null } }] },
      select: { platform: true },
      distinct: ["platform"],
      orderBy: { platform: "asc" },
    }),
  ]);

  return {
    species: speciesRaw.map((r) => r.species).filter((v): v is string => !!v),
    tissues: tissueRaw.map((r) => r.tissue).filter((v): v is string => !!v),
    platforms: platformRaw
      .map((r) => r.platform)
      .filter((v): v is string => !!v),
  };
}

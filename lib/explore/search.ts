import type { Prisma } from "@prisma/client";

import { prisma } from "@/lib/prisma";
import {
  CARD_ORDER_BY,
  FEATURED_FIRST_ORDER_BY,
  CARD_SELECT,
  findGeneMatchIds,
  findMatchedGenes,
  parseGeneTokens,
} from "@/lib/explore/query";
import {
  type IndexQuery,
  filterThroughIndex,
  hasIndexFilters,
} from "@/lib/explore/index-filter";
import {
  type SidebarFilters,
  hasSidebar,
  indexOnly,
} from "@/lib/explore/index-query";
import {
  indexSide,
  postgresSide,
  sidebarIds,
  sidebarPostgres,
} from "@/lib/explore/index-source";
import {
  type ExploreCategory,
  catalogFacetWhere,
  catalogFeaturedWhere,
  catalogListWhere,
} from "@/lib/explore/visibility";
import { facetLabels, spellingsMatching } from "@/lib/catalog/vocabulary";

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
  /** The sidebar's filters (lib/explore/index-query.ts), answered by the
   * index when EXPLORE_SEARCH=index. */
  sidebar?: SidebarFilters;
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
  const indexOn = indexSearchOn();
  const pills: IndexQuery = {
    species: q.species,
    tissue: q.tissue,
    platform: q.platform,
    genes: geneTokens,
    genesExact: geneList,
  };
  const viaIndex =
    indexOn && hasIndexFilters(pills)
      ? await withIndex((signal) =>
          (async () =>
            filterThroughIndex(pills, await indexSide(signal), postgresSide))(),
        )
      : null;
  const notes: string[] = [...(viaIndex?.notes ?? [])];

  if (viaIndex) conditions.push({ id: { in: [...viaIndex.ids] } });
  else await pushPostgresFilters(conditions, q, geneTokens, geneList);

  // The sidebar's filters (organism, tissue tree, technology, disease, sex,
  // age, genes measured or expressed, metadata source) — the index's alone.
  const sidebar = q.sidebar && hasSidebar(q.sidebar) ? q.sidebar : null;

  if (sidebar && !indexOn) {
    notes.push(
      "The index search is not switched on here: the organism, tissue, technology, disease, sex, age, gene and metadata filters were not applied.",
    );
  } else if (sidebar) {
    const s = await withIndex(
      (signal) => sidebarIds(sidebar, signal),
      indexOnly(sidebar) ? INDEX_ONLY_TIMEOUT_MS : INDEX_TIMEOUT_MS,
    );

    if (s) {
      conditions.push({ id: { in: [...s.ids] } });
      notes.push(...s.notes);
    } else {
      conditions.push({ id: { in: [...(await sidebarPostgres(sidebar))] } });
      notes.push(
        "The index could not be read just now: organism, tissue, technology and measured genes were matched by name; disease, sex, age, expression and metadata filters were not applied.",
      );
    }
  }

  const where: Prisma.CatalogDatasetWhereInput = { AND: conditions };
  // Nothing narrows "All" (only the visibility rule): featured come first
  const unfiltered = (q.category ?? "all") === "all" && conditions.length === 1;

  const [items, total] = await Promise.all([
    prisma.catalogDataset.findMany({
      where,
      select: CARD_SELECT,
      orderBy: unfiltered ? FEATURED_FIRST_ORDER_BY : CARD_ORDER_BY,
      skip: q.skip,
      take: q.take,
    }),
    prisma.catalogDataset.count({ where }),
  ]);

  // Which genes actually matched, per card, for the current page only. The
  // exact chips are included so their hits show up too. Postgres names them
  // as the dataset spells them; where its list lacks them, the symbols the
  // index matched (lower case, as the index keys them).
  const highlightTokens = [...geneTokens, ...geneList];
  const fromIndex = viaIndex?.matchedGenes ?? new Map<string, string[]>();
  const fromPostgres =
    highlightTokens.length > 0 && items.length > 0
      ? await findMatchedGenes(
          items.map((i) => i.id),
          highlightTokens,
        )
      : {};
  const itemsOut = items.map((i) =>
    highlightTokens.length > 0
      ? {
          ...i,
          matchedGenes: fromPostgres[i.id]?.length
            ? fromPostgres[i.id]
            : (fromIndex.get(i.id) ?? []),
        }
      : i,
  );

  return notes.length
    ? { items: itemsOut, total, notes }
    : { items: itemsOut, total };
}

/** Is the index search switched on (METADATA.md step 6, M16)? */
export function indexSearchOn(): boolean {
  return process.env.EXPLORE_SEARCH === "index";
}

/** Rows whose `field` is any spelling of `chosen` (lib/catalog/vocabulary.ts). */
async function anySpelling(
  field: "species" | "tissue" | "platform",
  chosen: string,
): Promise<Prisma.CatalogDatasetWhereInput> {
  const raws = (
    await prisma.catalogDataset.findMany({
      where: { [field]: { not: null } },
      select: { [field]: true },
      distinct: [field],
    })
  )
    .map((r) => (r as unknown as Record<string, string | null>)[field])
    .filter((v): v is string => !!v);

  return {
    OR: spellingsMatching(field, chosen, raws).map((v) => ({
      [field]: { equals: v, mode: "insensitive" as const },
    })),
  };
}

/** Today's Postgres rules for species / tissue / platform and genes. */
async function pushPostgresFilters(
  conditions: Prisma.CatalogDatasetWhereInput[],
  q: CatalogSearch,
  geneTokens: string[],
  geneList: string[],
) {
  // a value chosen matches every spelling of it ("Mouse" finds "Mice")
  if (q.species) conditions.push(await anySpelling("species", q.species));
  if (q.tissue) conditions.push(await anySpelling("tissue", q.tissue));
  if (q.platform) conditions.push(await anySpelling("platform", q.platform));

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

/** How long a search waits on the index before using Postgres, when
 * Postgres can answer the same filters (today's dropdowns; M16: a cold load
 * is ~1.1 s and crosses regions to S3). */
export const INDEX_TIMEOUT_MS = 3000;

/** How long it waits when only the index can answer (disease, sex, age,
 * expression, metadata source; the sidebar's counts and gene box): the gene
 * files take ~2.5 s to open in a fresh process (2026-12-03, local disk),
 * after which a gene is 50–130 ms. */
export const INDEX_ONLY_TIMEOUT_MS = 10_000;

/** Run `work` against the index; null if it fails or takes over `ms` (the
 * caller then uses Postgres, or says it cannot answer). */
export async function withIndex<T>(
  work: (signal: AbortSignal) => Promise<T>,
  ms: number = INDEX_TIMEOUT_MS,
): Promise<T | null> {
  const controller = new AbortController();
  let timer: ReturnType<typeof setTimeout> | undefined;

  try {
    return await Promise.race([
      work(controller.signal),
      new Promise<never>((_, reject) => {
        timer = setTimeout(() => {
          controller.abort();
          reject(new Error(`the index took over ${ms} ms`));
        }, ms);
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

  // one label per value: "Mice" and "Mouse", "Xenium" and "10x_xenium"
  // are one (lib/catalog/vocabulary.ts)
  return {
    species: facetLabels(
      "species",
      speciesRaw.map((r) => r.species).filter((v): v is string => !!v),
    ),
    tissues: facetLabels(
      "tissue",
      tissueRaw.map((r) => r.tissue).filter((v): v is string => !!v),
    ),
    platforms: facetLabels(
      "platform",
      platformRaw.map((r) => r.platform).filter((v): v is string => !!v),
    ),
  };
}

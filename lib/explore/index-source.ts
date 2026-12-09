import type { IndexSide, PostgresSide } from "@/lib/explore/index-filter";
import type { FacetRow, FacetSource } from "@/lib/explore/index-facets";

import { prisma } from "@/lib/prisma";
import { findGeneMatchIds } from "@/lib/explore/query";
import {
  type SidebarFilters,
  hasSidebar,
  indexOnly,
  toLibraryFilters,
} from "@/lib/explore/index-query";
import {
  type LibraryIndex,
  PREFIX_LIMIT,
  libraryIndex,
} from "@/packages/merfisheyes-mcp/src/library/data.ts";
import {
  type Filters,
  matchIds,
} from "@/packages/merfisheyes-mcp/src/library/search.ts";

/**
 * Explore's side of the published index (docs/plans/METADATA.md steps 6, 8),
 * through the MCP package's reader — one reader and one set of rules for
 * agents and people (MCP.md D23): `matchIds` for filters, `measuredPrefix`
 * for genes typed. Also today's Postgres rules, for the rows the index's
 * build does not hold yet.
 */

const warmed = new WeakSet<LibraryIndex>();

/**
 * The index, and — once per build loaded — its gene files opened in the
 * background. The first gene question in a fresh process otherwise pays for
 * opening them (row-order check, footers, the decompressor): 3.4 s measured
 * 2026-11-28, over the 3 s a search waits before using Postgres.
 */
export async function loadIndex(signal?: AbortSignal): Promise<LibraryIndex> {
  const index = await libraryIndex(undefined, signal);

  if (!warmed.has(index)) {
    warmed.add(index);
    void Promise.allSettled([index.measured("gad1"), index.expression("gad1")]);
  }

  return index;
}

/** The sidebar's filters through the index's own rules. */
export function sidebarMatch(index: LibraryIndex) {
  return (f: SidebarFilters) => matchIds(index, toLibraryFilters(f) as Filters);
}

/** The published index, as index-facets.ts asks it. */
export async function facetSource(signal?: AbortSignal): Promise<FacetSource> {
  const index = await loadIndex(signal);
  const labels = new Map(index.technologies.map((t) => [t.id, t.label]));

  return {
    release: index.release,
    row: (id) => index.byMeyesId.get(id) as FacetRow | undefined,
    technologyLabel: (id) => labels.get(id),
    match: sidebarMatch(index),
  };
}

/**
 * Genes whose symbol starts with `prefix` (lower case, as the index keys
 * them), each with how many datasets matching `f` measure it, most first.
 */
export async function geneSuggestions(
  prefix: string,
  f: SidebarFilters,
  signal?: AbortSignal,
): Promise<{ genes: { symbol: string; count: number }[]; truncated: boolean }> {
  const index = await loadIndex(signal);
  const [found, scope] = await Promise.all([
    index.measuredPrefix(prefix, { limit: PREFIX_LIMIT }),
    hasSidebar(f) ? sidebarMatch(index)(f) : null,
  ]);
  const genes = found.symbols
    .map((s) => ({
      symbol: s.symbol,
      count: scope
        ? [...s.rows].filter((r) =>
            scope.ids.has(String(index.rows[r].meyes_id)),
          ).length
        : s.rows.size,
    }))
    .filter((g) => g.count > 0)
    .sort((a, b) => b.count - a.count || a.symbol.localeCompare(b.symbol));

  return { genes, truncated: found.truncated };
}

/**
 * The CatalogDataset ids passing the sidebar's filters: the index's matches,
 * plus — when every filter is one Postgres can also judge (organism, tissue,
 * technology, measured genes) — rows newer than the index's build that match
 * by name (M16 option a).
 */
export async function sidebarIds(
  f: SidebarFilters,
  signal?: AbortSignal,
): Promise<{ ids: Set<string>; notes: string[] }> {
  const index = await loadIndex(signal);
  const [m, own] = await Promise.all([
    sidebarMatch(index)(f),
    indexOnly(f) ? null : sidebarPostgres(f),
  ]);
  const ids = new Set(m.ids);

  for (const id of own ?? []) if (!index.byMeyesId.has(id)) ids.add(id);

  return { ids, notes: m.unknown ? [m.unknown, ...m.notes] : m.notes };
}

/**
 * The sidebar's organism / tissue / technology / measured-gene filters by
 * name on Postgres's own columns (any value of a facet; every facet): for
 * rows the index does not hold, and when the index cannot be read. The
 * index-only filters are not applied here.
 */
export async function sidebarPostgres(f: SidebarFilters): Promise<Set<string>> {
  const anyOf = (column: "species" | "tissue" | "platform", vals?: string[]) =>
    vals?.length
      ? [
          {
            OR: vals.map((v) => ({
              [column]: { equals: v, mode: "insensitive" as const },
            })),
          },
        ]
      : [];
  const [rows, ...geneSets] = await Promise.all([
    prisma.catalogDataset.findMany({
      where: {
        AND: [
          ...anyOf("species", f.organism),
          ...anyOf("tissue", f.tissue),
          ...anyOf("platform", f.technology),
        ],
      },
      select: { id: true },
    }),
    ...(f.genes ?? [])
      .filter((g) => g.minFraction === 0)
      .map((g) => postgresSide.geneExact(g.gene)),
  ]);

  return new Set(
    rows.map((r) => r.id).filter((id) => geneSets.every((s) => s.has(id))),
  );
}

/** The published index, as index-filter.ts asks it. */
export async function indexSide(signal?: AbortSignal): Promise<IndexSide> {
  const index = await loadIndex(signal);
  const idOfRow = (row: number) => String(index.rows[row].meyes_id);

  return {
    has: (id) => index.byMeyesId.has(id),
    match: (field, value) => matchIds(index, { [field]: [value] } as Filters),
    async prefix(p) {
      const r = await index.measuredPrefix(p, { limit: PREFIX_LIMIT });

      return {
        bySymbol: new Map(
          r.symbols.map((s) => [s.symbol, new Set([...s.rows].map(idOfRow))]),
        ),
        truncated: r.truncated,
      };
    },
    exact: async (symbol) =>
      (
        await matchIds(index, {
          genes: [{ gene: symbol, min_fraction: 0 }],
        } as Filters)
      ).ids,
  };
}

const ids = (rows: { id: string }[]) => new Set(rows.map((r) => r.id));
const escapeIlike = (s: string) => s.replace(/[\\%_]/g, (m) => `\\${m}`);

/** Today's Postgres rules, over every row (visibility is applied later). */
export const postgresSide: PostgresSide = {
  async equals(column, value) {
    return ids(
      await prisma.catalogDataset.findMany({
        where: { [column]: { equals: value, mode: "insensitive" } },
        select: { id: true },
      }),
    );
  },
  async genePrefix(token) {
    // The trigram index narrows to rows containing the token; the unnest
    // keeps those where a symbol starts with it.
    const t = escapeIlike(token);

    return ids(
      await prisma.$queryRawUnsafe<{ id: string }[]>(
        `SELECT id FROM catalog_datasets
          WHERE catalog_genes_text(genes) ILIKE $1 ESCAPE '\\'
            AND EXISTS (SELECT 1 FROM unnest(genes) g WHERE g ILIKE $2 ESCAPE '\\')`,
        `%${t}%`,
        `${t}%`,
      ),
    );
  },
  async geneExact(symbol) {
    const candidates = await findGeneMatchIds([symbol]);

    if (candidates.length === 0) return new Set();

    return ids(
      await prisma.$queryRawUnsafe<{ id: string }[]>(
        `SELECT id FROM catalog_datasets
          WHERE id = ANY($1)
            AND EXISTS (SELECT 1 FROM unnest(genes) g WHERE g ILIKE $2 ESCAPE '\\')`,
        candidates,
        escapeIlike(symbol),
      ),
    );
  },
};

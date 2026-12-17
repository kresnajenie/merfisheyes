import type { IndexSide, PostgresSide } from "@/lib/explore/index-filter";
import type { FacetRow, FacetSource } from "@/lib/explore/index-facets";

import { prisma } from "@/lib/prisma";
import { findGeneMatchIds } from "@/lib/explore/query";
import { HIDDEN_SOURCES, sourceHidden } from "@/lib/explore/visibility";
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

/**
 * The index's rows as this database's CatalogDataset ids. The index carries
 * the id of the database it was built from (`meyes_id`, production's); another
 * database (dev, a restored copy) holds the same datasets under other ids. So
 * each row is matched by that id, else by its SpatialData-DB uid
 * (`sddbUid`), else by its BIL code (`bilCode`) — the keys every copy shares.
 * Rows matched by none are not in this database. Kept per index for a few
 * minutes: rows are added often, but an existing row's keys do not change.
 */
export interface CatalogJoin {
  /** This database's id for an index row's meyes_id, if it holds the row. */
  toCatalog(meyesId: string): string | undefined;
  /** This database's ids that are index rows (the rest pass through). */
  covered: Set<string>;
}

interface JoinKey {
  meyes_id: string;
  uid?: string | null;
  bil_code?: string | null;
}

interface CatalogKey {
  id: string;
  sddbUid: string | null;
  bilCode: string | null;
}

/** Pure: the join, from the index's keys and the database's. */
export function joinCatalog(
  index: JoinKey[],
  catalog: CatalogKey[],
): CatalogJoin {
  const byId = new Set(catalog.map((c) => c.id));
  const bySddb = new Map<string, string>();
  const byBil = new Map<string, string>();

  for (const c of catalog) {
    if (c.sddbUid) bySddb.set(c.sddbUid, c.id);
    if (c.bilCode) byBil.set(c.bilCode.toLowerCase(), c.id);
  }
  const map = new Map<string, string>();

  for (const r of index) {
    const id = byId.has(r.meyes_id)
      ? r.meyes_id
      : ((r.uid && bySddb.get(r.uid)) ??
        (r.bil_code && byBil.get(r.bil_code.toLowerCase())) ??
        undefined);

    if (id) map.set(r.meyes_id, id);
  }

  return {
    toCatalog: (meyesId) => map.get(meyesId),
    covered: new Set(map.values()),
  };
}

const JOIN_TTL_MS = 5 * 60_000;
const joins = new WeakMap<
  LibraryIndex,
  { at: number; join: Promise<CatalogJoin> }
>();

export function catalogJoin(index: LibraryIndex): Promise<CatalogJoin> {
  const hit = joins.get(index);

  if (hit && Date.now() - hit.at < JOIN_TTL_MS) return hit.join;
  const join = prisma.catalogDataset
    .findMany({ select: { id: true, sddbUid: true, bilCode: true } })
    .then((catalog) =>
      joinCatalog(
        index.rows.map((r) => ({
          meyes_id: String(r.meyes_id),
          uid: r.uid as string | null,
          bil_code: r.meyes_bil_code as string | null,
        })),
        catalog,
      ),
    );

  joins.set(index, { at: Date.now(), join });
  join.catch(() => joins.delete(index));

  return join;
}

/** Index ids → this database's ids (rows it does not hold dropped). */
export function toCatalogIds(
  join: CatalogJoin,
  ids: Iterable<string>,
): Set<string> {
  const out = new Set<string>();

  for (const id of ids) {
    const c = join.toCatalog(id);

    if (c) out.add(c);
  }

  return out;
}

/** The sidebar's filters through the index's own rules, without the rows of
 * a source the site hides for now (visibility.ts HIDDEN_SOURCES), so its
 * counts and suggestions agree with what Explore lists. */
export function sidebarMatch(index: LibraryIndex) {
  return async (f: SidebarFilters) => {
    const m = await matchIds(index, toLibraryFilters(f) as Filters);

    if (HIDDEN_SOURCES.length === 0) return m;
    const ids = new Set<string>();

    for (const id of m.ids)
      if (!sourceHidden(index.byMeyesId.get(id)?.meyes_source as string))
        ids.add(id);

    return { ...m, ids };
  };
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
    hasSidebar(f) || HIDDEN_SOURCES.length ? sidebarMatch(index)(f) : null,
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
  const [m, own, join] = await Promise.all([
    sidebarMatch(index)(f),
    indexOnly(f) ? null : sidebarPostgres(f),
    catalogJoin(index),
  ]);
  const ids = toCatalogIds(join, m.ids);

  for (const id of own ?? []) if (!join.covered.has(id)) ids.add(id);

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
  const join = await catalogJoin(index);
  const idsOfRows = (rows: Iterable<number>) =>
    toCatalogIds(
      join,
      [...rows].map((row) => String(index.rows[row].meyes_id)),
    );

  return {
    has: (id) => join.covered.has(id),
    async match(field, value) {
      const m = await matchIds(index, { [field]: [value] } as Filters);

      return { ...m, ids: toCatalogIds(join, m.ids) };
    },
    async prefix(p) {
      const r = await index.measuredPrefix(p, { limit: PREFIX_LIMIT });

      return {
        bySymbol: new Map(r.symbols.map((s) => [s.symbol, idsOfRows(s.rows)])),
        truncated: r.truncated,
      };
    },
    exact: async (symbol) =>
      toCatalogIds(
        join,
        (
          await matchIds(index, {
            genes: [{ gene: symbol, min_fraction: 0 }],
          } as Filters)
        ).ids,
      ),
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

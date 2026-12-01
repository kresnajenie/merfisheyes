import type { IndexSide, PostgresSide } from "@/lib/explore/index-filter";

import { prisma } from "@/lib/prisma";
import { findGeneMatchIds } from "@/lib/explore/query";
import {
  type LibraryIndex,
  libraryIndex,
} from "@/packages/merfisheyes-mcp/src/library/data.ts";
import {
  type Filters,
  UnknownValue,
  search,
} from "@/packages/merfisheyes-mcp/src/library/search.ts";

/**
 * The two sides lib/explore/index-filter.ts combines, bound to the real
 * things: the published index through the MCP package's reader (one reader
 * for agents and people, MCP.md D23), and today's Postgres rules.
 */

/**
 * STAND-IN for the package's `matchIds(index, filters)` (agreed with the MCP
 * session: `src/library/search.ts`, a thin wrapper over `search()`), until it
 * lands on develop. Same signature; replace the body with the import then.
 */
async function matchIds(
  index: LibraryIndex,
  filters: Filters,
): Promise<{ ids: Set<string>; notes: string[]; unknown?: string }> {
  try {
    const r = await search(index, { ...filters, collapse_rereleases: false });

    return {
      ids: new Set(r.rows.map((x) => String(x.meyes_id))),
      notes: r.notes,
    };
  } catch (e) {
    if (e instanceof UnknownValue)
      return { ids: new Set(), notes: [], unknown: e.message };
    throw e;
  }
}

type Prefixable = LibraryIndex & {
  /** The package's `measuredPrefix` once it lands (MCP session, step 6 item 1). */
  measuredPrefix?: (
    prefix: string,
    opts?: { limit?: number },
  ) => Promise<{
    symbols: { symbol: string; rows: Set<number> }[];
    truncated: boolean;
  }>;
};

/** The published index, as index-filter.ts asks it. */
export async function indexSide(signal?: AbortSignal): Promise<IndexSide> {
  const index = (await libraryIndex(undefined, signal)) as Prefixable;
  const idOfRow = (row: number) => String(index.rows[row].meyes_id);

  return {
    has: (id) => index.byMeyesId.has(id),
    match: (field, value) => matchIds(index, { [field]: [value] } as Filters),
    async prefix(p) {
      if (!index.measuredPrefix) return null; // not in the package yet: Postgres answers
      const r = await index.measuredPrefix(p, { limit: 50 });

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

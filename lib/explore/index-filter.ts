/**
 * Explore's filters answered through the published query index
 * (docs/plans/METADATA.md step 6, decision M16). Pure: the index and Postgres
 * are passed in, so the rules are tested without either.
 *
 * Each active filter gives a set of CatalogDataset ids; the result is their
 * intersection. For one filter:
 *
 *  - the rows the index matched (species / tissue / platform through the
 *    index's own matchers — a tissue includes everything below it; genes by
 *    prefix of a symbol, chips by exact symbol, both "measured"),
 *  - plus the rows the index's build does not hold yet, matched by their
 *    Postgres columns with today's rule (M16 option a: stale until the next
 *    build, never missing),
 *  - or, for a value the index has no term for ("Skin", "MERFISH+"), today's
 *    Postgres rule over every row.
 *
 * Free text, dataset type, visibility, order, paging and cards stay in
 * lib/explore/search.ts.
 */

export type FacetColumn = "species" | "tissue" | "platform";

/** The index field each Explore dropdown filters on. */
export const INDEX_FIELD = {
  species: "organism",
  tissue: "tissue",
  platform: "technology",
} as const satisfies Record<FacetColumn, string>;

/** What the published index answers. */
export interface IndexSide {
  /** Is this CatalogDataset id one of the index's rows (its build)? */
  has(id: string): boolean;
  /** Rows matching one value of one field; `unknown` when the index has no
   * term for it. */
  match(
    field: (typeof INDEX_FIELD)[FacetColumn],
    value: string,
  ): Promise<{ ids: Set<string>; unknown?: string }>;
  /** Datasets measuring a gene whose symbol starts with `prefix`, per symbol;
   * null when the index cannot answer prefixes (then Postgres does). */
  prefix(
    prefix: string,
  ): Promise<{ bySymbol: Map<string, Set<string>>; truncated: boolean } | null>;
  /** Datasets measuring exactly this symbol (case-insensitive). */
  exact(symbol: string): Promise<Set<string>>;
}

/** Today's Postgres rules, for rows the index does not answer. */
export interface PostgresSide {
  /** Case-insensitive equality on a dropdown column. */
  equals(column: FacetColumn, value: string): Promise<Set<string>>;
  /** A gene symbol starts with the token, case-insensitive. */
  genePrefix(token: string): Promise<Set<string>>;
  /** A gene symbol equals the chip, case-insensitive. */
  geneExact(symbol: string): Promise<Set<string>>;
}

export interface IndexQuery {
  species?: string;
  tissue?: string;
  platform?: string;
  /** Typed gene tokens: each is a prefix, all must match. */
  genes?: string[];
  /** Gene chips: each an exact symbol, all must match. */
  genesExact?: string[];
}

export interface IndexFilterResult {
  /** CatalogDataset ids passing every filter (visibility not yet applied). */
  ids: Set<string>;
  /** For rows the index answered: the gene symbols that matched, for the
   * card's chips. Rows absent here get their chips from Postgres. */
  matchedGenes: Map<string, string[]>;
  /** What a person may want to know (a prefix cut short, a value the index
   * did not know). */
  notes: string[];
}

/** Gene prefixes shorter than this are not looked up (the index refuses
 * them too); Explore's input sends them, so they are left to Postgres. */
export const MIN_PREFIX = 2;

export function hasIndexFilters(q: IndexQuery): boolean {
  return Boolean(
    q.species ||
      q.tissue ||
      q.platform ||
      q.genes?.length ||
      q.genesExact?.length,
  );
}

function union(a: Set<string>, b: Iterable<string>): Set<string> {
  const out = new Set(a);

  for (const x of b) out.add(x);

  return out;
}

/** Postgres's ids the index does not hold: the pass-through rows. */
function notIndexed(idx: IndexSide, ids: Set<string>): string[] {
  return [...ids].filter((id) => !idx.has(id));
}

/**
 * The ids passing Explore's species / tissue / platform / gene filters, or
 * null when none is set (nothing for the index to do).
 */
export async function filterThroughIndex(
  q: IndexQuery,
  idx: IndexSide,
  pg: PostgresSide,
): Promise<IndexFilterResult | null> {
  if (!hasIndexFilters(q)) return null;

  const notes: string[] = [];
  const matched = new Map<string, Set<string>>();
  const note = (id: string, symbol: string) => {
    const s = matched.get(id) ?? new Set<string>();

    s.add(symbol);
    matched.set(id, s);
  };

  const sets: Promise<Set<string>>[] = [];

  for (const column of ["species", "tissue", "platform"] as const) {
    const value = q[column]?.trim();

    if (!value) continue;
    sets.push(
      (async () => {
        const [m, own] = await Promise.all([
          idx.match(INDEX_FIELD[column], value),
          pg.equals(column, value),
        ]);

        if (m.unknown) {
          notes.push(
            `${column} "${value}": not an index term; matched as written.`,
          );

          return own;
        }

        return union(m.ids, notIndexed(idx, own));
      })(),
    );
  }

  for (const raw of q.genes ?? []) {
    const token = raw.trim();

    if (!token) continue;
    sets.push(
      (async () => {
        const [p, own] = await Promise.all([
          token.length >= MIN_PREFIX
            ? idx.prefix(token)
            : Promise.resolve(null),
          pg.genePrefix(token),
        ]);

        if (!p) return own;
        if (p.truncated)
          notes.push(
            `"${token}" matches many genes; only the first are searched.`,
          );
        let ids = new Set<string>();

        for (const [symbol, rows] of p.bySymbol) {
          ids = union(ids, rows);
          for (const id of rows) note(id, symbol);
        }

        return union(ids, notIndexed(idx, own));
      })(),
    );
  }

  for (const raw of q.genesExact ?? []) {
    const symbol = raw.trim();

    if (!symbol) continue;
    sets.push(
      (async () => {
        const [rows, own] = await Promise.all([
          idx.exact(symbol),
          pg.geneExact(symbol),
        ]);

        for (const id of rows) note(id, symbol);

        return union(rows, notIndexed(idx, own));
      })(),
    );
  }

  const all = await Promise.all(sets);
  let ids = all[0] ?? new Set<string>();

  for (const s of all.slice(1)) ids = new Set([...ids].filter((x) => s.has(x)));

  const matchedGenes = new Map<string, string[]>();

  for (const id of ids) {
    const s = matched.get(id);

    if (s && idx.has(id)) matchedGenes.set(id, [...s].sort().slice(0, 12));
  }

  return { ids, matchedGenes, notes };
}

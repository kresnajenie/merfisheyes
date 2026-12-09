import { readFile } from "node:fs/promises";

import {
  asyncBufferFromUrl,
  cachedAsyncBuffer,
  parquetMetadata,
  parquetMetadataAsync,
  parquetReadObjects,
  type AsyncBuffer,
  type FileMetaData,
} from "hyparquet";
import { compressors } from "hyparquet-compressors";

import { INDEX_URL } from "../config.ts";

/**
 * The published query index (MCP.md pillar B; `docs/specs/metadata.md` §7 on
 * `feature/metadata`): `catalog.parquet` — one row per live dataset, SDDB's
 * schema-3 columns then the `meyes_*` ones — with `ontology_rollup.json`,
 * `technology.json` and `release_info.json` beside it, and the gene files
 * (`gene_lookup.parquet`, `gene_expression.parquet`) read by byte range.
 *
 * One reader for both servers (D23): the package on a person's computer and
 * the site's `/mcp` load the same files the same way. Only the columns a
 * search reads are decoded (all 131 cost ~230 MB of objects); the files are
 * fetched again only when `release_info.json` names a new build (release
 * and `built_at`: a release can be rebuilt the same day).
 */

/** The catalog columns search reads, filters on or returns. */
export const CATALOG_COLUMNS = [
  "uid",
  "canonical_key",
  "study_id",
  "collection_name",
  "organism",
  "organism_id",
  "tissue",
  "tissue_id",
  "tissue_system",
  "tissue_system_id",
  "tissue_organ",
  "tissue_organ_id",
  "disease",
  "disease_id",
  "disease_class",
  "disease_group",
  "development_stage",
  "technology",
  "vendor",
  "assay",
  "panel_size",
  "validation_status",
  "tier",
  "license",
  "n_obs",
  "n_features",
  "n_transcripts",
  "published_at",
  "publication_date",
  "title",
  "sample_title",
  "sample_id",
  "donor_id",
  "doi",
  "pmid",
  "modality",
  "hne_image",
  "if_image",
  "obs_unit",
  "timepoint",
  "timepoint_kind",
  "timepoint_days",
  "treatment",
  "genotype",
  "condition",
  "same_section_group",
  "same_section_relation",
  "same_section_release",
  "meyes_id",
  "meyes_source",
  "meyes_kind",
  "meyes_page_url",
  "meyes_viewer_url",
  "meyes_description",
  "meyes_sex",
  "meyes_n_sections",
  "meyes_dims",
  "meyes_format",
  "meyes_metadata_from",
  "meyes_bil_code",
  "meyes_investigator",
  "meyes_institution",
  "meyes_cell_type_levels",
] as const;

type Column = (typeof CATALOG_COLUMNS)[number];

/** One catalog row: strings, numbers (Int64 converted), string lists, or
 * null. */
export type Row = { [K in Column]: string | number | string[] | null } & {
  /** Position in `catalog.parquet` — the bit a gene bitset sets. */
  row: number;
};

export interface RollupTerm {
  ancestors_present: string[];
  name: string;
}

export interface Technology {
  id: string;
  label: string;
  vendor_id?: string;
  legacy_assay?: string[];
}

export interface GeneStat {
  symbol: string;
  feature_id: string;
  total_counts: number | null;
  fraction_obs_detected: number | null;
  meyes_id: string;
}

export interface LibraryIndex {
  /** `release_info.json` `release`, e.g. "meyes-index-2026-11-18". */
  release: string;
  builtAt: string | null;
  source: string;
  rows: Row[];
  byMeyesId: Map<string, Row>;
  rollup: Record<string, RollupTerm>;
  technologies: Technology[];
  /** A gene's counts and fraction of cells detecting it, per dataset that
   * records them (ours and SpatialData-DB's): one range read of
   * `gene_expression.parquet`. */
  expression(symbol: string): Promise<GeneStat[]>;
  /** The datasets that measure a gene, over every live row: one range read
   * of `gene_lookup.parquet`. */
  measured(symbol: string): Promise<Measured>;
  /** The genes whose symbol starts with `prefix` (case ignored; at least
   * PREFIX_MIN characters), each with the datasets measuring it — for a
   * search box that suggests as one types. At most `limit` symbols (default
   * PREFIX_LIMIT), alphabetical; `truncated` says more matched. Only the
   * row groups of `gene_lookup.parquet` whose range covers the prefix are
   * read. */
  measuredPrefix(prefix: string, opts?: { limit?: number }): Promise<MeasuredPrefix>;
}

/** Shortest prefix measuredPrefix looks up: one letter matches a large part
 * of every panel. */
export const PREFIX_MIN = 2;
export const PREFIX_LIMIT = 50;

export interface MeasuredPrefix {
  /** One per symbol (lower case, as the index keys them), its catalog row
   * positions (`Row.row`) the union over its entities. */
  symbols: { symbol: string; rows: Set<number> }[];
  truncated: boolean;
}

export interface Measured {
  /** The gene entities whose symbols include it (one per organism and
   * annotation: ENSMUSG…, ENSG…, a bare symbol). */
  entities: { entity_id: string; feature_id: string; n_datasets: number }[];
  /** Catalog row positions (`Row.row`). */
  rows: Set<number>;
}

/** A file of the index: over HTTP, or from a folder (tests, a local
 * build). */
async function fetchFile(
  base: string,
  name: string,
  signal?: AbortSignal,
): Promise<ArrayBuffer> {
  if (!/^https?:\/\//.test(base)) {
    const b = await readFile(`${base.replace(/^file:\/\//, "")}/${name}`);

    return b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength);
  }
  const res = await fetch(`${base}/${name}`, { signal, cache: "no-store" });

  if (!res.ok)
    throw new Error(
      `The library index could not be read (${name}: HTTP ${res.status}). Try again later.`,
    );

  return res.arrayBuffer();
}

async function fetchJson<T>(
  base: string,
  name: string,
  signal?: AbortSignal,
): Promise<T> {
  return JSON.parse(
    new TextDecoder().decode(await fetchFile(base, name, signal)),
  ) as T;
}

/** BigInt (parquet Int64) → number; numpy object lists stay arrays. */
function plain(v: unknown): string | number | string[] | null {
  if (v === undefined || v === null) return null;
  if (typeof v === "bigint") return Number(v);
  if (Array.isArray(v)) return v.map(String);
  if (typeof v === "number" && Number.isNaN(v)) return null;

  return v as string | number;
}

async function readParquet(
  buf: ArrayBuffer,
  columns: readonly string[],
): Promise<Record<string, unknown>[]> {
  // an index built before a column existed still loads: the column reads as null
  const have = new Set(parquetMetadata(buf).schema.map((s) => s.name));

  return (await parquetReadObjects({
    file: buf,
    columns: columns.filter((c) => have.has(c)),
    compressors,
  })) as Record<string, unknown>[];
}

async function loadIndex(
  base: string,
  release: { release: string; built_at?: string },
  signal?: AbortSignal,
): Promise<LibraryIndex> {
  const [catalog, rollup, tech] = await Promise.all([
    fetchFile(base, "catalog.parquet", signal),
    fetchJson<Record<string, RollupTerm>>(base, "ontology_rollup.json", signal),
    fetchJson<{ technologies: Technology[] }>(base, "technology.json", signal),
  ]);
  const raw = await readParquet(catalog, CATALOG_COLUMNS);
  const rows = raw.map((r, i) => {
    const out = { row: i } as Row;

    for (const c of CATALOG_COLUMNS) out[c] = plain(r[c]);

    return out;
  });
  let lookup: Promise<Ranged> | null = null;
  let expressionFile: Promise<Ranged> | null = null;
  const measuredCache = new Map<string, Promise<Measured>>();
  const expressionCache = new Map<string, Promise<GeneStat[]>>();

  const openLookup = async () => {
    // The bitsets are over catalog.parquet's row order, which changes with
    // every build: refuse them unless both files are from the same one.
    const meta = await fetchJson<{ meyes_ids: string[] }>(
      base,
      "gene_search_meta.json",
    );

    if (
      meta.meyes_ids.length !== rows.length ||
      meta.meyes_ids.some((id, i) => id !== rows[i].meyes_id)
    )
      throw new IndexChanged();

    return openRanged(base, "gene_lookup.parquet");
  };

  const index: LibraryIndex = {
    release: release.release,
    builtAt: release.built_at ?? null,
    source: base,
    rows,
    byMeyesId: new Map(rows.map((r) => [String(r.meyes_id), r])),
    rollup,
    technologies: tech.technologies ?? [],
    measured(symbol: string) {
      return memo(measuredCache, symbol, async (q) => {
        lookup ??= openLookup();
        lookup.catch(() => (lookup = null));
        const out: Measured = { entities: [], rows: new Set() };
        const recs = (await readGroupsFor(await lookup, "symbol", q)) as {
          symbol: string;
          entity_id: string;
          feature_id: string;
          n_datasets: number;
          bitset: Uint8Array;
        }[];

        for (const r of recs) {
          out.entities.push({
            entity_id: r.entity_id,
            feature_id: r.feature_id,
            n_datasets: Number(r.n_datasets),
          });
          r.bitset.forEach((byte, i) => {
            for (let b = 0; byte && b < 8; b++, byte >>= 1)
              if (byte & 1) out.rows.add(i * 8 + b);
          });
        }

        return out;
      }).catch((e) => fail(index, e));
    },
    async measuredPrefix(prefix: string, opts: { limit?: number } = {}) {
      const p = prefix.toLowerCase().trim();
      const limit = opts.limit ?? PREFIX_LIMIT;

      if (p.length < PREFIX_MIN) return { symbols: [], truncated: false };
      try {
        lookup ??= openLookup();
        lookup.catch(() => (lookup = null));
        const recs = (await readGroupsWhere(
          await lookup,
          "symbol",
          p,
          `${p}\uffff`,
          (v) => typeof v === "string" && v.startsWith(p),
          ["symbol", "bitset"],
        )) as { symbol: string; bitset: Uint8Array }[];
        const by = new Map<string, Set<number>>();

        for (const r of recs) {
          const rows = by.get(r.symbol) ?? new Set<number>();

          r.bitset.forEach((byte, i) => {
            for (let b = 0; byte && b < 8; b++, byte >>= 1)
              if (byte & 1) rows.add(i * 8 + b);
          });
          by.set(r.symbol, rows);
        }
        const names = [...by.keys()].sort();

        return {
          symbols: names.slice(0, limit).map((symbol) => ({ symbol, rows: by.get(symbol)! })),
          truncated: names.length > limit,
        };
      } catch (e) {
        return fail(index, e);
      }
    },
    expression(symbol: string) {
      return memo(expressionCache, symbol, async (q) => {
        expressionFile ??= openRanged(base, "gene_expression.parquet");
        expressionFile.catch(() => (expressionFile = null));
        const recs = await readGroupsFor(
          await expressionFile,
          "symbol_key",
          q,
          [
            "symbol_key",
            "symbol",
            "feature_id",
            "total_counts",
            "fraction_obs_detected",
            "meyes_id",
          ],
        );

        return recs.map((r) => ({
          symbol: String(r.symbol),
          feature_id: String(r.feature_id),
          total_counts: plain(r.total_counts) as number | null,
          fraction_obs_detected: plain(r.fraction_obs_detected) as
            | number
            | null,
          meyes_id: String(r.meyes_id),
        }));
      }).catch((e) => fail(index, e));
    },
  };

  return index;
}

/** A parquet file read by byte range (over HTTP), or whole (a folder). */
interface Ranged {
  file: AsyncBuffer;
  metadata: FileMetaData;
}

async function openRanged(base: string, name: string): Promise<Ranged> {
  const file = /^https?:\/\//.test(base)
    ? cachedAsyncBuffer(await asyncBufferFromUrl({ url: `${base}/${name}` }))
    : await fetchFile(base, name);

  return { file, metadata: await parquetMetadataAsync(file) };
}

/**
 * The rows whose sorted string `column` equals `q`, from the row groups
 * whose min/max hold it — usually one group, a few hundred KB to ~2 MB
 * read. Strings stay strings and binary columns stay bytes
 * (`utf8: false`).
 */
async function readGroupsFor(
  ranged: Ranged,
  column: string,
  q: string,
  columns?: string[],
): Promise<Record<string, unknown>[]> {
  return readGroupsWhere(ranged, column, q, q, (v) => v === q, columns);
}

/** The rows whose `column` passes `keep`, reading only the row groups whose
 * min/max statistics overlap [from, to] (a file sorted by that column). */
async function readGroupsWhere(
  { file, metadata }: Ranged,
  column: string,
  from: string,
  to: string,
  keep: (v: unknown) => boolean,
  columns?: string[],
): Promise<Record<string, unknown>[]> {
  const out: Record<string, unknown>[] = [];
  let start = 0;

  for (const g of metadata.row_groups) {
    const n = Number(g.num_rows);
    const st = g.columns.find(
      (c) => c.meta_data?.path_in_schema?.[0] === column,
    )?.meta_data?.statistics;
    const lo = st?.min_value as string | undefined;
    const hi = st?.max_value as string | undefined;

    if (lo === undefined || hi === undefined || (lo <= to && from <= hi))
      // A group is up to 131,072 rows: appended one by one, never spread
      // as arguments (the call stack would overflow).
      for (const r of (await parquetReadObjects({
        file,
        metadata,
        compressors,
        utf8: false,
        columns,
        rowStart: start,
        rowEnd: start + n,
      })) as Record<string, unknown>[])
        if (keep(r[column])) out.push(r);
    start += n;
  }

  return out;
}

/** One promise per lower-case gene; a failure is not remembered. */
function memo<T>(
  cache: Map<string, Promise<T>>,
  symbol: string,
  run: (q: string) => Promise<T>,
): Promise<T> {
  const q = symbol.toLowerCase().trim();
  let p = cache.get(q);

  if (p) return p;
  p = run(q);
  p.catch(() => cache.delete(q));
  if (cache.size > 500) cache.clear();
  cache.set(q, p);

  return p;
}

/** The files of the index changed under a reader (a rebuild is being
 * published). */
class IndexChanged extends Error {
  constructor() {
    super(
      "The library index is being updated; its files are from different builds right now. Try again in a minute.",
    );
  }
}

/**
 * A gene file failed to read: its build may differ from the catalog's (a
 * rebuild was published since the catalog was loaded, and byte ranges then
 * point into a different file). Forget this index, so the next call loads
 * one build whole.
 */
function fail(index: LibraryIndex, e: unknown): never {
  if (cached?.index === index) cached = null;
  if (e instanceof IndexChanged) throw e;
  throw new Error(
    `The library index could not be read (${e instanceof Error ? e.message : String(e)}). It may be being updated: try again in a minute.`,
  );
}

/** How often a long-running server asks whether a new release is out. */
const RECHECK_MS = 10 * 60 * 1000;

let cached: { base: string; index: LibraryIndex; checkedAt: number } | null =
  null;
let loading: Promise<LibraryIndex> | null = null;

/**
 * The index, loaded once per build and shared by every tool call. A failed
 * recheck keeps the copy in hand; a failed first load throws; a gene file
 * that no longer matches drops it (`fail`).
 */
export function libraryIndex(
  base: string = INDEX_URL,
  signal?: AbortSignal,
): Promise<LibraryIndex> {
  const now = Date.now();

  if (cached && cached.base === base && now - cached.checkedAt < RECHECK_MS)
    return Promise.resolve(cached.index);
  loading ??= (async () => {
    try {
      const info = await fetchJson<{ release: string; built_at?: string }>(
        base,
        "release_info.json",
        signal,
      ).catch((e) => {
        if (cached?.base === base) return null;
        throw e;
      });

      if (!info) {
        cached!.checkedAt = now;

        return cached!.index;
      }
      if (
        cached?.base === base &&
        cached.index.release === info.release &&
        cached.index.builtAt === (info.built_at ?? null)
      ) {
        cached.checkedAt = now;

        return cached.index;
      }
      const index = await loadIndex(base, info, signal);

      cached = { base, index, checkedAt: now };

      return index;
    } finally {
      loading = null;
    }
  })();

  return loading;
}

/** For tests: forget the loaded index. */
export function resetLibraryIndex() {
  cached = null;
  loading = null;
}

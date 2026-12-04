/**
 * The Explore sidebar's filters (docs/plans/METADATA.md steps 6 and 8): what
 * the published index answers beyond today's three dropdowns, as URL query
 * parameters — the same names on /api/explore, /api/explore/facets,
 * /api/explore/genes and the agent API's catalog search.
 *
 *   organism=mouse&organism=human     any of these (repeat the parameter:
 *   within_tissue=brain               some names hold commas); a tissue
 *   technology=vizgen_merscope        includes everything inside it (not
 *                                     `tissue`, today's dropdown, nor
 *                                     `in_tissue`, a producer's column)
 *   disease=Alzheimer disease
 *   sex=male | female
 *   age_min_days=56&age_max_days=365
 *   with_gene=Gad2     the dataset measures Gad2 (not `gene`: the page
 *                      keeps today's typed gene text there)
 *   with_gene=Gad2:5   Gad2 detected in at least 5 % of its cells
 *   metadata_from=store | sddb | explore
 *
 * Values are spelled as the index spells them (the facets endpoint lists
 * them); a value it has no term for matches nothing and says so.
 */

export interface GeneCondition {
  gene: string;
  /** Fraction of cells detecting it, 0–1; 0 means "measured". */
  minFraction: number;
}

export interface SidebarFilters {
  organism?: string[];
  tissue?: string[];
  technology?: string[];
  disease?: string[];
  sex?: "male" | "female";
  ageMinDays?: number;
  ageMaxDays?: number;
  genes?: GeneCondition[];
  metadataFrom?: string[];
}

/** The list facets, by URL parameter. */
export const LIST_PARAMS = {
  organism: "organism",
  tissue: "within_tissue",
  technology: "technology",
  disease: "disease",
  metadataFrom: "metadata_from",
} as const;

const MAX_VALUES = 20;

function list(params: URLSearchParams, name: string): string[] | undefined {
  const vals = params
    .getAll(name)
    .map((v) => v.trim())
    .filter(Boolean)
    .slice(0, MAX_VALUES);

  return vals.length ? [...new Set(vals)] : undefined;
}

function days(raw: string | null): number | undefined {
  if (raw === null || raw.trim() === "") return undefined;
  const n = Number(raw);

  return Number.isFinite(n) && n >= 0 ? n : undefined;
}

/** "Gad2" → measured; "Gad2:5" → in ≥ 5 % of cells (percent, 0–100). */
export function parseGene(raw: string): GeneCondition | null {
  const [sym, pct] = raw.split(":");
  const gene = sym?.trim();

  if (!gene) return null;
  if (pct === undefined || pct.trim() === "") return { gene, minFraction: 0 };
  const p = Number(pct);

  if (!Number.isFinite(p) || p < 0 || p > 100) return null;

  return { gene, minFraction: p / 100 };
}

export function formatGene(g: GeneCondition): string {
  return g.minFraction > 0
    ? `${g.gene}:${+(g.minFraction * 100).toFixed(2)}`
    : g.gene;
}

export function parseSidebar(params: URLSearchParams): SidebarFilters {
  const f: SidebarFilters = {};

  for (const [key, name] of Object.entries(LIST_PARAMS) as [
    keyof typeof LIST_PARAMS,
    string,
  ][]) {
    const v = list(params, name);

    if (v) f[key] = v;
  }
  const sex = params.get("sex")?.trim().toLowerCase();

  if (sex === "male" || sex === "female") f.sex = sex;
  const lo = days(params.get("age_min_days"));
  const hi = days(params.get("age_max_days"));

  if (lo !== undefined) f.ageMinDays = lo;
  if (hi !== undefined) f.ageMaxDays = hi;
  const genes = (list(params, "with_gene") ?? [])
    .map(parseGene)
    .filter((g): g is GeneCondition => g !== null);

  if (genes.length) f.genes = genes;

  return f;
}

/** The inverse of parseSidebar, for links and the client. */
export function sidebarParams(f: SidebarFilters): URLSearchParams {
  const p = new URLSearchParams();

  for (const [key, name] of Object.entries(LIST_PARAMS) as [
    keyof typeof LIST_PARAMS,
    string,
  ][])
    for (const v of f[key] ?? []) p.append(name, v);
  if (f.sex) p.set("sex", f.sex);
  if (f.ageMinDays !== undefined) p.set("age_min_days", String(f.ageMinDays));
  if (f.ageMaxDays !== undefined) p.set("age_max_days", String(f.ageMaxDays));
  for (const g of f.genes ?? []) p.append("with_gene", formatGene(g));

  return p;
}

export function hasSidebar(f: SidebarFilters): boolean {
  return Boolean(
    f.organism?.length ||
      f.tissue?.length ||
      f.technology?.length ||
      f.disease?.length ||
      f.sex ||
      f.ageMinDays !== undefined ||
      f.ageMaxDays !== undefined ||
      f.genes?.length ||
      f.metadataFrom?.length,
  );
}

/**
 * A filter only the index can judge: Postgres has no disease, sex, age,
 * expression or provenance columns, so a dataset newer than the index's
 * build cannot be said to pass it and is left out (M16's pass-through holds
 * for organism, tissue, technology and measured genes only).
 */
export function indexOnly(f: SidebarFilters): boolean {
  return Boolean(
    f.disease?.length ||
      f.sex ||
      f.ageMinDays !== undefined ||
      f.ageMaxDays !== undefined ||
      f.metadataFrom?.length ||
      f.genes?.some((g) => g.minFraction > 0),
  );
}

/** The package reader's filter object (packages/merfisheyes-mcp
 * src/library/search.ts `Filters`), every row listed. */
export function toLibraryFilters(f: SidebarFilters) {
  return {
    organism: f.organism,
    tissue: f.tissue,
    technology: f.technology,
    disease: f.disease,
    sex: f.sex,
    age_days_min: f.ageMinDays,
    age_days_max: f.ageMaxDays,
    genes: f.genes?.map((g) => ({ gene: g.gene, min_fraction: g.minFraction })),
    metadata_from: f.metadataFrom,
    collapse_rereleases: false,
  };
}

/** The same filters without one facet: what that facet's counts are over. */
export function without(
  f: SidebarFilters,
  facet: keyof SidebarFilters | "age",
): SidebarFilters {
  const out = { ...f };

  if (facet === "age") {
    delete out.ageMinDays;
    delete out.ageMaxDays;
  } else delete out[facet];

  return out;
}

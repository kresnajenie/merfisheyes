import { type SidebarFilters, without } from "@/lib/explore/index-query";

/**
 * The Explore sidebar's counts (docs/plans/METADATA.md step 8): for each
 * facet, how many datasets in the index match every OTHER filter and have
 * each value — so a person sees what picking a value would leave, and can
 * pick several in one facet. Tissue comes as a tree, system → organ →
 * tissue, each node counting everything inside it. Pure: the index is
 * passed in.
 *
 * Counts cover the index's rows only (every public dataset as of its build;
 * Explore's text search and category tabs are not counted here).
 */

export interface FacetRow {
  organism?: unknown;
  tissue?: unknown;
  tissue_organ?: unknown;
  tissue_system?: unknown;
  technology?: unknown;
  disease?: unknown;
  meyes_sex?: unknown;
  meyes_metadata_from?: unknown;
  timepoint_kind?: unknown;
  timepoint_days?: unknown;
}

export interface FacetSource {
  release: string;
  /** An index row by CatalogDataset id. */
  row(id: string): FacetRow | undefined;
  /** A technology's display name, by its id. */
  technologyLabel(id: string): string | undefined;
  /** The ids matching the filters, through the index's own rules. */
  match(
    f: SidebarFilters,
  ): Promise<{ ids: Set<string>; notes: string[]; unknown?: string }>;
}

export interface FacetValue {
  value: string;
  label?: string;
  count: number;
}

export interface Facet {
  values: FacetValue[];
  /** Matching datasets that record no value for it. */
  unrecorded: number;
}

export interface TissueNode {
  name: string;
  count: number;
  children: TissueNode[];
}

export interface SidebarFacets {
  release: string;
  /** Datasets matching every filter. */
  total: number;
  notes: string[];
  /** A value the index has no term for, with the closest ones. */
  unknown?: string;
  organism: Facet;
  technology: Facet;
  disease: Facet;
  sex: Facet;
  metadataFrom: Facet;
  tissue: { tree: TissueNode[]; unrecorded: number };
  age: {
    recorded: number;
    unrecorded: number;
    minDays: number | null;
    maxDays: number | null;
  };
}

const text = (v: unknown): string | null =>
  typeof v === "string" && v.trim() !== "" ? v.trim() : null;

const num = (v: unknown): number | null => {
  const n = typeof v === "number" ? v : typeof v === "string" ? Number(v) : NaN;

  return Number.isFinite(n) ? n : null;
};

/** Datasets per value of one column, most first. */
function count(
  rows: FacetRow[],
  get: (r: FacetRow) => unknown,
  label?: (v: string) => string | undefined,
): Facet {
  const m = new Map<string, number>();
  let unrecorded = 0;

  for (const r of rows) {
    const v = text(get(r));

    if (v === null || v === "unknown") unrecorded++;
    else m.set(v, (m.get(v) ?? 0) + 1);
  }
  const values = [...m.entries()]
    .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]))
    .map(([value, n]) => {
      const l = label?.(value);

      return l && l !== value
        ? { value, label: l, count: n }
        : { value, count: n };
    });

  return { values, unrecorded };
}

type Building = { count: number; children: Map<string, Building> };

function sortTree(m: Map<string, Building>): TissueNode[] {
  return [...m.entries()]
    .map(([name, b]) => ({
      name,
      count: b.count,
      children: sortTree(b.children),
    }))
    .sort((a, b) => b.count - a.count || a.name.localeCompare(b.name));
}

/** system → organ → tissue; a tissue that is its organ adds no level. */
export function tissueTree(rows: FacetRow[]): {
  tree: TissueNode[];
  unrecorded: number;
} {
  const root = new Map<string, Building>();
  let unrecorded = 0;
  const step = (m: Map<string, Building>, name: string) => {
    let b = m.get(name);

    if (!b) m.set(name, (b = { count: 0, children: new Map() }));
    b.count++;

    return b.children;
  };

  for (const r of rows) {
    // "unknown" is the index's word for not recorded, not a tissue
    const known = (v: unknown) => {
      const x = text(v);

      return x === "unknown" ? null : x;
    };
    const t = known(r.tissue);
    const org = known(r.tissue_organ);
    const sys = known(r.tissue_system);

    if (!t && !org && !sys) {
      unrecorded++;
      continue;
    }
    let level = step(root, sys ?? "other tissues");

    if (org && org !== sys) level = step(level, org);
    if (t && t !== org && t !== sys) step(level, t);
  }

  return { tree: sortTree(root), unrecorded };
}

function ageSummary(rows: FacetRow[]) {
  let recorded = 0;
  let minDays: number | null = null;
  let maxDays: number | null = null;

  for (const r of rows) {
    const d = num(r.timepoint_days);

    if (text(r.timepoint_kind) !== "age" || d === null) continue;
    recorded++;
    minDays = minDays === null ? d : Math.min(minDays, d);
    maxDays = maxDays === null ? d : Math.max(maxDays, d);
  }

  return { recorded, unrecorded: rows.length - recorded, minDays, maxDays };
}

export async function sidebarFacets(
  src: FacetSource,
  f: SidebarFilters,
): Promise<SidebarFacets> {
  const rowsOf = (ids: Set<string>) =>
    [...ids].map((id) => src.row(id)).filter((r): r is FacetRow => !!r);

  const [all, org, tech, dis, sex, from, tis, age] = await Promise.all([
    src.match(f),
    src.match(without(f, "organism")),
    src.match(without(f, "technology")),
    src.match(without(f, "disease")),
    src.match(without(f, "sex")),
    src.match(without(f, "metadataFrom")),
    src.match(without(f, "tissue")),
    src.match(without(f, "age")),
  ]);

  return {
    release: src.release,
    total: all.ids.size,
    notes: all.notes,
    ...(all.unknown ? { unknown: all.unknown } : {}),
    organism: count(rowsOf(org.ids), (r) => r.organism),
    technology: count(
      rowsOf(tech.ids),
      (r) => r.technology,
      (v) => src.technologyLabel(v),
    ),
    disease: count(rowsOf(dis.ids), (r) => r.disease),
    sex: count(rowsOf(sex.ids), (r) => r.meyes_sex),
    metadataFrom: count(rowsOf(from.ids), (r) => r.meyes_metadata_from),
    tissue: tissueTree(rowsOf(tis.ids)),
    age: ageSummary(rowsOf(age.ids)),
  };
}

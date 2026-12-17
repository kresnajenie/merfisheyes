import { isUnrecorded, normName } from "@/lib/catalog/vocabulary";
import { type SidebarFilters, without } from "@/lib/explore/index-query";

/**
 * The Explore sidebar's counts (docs/plans/METADATA.md step 8): for each
 * facet, how many datasets in the index match every OTHER filter and have
 * each value — so a person sees what picking a value would leave, and can
 * pick several in one facet. Every facet lists every value the index holds,
 * in the order of the whole index (largest first), whatever is chosen:
 * picking in one facet changes the others' counts, never their options (a
 * value nothing matches counts 0). Tissue comes as a tree, system → organ →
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
  /** "RNA", "protein", … or several joined by "|" */
  modality?: unknown;
  hne_image?: unknown;
  if_image?: unknown;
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
  /** A dataset of several modalities counts under each. */
  modality: Facet;
  /** Datasets recording each image; `unrecorded`: neither fact recorded.
   * Empty until the index loads the image columns. */
  image: Facet;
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

  // case and spacing never split a value ("Breast cancer", "breast
  // cancer"): counted together under the spelling seen most
  const spelled = new Map<string, Map<string, number>>();

  for (const r of rows) {
    const v = text(get(r));

    if (v === null || isUnrecorded(v)) {
      unrecorded++;
      continue;
    }
    const k = normName(v);
    const s = spelled.get(k) ?? new Map<string, number>();

    s.set(v, (s.get(v) ?? 0) + 1);
    spelled.set(k, s);
  }
  for (const s of spelled.values()) {
    const shown = [...s.entries()].sort((a, b) => b[1] - a[1])[0][0];

    m.set(
      shown,
      [...s.values()].reduce((t, n) => t + n, 0),
    );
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

/** A facet whose value may list several, joined by "|". */
function countSplit(rows: FacetRow[], get: (r: FacetRow) => unknown): Facet {
  const m = new Map<string, number>();
  let unrecorded = 0;

  for (const r of rows) {
    const parts = (text(get(r)) ?? "")
      .split("|")
      .map((p) => p.trim())
      .filter((p) => p && p !== "unknown");

    if (parts.length === 0) unrecorded++;
    for (const p of new Set(parts)) m.set(p, (m.get(p) ?? 0) + 1);
  }

  return {
    values: [...m.entries()]
      .sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0]))
      .map(([value, count]) => ({ value, count })),
    unrecorded,
  };
}

const IMAGE_LABELS = { he: "H&E image", if: "Immunofluorescence image" };

const flag = (v: unknown): boolean | null =>
  v === true || v === "true" || v === "True"
    ? true
    : v === false || v === "false" || v === "False"
      ? false
      : null;

/** How many datasets record each image; none when the columns are absent. */
export function imageFacet(rows: FacetRow[]): Facet {
  let he = 0;
  let iff = 0;
  let unrecorded = 0;

  for (const r of rows) {
    const h = flag(r.hne_image);
    const i = flag(r.if_image);

    if (h === null && i === null) unrecorded++;
    if (h) he++;
    if (i) iff++;
  }
  const values = (
    [
      ["he", he],
      ["if", iff],
    ] as const
  )
    .filter(([, n]) => n > 0)
    .map(([value, count]) => ({ value, label: IMAGE_LABELS[value], count }));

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

/** `global`'s values in its order, each with its count in `now` (0 when
 * nothing matching has it): a facet's options stay put as filters change. */
export function keepValues(global: Facet, now: Facet): Facet {
  const n = new Map(now.values.map((v) => [v.value, v.count]));

  return {
    values: global.values.map((v) => ({ ...v, count: n.get(v.value) ?? 0 })),
    unrecorded: now.unrecorded,
  };
}

/** The same for the tissue tree, node by node. */
export function keepTree(
  global: TissueNode[],
  now: TissueNode[],
): TissueNode[] {
  const n = new Map(now.map((x) => [x.name, x]));

  return global.map((g) => {
    const m = n.get(g.name);

    return {
      name: g.name,
      count: m?.count ?? 0,
      children: keepTree(g.children, m?.children ?? []),
    };
  });
}

export async function sidebarFacets(
  src: FacetSource,
  f: SidebarFilters,
): Promise<SidebarFacets> {
  const rowsOf = (ids: Set<string>) =>
    [...ids].map((id) => src.row(id)).filter((r): r is FacetRow => !!r);

  const [whole, all, org, tech, dis, sex, from, tis, age, mod, img] =
    await Promise.all([
      src.match({}),
      src.match(f),
      src.match(without(f, "organism")),
      src.match(without(f, "technology")),
      src.match(without(f, "disease")),
      src.match(without(f, "sex")),
      src.match(without(f, "metadataFrom")),
      src.match(without(f, "tissue")),
      src.match(without(f, "age")),
      src.match(without(f, "modality")),
      src.match(without(f, "images")),
    ]);

  const g = rowsOf(whole.ids);
  const techLabel = (v: string) => src.technologyLabel(v);

  return {
    release: src.release,
    total: all.ids.size,
    notes: all.notes,
    ...(all.unknown ? { unknown: all.unknown } : {}),
    organism: keepValues(
      count(g, (r) => r.organism),
      count(rowsOf(org.ids), (r) => r.organism),
    ),
    technology: keepValues(
      count(g, (r) => r.technology, techLabel),
      count(rowsOf(tech.ids), (r) => r.technology, techLabel),
    ),
    disease: keepValues(
      count(g, (r) => r.disease),
      count(rowsOf(dis.ids), (r) => r.disease),
    ),
    sex: keepValues(
      count(g, (r) => r.meyes_sex),
      count(rowsOf(sex.ids), (r) => r.meyes_sex),
    ),
    metadataFrom: keepValues(
      count(g, (r) => r.meyes_metadata_from),
      count(rowsOf(from.ids), (r) => r.meyes_metadata_from),
    ),
    modality: keepValues(
      countSplit(g, (r) => r.modality),
      countSplit(rowsOf(mod.ids), (r) => r.modality),
    ),
    image: keepValues(imageFacet(g), imageFacet(rowsOf(img.ids))),
    tissue: (() => {
      const now = tissueTree(rowsOf(tis.ids));

      return {
        tree: keepTree(tissueTree(g).tree, now.tree),
        unrecorded: now.unrecorded,
      };
    })(),
    age: ageSummary(rowsOf(age.ids)),
  };
}

/**
 * What scripts/catalog-spellings.ts would change in the Explore catalog: each
 * row's species, tissue and platform written as the vocabulary's one label
 * (lib/catalog/vocabulary.ts), and the known typos in our own titles.
 * Pure, so the plan is tested without a database.
 */
import { groupValues, isUnrecorded } from "@/lib/catalog/vocabulary";
import { CONVENTIONS } from "@/lib/spatialdata/conventions";

export const SPELLING_FIELDS = ["species", "tissue", "platform"] as const;
export type SpellingField = (typeof SPELLING_FIELDS)[number];

export interface SpellingRow {
  id: string;
  title: string;
  source: string;
  species: string | null;
  tissue: string | null;
  platform: string | null;
}

export interface SpellingChange {
  id: string;
  title: string;
  field: SpellingField | "title";
  from: string;
  to: string | null;
}

export interface SpellingFlag {
  id: string;
  title: string;
  field: SpellingField;
  value: string;
  why: string;
}

/** A word with its case carried over from the word it replaces. */
function sameCase(model: string, word: string): string {
  if (model === model.toUpperCase()) return word.toUpperCase();
  if (model[0] === model[0].toUpperCase())
    return word[0].toUpperCase() + word.slice(1);

  return word;
}

/** A title with the known typos fixed, whole words only. */
export function fixTitle(
  title: string,
  typos: Record<string, string> = CONVENTIONS.catalog.titleTypos,
): string {
  let out = title;

  for (const [bad, good] of Object.entries(typos))
    out = out.replace(
      new RegExp(`\\b${bad.replace(/[.*+?^${}()|[\]\\]/g, "\\$&")}\\b`, "gi"),
      (m) => sameCase(m, good),
    );

  return out;
}

/** The changes that make the rows agree with the vocabulary, and the values
 * a person should look at (two values in one field). SpatialData-DB rows keep
 * their titles: the next sync writes them again from the catalog. */
export function planSpellingFixes(rows: SpellingRow[]): {
  changes: SpellingChange[];
  flags: SpellingFlag[];
} {
  const changes: SpellingChange[] = [];
  const flags: SpellingFlag[] = [];

  for (const field of SPELLING_FIELDS) {
    const label = new Map<string, string>();

    for (const g of groupValues(
      field,
      rows.map((r) => r[field] ?? ""),
    ))
      for (const v of g.values) label.set(v, g.label);

    for (const r of rows) {
      const v = r[field];

      if (!v) continue;
      if (isUnrecorded(v)) {
        changes.push({ id: r.id, title: r.title, field, from: v, to: null });
        continue;
      }
      const to = label.get(v) ?? v;

      if (to !== v)
        changes.push({ id: r.id, title: r.title, field, from: v, to });
      if (/[,;/]| and | & /.test(v) && field === "tissue")
        flags.push({
          id: r.id,
          title: r.title,
          field,
          value: v,
          why: "looks like more than one value in one field",
        });
    }
  }

  for (const r of rows) {
    if (r.source === "sddb") continue;
    const to = fixTitle(r.title);

    if (to !== r.title)
      changes.push({
        id: r.id,
        title: r.title,
        field: "title",
        from: r.title,
        to,
      });
  }

  return { changes, flags };
}

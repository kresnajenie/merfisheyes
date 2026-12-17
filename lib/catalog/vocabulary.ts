/**
 * One name per thing on Explore: the catalog's vocabulary
 * (docs/specs/conventions.json `catalog.vocabulary`) — each field's canonical
 * keys, with the label shown and the other spellings that mean the same.
 *
 * - Case, spaces, hyphens and underscores never split a value: "Spinal Cord"
 *   and "Spinal cord", "10x_xenium" and "10x Xenium" are one.
 * - A key, label or variant names its entry ("Mice" → mouse).
 * - A one-letter typo of one (two from ten letters on; nothing under six
 *   letters, where "Ileum" and "Ilium" are both tissues) names it too — but
 *   a spelling that only adds to the end of another ("C57BL/6J") or differs
 *   in a digit or symbol ("MERFISH+") is another thing, not a typo.
 * - Anything else stays itself, grouped only by case and spacing, shown in
 *   its capitalised spelling.
 *
 * `scripts/metadata/vocabulary.py` is the same rule for the index build;
 * tests/fixtures/vocabulary-cases.json holds both to it.
 */
import { CONVENTIONS } from "@/lib/spatialdata/conventions";

export type VocabField = string;

interface Entry {
  label: string;
  variants: string[];
}

const VOCAB: Record<string, Record<string, Entry>> = CONVENTIONS.catalog
  .vocabulary;

/** A spelling with case, spacing, hyphens and underscores taken out. */
export function normName(raw: string): string {
  return raw
    .normalize("NFKC")
    .toLowerCase()
    .replace(/[\s_\-–—]+/g, " ")
    .trim();
}

const UNRECORDED = new Set(CONVENTIONS.catalog.unrecorded.map(normName));

/** Whether a value records nothing ("Unknown", "not specified"). */
export function isUnrecorded(raw: string): boolean {
  return UNRECORDED.has(normName(raw));
}

/** Damerau–Levenshtein distance (adjacent transpositions count one). */
function distance(a: string, b: string, cap: number): number {
  if (Math.abs(a.length - b.length) > cap) return cap + 1;
  const d: number[][] = Array.from({ length: a.length + 1 }, (_, i) =>
    Array.from({ length: b.length + 1 }, (_, j) =>
      i === 0 ? j : j === 0 ? i : 0,
    ),
  );

  for (let i = 1; i <= a.length; i++)
    for (let j = 1; j <= b.length; j++) {
      const cost = a[i - 1] === b[j - 1] ? 0 : 1;

      d[i][j] = Math.min(
        d[i - 1][j] + 1,
        d[i][j - 1] + 1,
        d[i - 1][j - 1] + cost,
      );
      if (i > 1 && j > 1 && a[i - 1] === b[j - 2] && a[i - 2] === b[j - 1])
        d[i][j] = Math.min(d[i][j], d[i - 2][j - 2] + 1);
    }

  return d[a.length][b.length];
}

/** Whether two spellings may differ by a typo at all: not when one only
 * adds to the end of the other ("C57BL/6J" is a substrain of "C57BL/6"),
 * nor when their digits and symbols differ ("MERFISH+" is not "MERFISH"). */
function typoOf(a: string, b: string): boolean {
  if (a.startsWith(b) || b.startsWith(a)) return false;
  const marks = (x: string) => x.replace(/[\p{L} ]/gu, "");

  return marks(a) === marks(b);
}

/** The typos a spelling of this length may carry and still name an entry. */
export function allowedTypos(n: number): number {
  return n >= 10 ? 2 : n >= 6 ? 1 : 0;
}

const spellings = new Map<string, Map<string, string>>();

function spellingsOf(field: VocabField): Map<string, string> {
  let m = spellings.get(field);

  if (!m) {
    m = new Map();
    for (const [key, e] of Object.entries(VOCAB[field] ?? {}))
      for (const s of [key, e.label, ...e.variants]) m.set(normName(s), key);
    spellings.set(field, m);
  }

  return m;
}

/** The entry a spelling names, or null. */
export function canonical(
  field: VocabField,
  raw: string,
): { key: string; label: string } | null {
  const n = normName(raw);
  const m = spellingsOf(field);
  const exact = m.get(n);
  const entry = (key: string) => ({ key, label: VOCAB[field][key].label });

  if (exact) return entry(exact);
  const cap = allowedTypos(n.length);

  if (!cap) return null;
  let best: string | null = null;
  let bestD = cap + 1;
  let tie = false;

  for (const [s, key] of m) {
    if (!typoOf(n, s)) continue;
    const dd = distance(n, s, cap);

    if (dd < bestD) {
      best = key;
      bestD = dd;
      tie = false;
    } else if (dd === bestD && key !== best) tie = true;
  }

  return best && bestD <= cap && !tie ? entry(best) : null;
}

/** What groups a value: its entry's key, else its spelling without case or spacing. */
export function facetKey(field: VocabField, raw: string): string {
  return canonical(field, raw)?.key ?? `~${normName(raw)}`;
}

/** Whether two spellings are one value. */
export function sameValue(field: VocabField, a: string, b: string): boolean {
  return facetKey(field, a) === facetKey(field, b);
}

/** Of several spellings of one value, the one to show: capitalised first,
 * then the most frequent, then the first seen. */
function display(values: string[]): string {
  const count = new Map<string, number>();

  for (const v of values) count.set(v, (count.get(v) ?? 0) + 1);

  return [...count.entries()].sort(
    ([a, ca], [b, cb]) =>
      Number(/^\p{Lu}/u.test(b)) - Number(/^\p{Lu}/u.test(a)) || cb - ca,
  )[0][0];
}

/** Raw values as one facet: one label per value, with the spellings it
 * gathers, sorted by label. */
export function groupValues(
  field: VocabField,
  raws: string[],
): { label: string; values: string[] }[] {
  const groups = new Map<string, string[]>();

  for (const r of raws) {
    if (!r) continue;
    const k = facetKey(field, r);

    groups.set(k, [...(groups.get(k) ?? []), r]);
  }

  return [...groups.entries()]
    .map(([k, values]) => ({
      label: k.startsWith("~") ? display(values) : VOCAB[field][k].label,
      values: [...new Set(values)],
    }))
    .sort((a, b) => a.label.localeCompare(b.label));
}

/** The labels of a facet's raw values, one per value. */
export function facetLabels(field: VocabField, raws: string[]): string[] {
  return groupValues(field, raws).map((g) => g.label);
}

/** Of the raw values, the ones that are the chosen value (for a filter). */
export function spellingsMatching(
  field: VocabField,
  chosen: string,
  raws: string[],
): string[] {
  const k = facetKey(field, chosen);
  const out = new Set(raws.filter((r) => r && facetKey(field, r) === k));

  out.add(chosen);

  return [...out];
}

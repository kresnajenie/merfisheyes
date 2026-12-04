/**
 * A selection across several cluster columns at once: the values picked in
 * the open column and those kept in others ("microglia" and "hippocampus").
 * A cell is in it when it matches any of the columns ("any", the union) or
 * every one of them ("all", the intersection). A column with nothing picked
 * does not count either way.
 */
import type { StandardizedDataset } from "@/lib/StandardizedDataset";

import { getClusterValue } from "@/lib/StandardizedDataset";

export type SelectionCombine = "any" | "all";

/** [column, the values picked in it], the open column first. */
export type ColumnSelection = [string, ReadonlySet<string>];

/** The columns that take part: something picked, and their values loaded. */
function active(dataset: StandardizedDataset, selections: ColumnSelection[]) {
  return selections.flatMap(([column, values]) => {
    const cluster = dataset.clusters?.find((c) => c.column === column);

    return cluster && values.size > 0 ? [{ cluster, values }] : [];
  });
}

/**
 * 1 per cell in the selection, 0 outside it. Null when no column takes part
 * (nothing is picked: every cell is shown as itself).
 */
export function selectionMask(
  dataset: StandardizedDataset,
  selections: ColumnSelection[],
  combine: SelectionCombine,
): Uint8Array | null {
  const columns = active(dataset, selections);

  if (columns.length === 0) return null;
  const count = dataset.getPointCount();
  const mask = new Uint8Array(count);

  for (let i = 0; i < count; i++) {
    let hits = 0;

    for (const { cluster, values } of columns) {
      if (values.has(String(getClusterValue(cluster, i)))) hits++;
    }
    mask[i] = (combine === "all" ? hits === columns.length : hits > 0) ? 1 : 0;
  }

  return mask;
}

/**
 * The border of each cell, as RGBA bytes: the colour of its value in
 * `column` where that value is picked and the cell is in the selection,
 * transparent elsewhere. Null when the column has nothing to show.
 */
export function borderColors(
  dataset: StandardizedDataset,
  column: string,
  values: ReadonlySet<string>,
  mask: Uint8Array | null,
  fallbackPalette: Record<string, string> = {},
): Uint8Array | null {
  const cluster = dataset.clusters?.find((c) => c.column === column);

  if (!cluster || values.size === 0) return null;
  const palette = cluster.palette ?? fallbackPalette;
  const count = dataset.getPointCount();
  const out = new Uint8Array(count * 4);
  const rgb = new Map<string, [number, number, number]>();

  for (const value of values) {
    const hex = (palette[value] ?? "#ffffff").replace("#", "");
    const full =
      hex.length === 3
        ? hex
            .split("")
            .map((ch) => ch + ch)
            .join("")
        : hex;
    const n = parseInt(full, 16);

    rgb.set(value, [(n >> 16) & 255, (n >> 8) & 255, n & 255]);
  }
  for (let i = 0; i < count; i++) {
    if (mask && !mask[i]) continue;
    const c = rgb.get(String(getClusterValue(cluster, i)));

    if (!c) continue;
    out[i * 4] = c[0];
    out[i * 4 + 1] = c[1];
    out[i * 4 + 2] = c[2];
    out[i * 4 + 3] = 255;
  }

  return out;
}

/**
 * Whether a selection is kept when another column is opened: off unless
 * switched on in the advanced settings, a per-browser preference. Off, a
 * column opens with nothing selected, as it always did.
 */
const ACROSS_KEY = "viewer_select_across_columns";

export function readSelectAcrossColumns(): boolean {
  try {
    return (
      typeof window !== "undefined" &&
      window.localStorage.getItem(ACROSS_KEY) === "1"
    );
  } catch {
    return false;
  }
}

export function writeSelectAcrossColumns(on: boolean): void {
  try {
    if (on) window.localStorage.setItem(ACROSS_KEY, "1");
    else window.localStorage.removeItem(ACROSS_KEY);
  } catch {
    // storage unavailable: the setting lasts for this page only
  }
}

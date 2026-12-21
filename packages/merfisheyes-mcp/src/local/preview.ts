import { existsSync, readdirSync, realpathSync, statSync } from "node:fs";
import { basename, dirname, join, relative, sep } from "node:path";

/**
 * Raw data the site's viewer previews in the browser as it is, the way a file
 * dropped on the site is read: an .h5ad, a Xenium export, a MERSCOPE region or
 * a molecule table (lib/local/raw-preview.ts in the repository is the same
 * rule; the page reads `PREVIEW_LIST` and fetches only what its adapters
 * read). Nothing is converted: converting is a separate step, on request.
 */

/** The listing served beside previewed data (lib/local/raw-preview.ts). */
export const PREVIEW_LIST = ".merfisheyes-preview.json";

export type PreviewKind = "h5ad" | "xenium" | "merscope" | "molecules";

/** Names never part of a dataset: dot names, `__MACOSX`, `<name>.work`,
 * `<name>.report` (lib/utils/not-dataset.ts ≡ meyes_common.not_dataset). */
const notDataset = (name: string) =>
  name.startsWith(".") ||
  name === "__MACOSX" ||
  name.endsWith(".work") ||
  name.endsWith(".report");

/** At most this many files are listed for a folder's preview. */
const MAX_FILES = 20_000;

/** The files under a folder (paths relative to it), dataset files only. */
export function filesUnder(root: string): { path: string; size: number }[] {
  const out: { path: string; size: number }[] = [];
  const walk = (dir: string) => {
    for (const d of readdirSync(dir, { withFileTypes: true })) {
      if (out.length >= MAX_FILES || notDataset(d.name)) continue;
      const p = join(dir, d.name);
      let real: string;

      try {
        real = realpathSync(p);
      } catch {
        continue;
      }
      // inside the folder only, symlinks included
      if (real !== root && !real.startsWith(root + sep)) continue;
      const st = statSync(real);

      if (st.isDirectory()) walk(p);
      else if (st.isFile())
        out.push({ path: relative(root, p).split(sep).join("/"), size: st.size });
    }
  };

  walk(root);

  return out;
}

/** What the browser preview would read `path` as, or null when only a
 * conversion can show it (Visium, a raw MERFISH run, anything else). */
export function previewKind(path: string): PreviewKind | null {
  if (!existsSync(path)) return null;
  const st = statSync(path);
  const name = basename(path).toLowerCase();

  if (st.isFile()) {
    if (name.endsWith(".h5ad")) return "h5ad";
    if (/\.(parquet|csv)$/.test(name)) return "molecules";

    return null;
  }
  if (!st.isDirectory()) return null;
  const names = filesUnder(realpathSync(path)).map((f) =>
    (f.path.split("/").pop() ?? "").toLowerCase(),
  );

  if (names.some((n) => n === "cells.csv" || n === "cells.csv.gz"))
    return "xenium";
  if (names.includes("cell_metadata.csv")) return "merscope";
  if (names.some((n) => n.endsWith(".h5ad"))) return "h5ad";

  return null;
}

/** What a preview serves: the folder, and the files under it it may read
 * (a single file: its folder, and that file only). */
export function previewShare(path: string): {
  root: string;
  files: { path: string; size: number }[];
} {
  const real = realpathSync(path);

  if (statSync(real).isFile())
    return {
      root: dirname(real),
      files: [{ path: basename(real), size: statSync(real).size }],
    };

  return { root: real, files: filesUnder(real) };
}

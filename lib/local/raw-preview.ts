/**
 * Raw data the browser previews as it is: an .h5ad, a Xenium export, a
 * MERSCOPE region (cells), or a molecule table. One rule for the two ways it
 * arrives: dropped on the site (components/file-upload.tsx) and served from
 * the person's computer by the MCP package (`/open?url=…&preview=1`,
 * lib/local/open-preview.ts). Nothing is converted; the same adapters read it.
 *
 * The package serves only what it lists (`PREVIEW_LIST` in the shared
 * folder), and the page fetches only the files the adapters read: an export's
 * transcripts and morphology images (often several GB) are never read here.
 */

/** A file as the detectors see it: a dropped File, or a served listing entry. */
export interface Named {
  name: string;
  webkitRelativePath?: string;
}

export type RawCellsFormat = "xenium" | "merscope" | "h5ad";
export type PreviewFormat = RawCellsFormat | "molecules";

/** The listing the package serves beside a previewed folder or file. */
export const PREVIEW_LIST = ".merfisheyes-preview.json";

const lower = (f: Named) => (f.name || "").toLowerCase();
const relLower = (f: Named) => (f.webkitRelativePath || "").toLowerCase();

/** A Xenium export: its cells table (cells.csv[.gz]). */
export function isXeniumFolder(files: Named[]): boolean {
  return files.some(
    (f) => lower(f) === "cells.csv" || lower(f) === "cells.csv.gz",
  );
}

/** A MERSCOPE region: its cell_metadata.csv. */
export function isMerscopeFolder(files: Named[]): boolean {
  return files.some((f) => lower(f) === "cell_metadata.csv");
}

/** The .h5ad among the files, if any. */
export function findH5adFile<T extends Named>(files: T[]): T | null {
  return (
    files.find(
      (f) => lower(f).endsWith(".h5ad") || relLower(f).endsWith(".h5ad"),
    ) ?? null
  );
}

/** Whether one file is a molecule table the molecule viewer reads. */
export function isMoleculeTable(f: Named): boolean {
  return /\.(parquet|csv)$/.test(lower(f));
}

/** Which raw format a served file or folder is, in drag-and-drop's order. */
export function previewFormat(files: Named[]): PreviewFormat | null {
  if (files.length === 1 && isMoleculeTable(files[0])) return "molecules";
  if (isXeniumFolder(files)) return "xenium";
  if (isMerscopeFolder(files)) return "merscope";
  if (findH5adFile(files)) return "h5ad";

  return null;
}

const XENIUM_TABLES =
  /(^|\/)(cells\.csv|features\.(tsv|csv)|barcodes\.tsv|matrix\.mtx)(\.gz)?$/;

/** Whether the preview of `format` reads the file at `path` (relative to the
 * shared folder): what its adapter looks up, nothing else. */
export function previewReads(format: PreviewFormat, path: string): boolean {
  const p = path.toLowerCase();

  switch (format) {
    case "h5ad":
      return p.endsWith(".h5ad");
    case "molecules":
      return true;
    case "merscope":
      return /(^|\/)cell_(metadata|by_gene|categories|numeric_categories)\.csv(\.gz)?$/.test(
        p,
      );
    case "xenium":
      return (
        XENIUM_TABLES.test(p) ||
        /(^|\/)cell_feature_matrix(\.h5$|\/)/.test(p) ||
        (/(^|\/)analysis\/clustering\//.test(p) &&
          /\.(csv|tsv)(\.gz)?$/.test(p)) ||
        (/analysis|cell_feature_matrix/.test(p.split("/").pop() ?? "") &&
          /\.(tar|tar\.gz|tgz)$/.test(p))
      );
  }
}

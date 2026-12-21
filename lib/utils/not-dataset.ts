/**
 * What a folder holds beside its dataset and is never part of it
 * (docs/specs/store-layout.md §"Beside the store"): dot-folders and files
 * (MERFISHEYES's own `.merfisheyes/` — a conversion's job and the store while
 * it is written — and macOS droppings), `__MACOSX`, and a raw run's work
 * folder, `<name>.work` (the run rebuilt per set, often larger than the
 * store), and its conversion report, `<name>.report/`. A dropped folder, an
 * upload and the server's classifier skip them.
 * `scripts/meyes_common.py` (`not_dataset`) says the same.
 */
export const WORK_SUFFIX = ".work";
export const REPORT_SUFFIX = ".report";

/** True for a file or folder name that is never part of a dataset. */
export function isNotDatasetName(name: string): boolean {
  return (
    name.startsWith(".") ||
    name === "__MACOSX" ||
    name.endsWith(WORK_SUFFIX) ||
    name.endsWith(REPORT_SUFFIX)
  );
}

/** True when any segment of a "/"-separated path is never part of a dataset. */
export function isNotDatasetPath(key: string): boolean {
  return key.split("/").some(isNotDatasetName);
}

/**
 * True when a file lies inside a folder that is never part of a dataset. The
 * file's own name is not judged: a Zarr v2 `.zattrs` is data.
 */
export function inNotDatasetFolder(path: string): boolean {
  return path.split("/").slice(0, -1).some(isNotDatasetName);
}

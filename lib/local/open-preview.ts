/**
 * Raw data served from the person's computer, previewed in the browser
 * exactly as if it had been dropped on the site: `/open?url=<served
 * folder>&preview=1` (app/open/page.tsx), linked by the MCP package's
 * meyes_open_local. The package serves the folder (or the one file) and a
 * listing of it (`PREVIEW_LIST`); this fetches the files the preview reads
 * (lib/local/raw-preview.ts) and builds the dataset with the same adapters
 * drag-and-drop uses. Nothing is converted or uploaded.
 */
import * as Comlink from "comlink";

import {
  findH5adFile,
  PREVIEW_LIST,
  previewFormat,
  previewReads,
  type PreviewFormat,
} from "@/lib/local/raw-preview";
import { StandardizedDataset } from "@/lib/StandardizedDataset";
import { SingleMoleculeDataset } from "@/lib/SingleMoleculeDataset";
import { matchMoleculeColumns } from "@/lib/ingest/molecule-columns";
import { readMoleculeColumns } from "@/lib/services/molecule-preview";
import { getSingleMoleculeWorker } from "@/lib/workers/singleMoleculeWorkerManager";
import { useDatasetStore } from "@/lib/stores/datasetStore";
import { useSingleMoleculeStore } from "@/lib/stores/singleMoleculeStore";
import { useLocalBundleStore } from "@/lib/stores/localBundleStore";
import { markDatasetLoaded } from "@/lib/utils/test-hooks";

/** The listing the package serves: paths relative to the shared folder. */
export interface PreviewListing {
  name: string;
  files: { path: string; size: number }[];
}

export type Progress = (percent: number, message: string) => void;

/** The served files this preview reads, as drag-and-drop would see them. */
export function wantedFiles(listing: PreviewListing): {
  format: PreviewFormat;
  files: { path: string; size: number }[];
} {
  const named = listing.files.map((f) => ({
    ...f,
    name: f.path.split("/").pop() ?? f.path,
    webkitRelativePath: `${listing.name}/${f.path}`,
  }));
  const format = previewFormat(named);

  if (!format)
    throw new Error(
      "The browser preview does not read this data (it reads an .h5ad, a Xenium export, a MERSCOPE region or a molecule table). It can be converted instead.",
    );
  const files =
    format === "h5ad"
      ? [findH5adFile(named)!]
      : named.filter((f) => previewReads(format, f.path));

  return {
    format,
    files: files.map(({ path, size }) => ({ path, size })),
  };
}

async function fetchFile(
  base: string,
  root: string,
  path: string,
): Promise<File> {
  const res = await fetch(
    `${base}/${path.split("/").map(encodeURIComponent).join("/")}`,
  );

  if (!res.ok) throw new Error(`Could not read ${path} (${res.status}).`);
  const file = new File([await res.blob()], path.split("/").pop() ?? path);

  // the adapters match on the path a dropped folder gives (root/…)
  Object.defineProperty(file, "webkitRelativePath", {
    value: `${root}/${path}`,
  });

  return file;
}

const mb = (bytes: number) => `${(bytes / 1024 ** 2).toFixed(0)} MB`;

/** Build the dataset the served raw data shows, put it where the viewers read
 * it, and return the viewer's path. */
export async function openPreview(
  url: string,
  onProgress: Progress,
): Promise<string> {
  const base = url.replace(/\/$/, "");
  const res = await fetch(`${base}/${PREVIEW_LIST}`);

  if (!res.ok)
    throw new Error(
      `${url} is not being served for a preview (${res.status}): is MERFISHEYES still running?`,
    );
  const listing = (await res.json()) as PreviewListing;
  const { format, files: wanted } = wantedFiles(listing);
  const total = wanted.reduce((n, f) => n + f.size, 0);
  const files: File[] = [];
  let read = 0;

  for (const f of wanted) {
    onProgress(
      Math.round((read / Math.max(total, 1)) * 40),
      `Reading ${f.path} from your computer (${mb(read)} of ${mb(total)})…`,
    );
    files.push(await fetchFile(base, listing.name, f.path));
    read += f.size;
  }

  if (format === "molecules") {
    const file = files[0];
    const columns = await readMoleculeColumns(file);
    const found = matchMoleculeColumns(columns);

    if (!found)
      throw new Error(
        `${file.name} has no gene and x / y columns this preview recognises (columns: ${columns.slice(0, 12).join(", ")}).`,
      );
    const cellId = columns.find((c) => /^cell_?ids?$/i.test(c.trim())) ?? null;
    const worker = await getSingleMoleculeWorker();
    const parse = file.name.toLowerCase().endsWith(".parquet")
      ? worker.parseParquet
      : worker.parseCSV;
    const data = await parse(file, "custom", Comlink.proxy(onProgress), {
      gene: found.gene,
      x: found.x,
      y: found.y,
      z: found.z ?? "",
      cellId,
    });

    return showPreview(SingleMoleculeDataset.fromSerializedData(data));
  }

  const dataset =
    format === "h5ad"
      ? await StandardizedDataset.fromH5ad(files[0], onProgress)
      : format === "xenium"
        ? await StandardizedDataset.fromXenium(files, onProgress)
        : await StandardizedDataset.fromMerscope(files, onProgress);

  return showPreview(dataset);
}

/** A previewed dataset into the store its viewer reads (what drag-and-drop
 * does after parsing); returns that viewer's path. */
export function showPreview(
  dataset: StandardizedDataset | SingleMoleculeDataset,
): string {
  if (dataset instanceof SingleMoleculeDataset) {
    useSingleMoleculeStore.getState().addDataset(dataset);
    markDatasetLoaded({
      geneCount: dataset.uniqueGenes.length,
      dimensions: dataset.dimensions,
      dataType: "single_molecule",
    });

    return "/sm-viewer/from-local";
  }
  useDatasetStore.getState().addDataset(dataset);
  // the preview's anchor, so molecules can be drawn over it (overlay dialog)
  useLocalBundleStore.getState().reset();
  useLocalBundleStore.getState().set({ anchorId: dataset.id });
  markDatasetLoaded({
    pointCount: dataset.getPointCount(),
    geneCount: dataset.genes.length,
    dimensions: dataset.spatial.dimensions,
    dataType: "single_cell",
  });

  return "/viewer/from-local";
}

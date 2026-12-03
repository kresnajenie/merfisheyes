export interface DatasetLinkConfig {
  linkColumn: string; // Cluster column to read (e.g., "batch")
  links: Record<string, string>; // Column value → SM S3 base URL (source "s3") or SM dataset id (source "app")
  /**
   * How the `links` values should be loaded:
   *   - "s3" (default): each value is a PUBLIC S3 base URL, loaded via
   *     SingleMoleculeDataset.fromCustomS3(). This is the original behavior.
   *   - "app": each value is an app dataset id (sm_…), loaded via
   *     SingleMoleculeDataset.fromS3() using our own presigned API — no public
   *     bucket required. Written for datasets uploaded through the app.
   */
  source?: "s3" | "app";
  /**
   * What the `links` values are: "molecules" (default), a molecule folder of
   * one file per gene; "store", a SpatialData store whose tiled points
   * element is drawn (what scripts/prepare.py makes of a molecule table).
   */
  linkFormat?: "molecules" | "store";
  /**
   * Public URL of an OME-Zarr multiscale image (zarr v3, axes c/y/x) drawn
   * under the cells, e.g. a stitched DAPI mosaic. Its own scale/translation
   * must place it in the cells' coordinates (microns); see
   * lib/spatialdata/image.ts. Only drawn for datasets with raw coordinates.
   *
   * With `imageSource: "app"` it is instead the id of an image dataset in the
   * app's own bucket, opened through the presigned API.
   */
  image?: string;
  imageSource?: "s3" | "app";
  /** The image's dataset id, when it is a registered dataset (for the UI). */
  imageDatasetId?: string;
  /**
   * Public URL of a SpatialData store whose cell-outline shapes element is
   * drawn with these cells (lib/spatialdata/shapesOverlay.ts): each outline
   * goes to the cell whose centre lies in it, so both must be in the same
   * coordinates. Only drawn for datasets with raw coordinates.
   */
  shapes?: string;
}

/** A mapping.json that names an image and links no molecules. */
export type ImageOnlyLinkConfig = Pick<
  DatasetLinkConfig,
  "image" | "imageSource" | "shapes"
> & { linkColumn?: undefined; links?: undefined };

// Keyed by the dataset's customS3BaseUrl (from dataset.metadata.customS3BaseUrl)
export const DATASET_LINK_REGISTRY: Record<string, DatasetLinkConfig> = {
  "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_all_sets_meyes":
    {
      linkColumn: "batch",
      links: {
        set1: "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set1",
        set2: "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set2",
        set3: "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set3",
        set4: "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set4",
        set5: "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set5",
        set6: "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set6",
        set7: "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set7",
        set8: "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set8",
        set9: "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set9",
        set10:
          "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/12_16_2025_sm_mereyes_set10",
      },
    },
};

export function getDatasetLinkConfig(dataset: {
  metadata?: Record<string, any>;
}): DatasetLinkConfig | null {
  const s3Url = dataset.metadata?.customS3BaseUrl;

  return s3Url ? (DATASET_LINK_REGISTRY[s3Url] ?? null) : null;
}

const isAbsolute = (ref: string) => /^[a-z][a-z0-9+.-]*:\/\//i.test(ref);

/**
 * A mapping.json may name its molecule folders and image by a name inside
 * its own folder ("molecules", "dapi.zarr") instead of a full URL, so a
 * folder prepared once (scripts/prepare_folder.py) opens from wherever it is
 * synced to. Those names are resolved against the folder's URL here; full
 * URLs and app dataset ids (`source: "app"`, `imageSource: "app"`) are left
 * as they are.
 */
export function resolveMappingPaths<
  T extends {
    links?: Record<string, string>;
    source?: "s3" | "app";
    image?: string;
    imageSource?: "s3" | "app";
    shapes?: string;
  },
>(data: T, folderUrl: string): T {
  const root = folderUrl.replace(/\/+$/, "");
  const resolve = (ref: string) =>
    isAbsolute(ref) ? ref : `${root}/${ref.replace(/^\.?\/+/, "")}`;
  const out = { ...data };

  if (out.links && (out.source ?? "s3") === "s3") {
    out.links = Object.fromEntries(
      Object.entries(out.links).map(([k, v]) => [k, resolve(v)]),
    );
  }
  if (out.image && (out.imageSource ?? "s3") === "s3") {
    out.image = resolve(out.image);
  }
  if (out.shapes) out.shapes = resolve(out.shapes);

  return out;
}

/**
 * Try to fetch mapping.json from the dataset's custom S3 base URL.
 * Returns DatasetLinkConfig if found, null otherwise.
 * Silently fails on 404 / network errors.
 */
export async function fetchMappingConfig(dataset: {
  metadata?: Record<string, any>;
}): Promise<DatasetLinkConfig | ImageOnlyLinkConfig | null> {
  const s3Url = dataset.metadata?.customS3BaseUrl;

  if (!s3Url) return null;

  try {
    const response = await fetch(`${s3Url}/mapping.json`);

    if (!response.ok) return null;

    const data = resolveMappingPaths(await response.json(), s3Url);

    // Validate shape: a molecule link, or just an image to draw under the cells
    if (data.linkColumn && data.links && typeof data.links === "object") {
      return data as DatasetLinkConfig;
    }
    const shapes =
      typeof data.shapes === "string" && data.shapes ? data.shapes : undefined;

    if (typeof data.image === "string" && data.image) {
      return { image: data.image, imageSource: data.imageSource, shapes };
    }
    if (shapes) return { shapes };

    return null;
  } catch {
    return null;
  }
}

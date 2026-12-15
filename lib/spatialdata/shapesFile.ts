/**
 * Where a shapes element keeps its GeoParquet. An element with a tile index
 * (SpatialData RFC 4, "tiled shapes") has it one folder down, beside the
 * index: `<element>/spatial/shapes.parquet`; any other, at
 * `<element>/shapes.parquet`.
 */
import type { SpatialDataStore } from "./store";
import type { FileMetaData } from "hyparquet";

/** The `spatial_index` metadata of RFC 4, as far as it is read here. */
export interface SpatialIndexMeta {
  version: string;
  axes: string[];
  levels: { origin: number[]; tile_size: number[]; grid_shape: number[] }[];
  /** The table whose rows are in the shapes' order, when there is one. */
  table?: string | null;
}

/** An element's `spatial_index`; null when it has none (`shapes/<name>`). */
export async function spatialIndexOf(
  sd: SpatialDataStore,
  element: string,
): Promise<SpatialIndexMeta | null> {
  const bytes = await sd.store.get(`/${element}/zarr.json`);

  if (!bytes) return null;
  const attrs = JSON.parse(new TextDecoder().decode(bytes)).attributes;

  return attrs?.spatial_index ?? null;
}

/** The key of an element's GeoParquet file (`shapes/<name>`). */
export async function shapesFileKey(
  sd: SpatialDataStore,
  element: string,
): Promise<string> {
  return (await spatialIndexOf(sd, element))
    ? `/${element}/spatial/shapes.parquet`
    : `/${element}/shapes.parquet`;
}

/**
 * The geometry column and the id column of a shapes GeoParquet, from its
 * footer: the table's instance key when the file carries that column, else
 * the dataframe's index (when it is a column, not a stored range), else the
 * first plain column that is not the radius.
 */
export function shapeColumns(metadata: FileMetaData, preferredId?: string) {
  const kv = Object.fromEntries(
    (metadata.key_value_metadata ?? []).map((e) => [e.key, e.value]),
  );
  const geoColumn: string = kv.geo
    ? JSON.parse(kv.geo).primary_column
    : "geometry";
  // The file's own plain columns: a GeoArrow geometry is a nested column,
  // whose leaves (x, y) are not columns of the file
  const plain: typeof metadata.schema = [];
  const skip = (i: number): number => {
    let next = i + 1;

    for (let c = metadata.schema[i].num_children ?? 0; c > 0; c--) {
      next = skip(next);
    }

    return next;
  };

  for (let i = 1; i < metadata.schema.length; i = skip(i)) {
    const s = metadata.schema[i];

    if (s.name !== geoColumn && !s.num_children) plain.push(s);
  }
  const pandasIndex = kv.pandas
    ? JSON.parse(kv.pandas).index_columns?.[0]
    : undefined;
  const idColumn: string | undefined =
    (preferredId && plain.some((s) => s.name === preferredId)
      ? preferredId
      : undefined) ??
    (typeof pandasIndex === "string" ? pandasIndex : undefined) ??
    plain.find((s) => s.name !== "radius")?.name;

  return { geoColumn, idColumn };
}

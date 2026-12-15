/**
 * Decodes a SpatialData shapes element's GeoParquet (geometries as WKB, or
 * as GeoArrow in a file with a tile index) into
 * flat arrays, off the main thread: the outer ring of each polygon as x, y
 * pairs, where each polygon starts, and each polygon's id; or one point per
 * geometry, for a table whose cells have no coordinates of their own.
 */
import * as Comlink from "comlink";
import {
  type FileMetaData,
  parquetMetadataAsync,
  parquetReadObjects,
} from "hyparquet";
import { compressors } from "hyparquet-compressors";

import {
  centroid,
  centroidFromJson,
  outerRing,
  outerRingFromJson,
} from "@/lib/spatialdata/wkb";
import { shapeColumns } from "@/lib/spatialdata/shapesFile";

export interface DecodedPolygons {
  /** x, y of every vertex, polygon after polygon (closing vertex dropped). */
  coords: Float32Array;
  /** Polygon i is vertices [starts[i], starts[i + 1]). */
  starts: Uint32Array;
  /** Each polygon's id (the element's index column). */
  ids: string[];
}

export interface DecodedCentroids {
  /** x, y per geometry, in file order. */
  coords: Float32Array;
  /** Each geometry's id (the element's index column). */
  ids: string[];
}

/** The rows of a whole shapes file: its geometry and its id column. */
async function columnsOf(buffer: ArrayBuffer, preferredId?: string) {
  const metadata = await parquetMetadataAsync(buffer);
  const { geoColumn, idColumn } = shapeColumns(metadata, preferredId);
  const rows = await parquetReadObjects({
    file: buffer,
    metadata,
    compressors,
    columns: idColumn ? [geoColumn, idColumn] : [geoColumn],
  });

  return { rows, geoColumn, idColumn };
}

/** Rows of a shapes file as flat arrays: each polygon's outer ring and id. */
function pack(
  rows: Record<string, any>[],
  geoColumn: string,
  idColumn: string | undefined,
): DecodedPolygons {
  const rings: Float64Array[] = [];
  const ids: string[] = [];
  let total = 0;

  rows.forEach((row: any, i: number) => {
    const g = row[geoColumn];
    let ring =
      g instanceof Uint8Array
        ? outerRing(g)
        : typeof g === "object"
          ? outerRingFromJson(g)
          : null;

    if (!ring || ring.length < 6) return;
    // Drop the closing vertex, which repeats the first
    const n = ring.length / 2;

    if (ring[0] === ring[(n - 1) * 2] && ring[1] === ring[(n - 1) * 2 + 1]) {
      ring = ring.subarray(0, (n - 1) * 2);
    }
    rings.push(ring);
    ids.push(idColumn ? String(row[idColumn]) : String(i));
    total += ring.length / 2;
  });
  const coords = new Float32Array(total * 2);
  const starts = new Uint32Array(rings.length + 1);
  let v = 0;

  rings.forEach((ring, i) => {
    starts[i] = v;
    coords.set(ring, v * 2);
    v += ring.length / 2;
  });
  starts[rings.length] = v;

  return Comlink.transfer({ coords, starts, ids }, [
    coords.buffer,
    starts.buffer,
  ]);
}

const api = {
  async decodeCentroids(
    buffer: ArrayBuffer,
    preferredId?: string,
  ): Promise<DecodedCentroids> {
    const { rows, geoColumn, idColumn } = await columnsOf(buffer, preferredId);
    const coords = new Float32Array(rows.length * 2);
    const ids: string[] = new Array(rows.length);

    rows.forEach((row: any, i: number) => {
      const g = row[geoColumn];
      const p =
        g instanceof Uint8Array
          ? centroid(g)
          : typeof g === "object"
            ? centroidFromJson(g)
            : null;

      coords[i * 2] = p ? p[0] : NaN;
      coords[i * 2 + 1] = p ? p[1] : NaN;
      ids[i] = idColumn ? String(row[idColumn]) : String(i);
    });

    return Comlink.transfer({ coords, ids }, [coords.buffer]);
  },

  async decode(buffer: ArrayBuffer): Promise<DecodedPolygons> {
    const { rows, geoColumn, idColumn } = await columnsOf(buffer);

    return pack(rows, geoColumn, idColumn);
  },

  /**
   * One row group of a file read by parts (tiledShapes.ts): `bytes` are the
   * file's bytes from `offset`, covering the group's column chunks, and
   * `metadata` the file's footer with this row group alone.
   */
  async decodeGroup(
    bytes: ArrayBuffer,
    offset: number,
    metadata: FileMetaData,
    geoColumn: string,
    idColumn: string | undefined,
  ): Promise<DecodedPolygons> {
    const rows = await parquetReadObjects({
      file: {
        byteLength: offset + bytes.byteLength,
        slice: (start: number, end?: number) =>
          bytes.slice(
            start - offset,
            (end ?? offset + bytes.byteLength) - offset,
          ),
      },
      metadata,
      compressors,
      columns: idColumn ? [geoColumn, idColumn] : [geoColumn],
    });

    return pack(rows, geoColumn, idColumn);
  },
};

export type ShapesWorkerApi = typeof api;

Comlink.expose(api);

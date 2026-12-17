/**
 * Cell polygons read by tile, from a shapes element with a tile index
 * (SpatialData RFC 4, "tiled shapes", as the `spatialdata` reference
 * implementation writes it):
 *
 *   <element>/spatial/shapes.parquet   one file, rows sorted by tile
 *   <element>/spatial/tile_offsets/0   row at which each tile starts
 *   <element>/spatial/tile_bounds/0    bounding box of each tile's shapes
 *
 * The index (two small arrays and the file's footer) is read once; after
 * that only the row groups holding the tiles in view are fetched, by byte
 * range, and decoded in a worker. Polygons are linked to the table's rows
 * by instance id, as for a whole file.
 */
import type { CellPolygons, ShapesSource } from "./shapes";
import type { SpatialDataStore } from "./store";
import type { ShapesWorkerApi } from "@/lib/workers/shapes.worker";
import type { FileMetaData } from "hyparquet";

import * as Comlink from "comlink";
import * as zarr from "zarrita-v3";

import { footer } from "./footprint";
import { shapeColumns, spatialIndexOf } from "./shapesFile";

import { hinted } from "@/lib/storage/ElementStore";
import { attachLoadMeter } from "@/lib/net/load-meter";

/** The worker is let go after this long without a row group to decode. */
const WORKER_IDLE_MS = 15_000;

interface RowGroup {
  rowStart: number;
  rowEnd: number;
  /** The bytes of the file that hold its geometry and id columns. */
  offset: number;
  length: number;
  /** The file's footer with this row group alone. */
  metadata: FileMetaData;
}

/**
 * The tiled source of a store's shapes element; null when the element has
 * no tile index (it is then read whole: shapes.ts). Nothing is read until
 * `open()`.
 */
export async function openTiledShapes(
  sd: SpatialDataStore,
  name: string,
  instanceIds: () => Promise<string[]>,
): Promise<ShapesSource | null> {
  const element = `shapes/${name}`;
  const index = await spatialIndexOf(sd, element);

  if (!index) return null;
  if (index.levels.length !== 1 || index.axes.join() !== "x,y") {
    throw new Error(
      `${element}: a tile index of ${index.levels.length} levels over ${index.axes.join(", ")} (version ${index.version}) is not read; one level over x, y is`,
    );
  }
  const key = `/${element}/spatial/shapes.parquet`;
  const signal = () => hinted({ tag: "shapes" });
  /** min x, min y, max x, max y of each tile's shapes; NaN when empty. */
  let bounds: ArrayLike<number> = [];
  let offsets: ArrayLike<number | bigint> = [];
  let groups: RowGroup[] = [];
  let columns: { geoColumn: string; idColumn: string | undefined };
  let rowOf = new Map<string, number>();
  let opened: Promise<void> | null = null;
  let worker: Worker | null = null;
  // One handle for the worker's life: when a handle is collected, comlink
  // tells the worker to stop listening, and later calls are never answered
  let remote: Comlink.Remote<ShapesWorkerApi> | null = null;
  let idle: ReturnType<typeof setTimeout> | null = null;
  let busy = 0;

  const read = async (path: string) => {
    const array = await zarr.open.v3(
      zarr.root(sd.store as zarr.Readable).resolve(`${element}/${path}`),
      { kind: "array" },
    );

    return (await zarr.get(array, null, { signal: signal() }))
      .data as ArrayLike<number | bigint>;
  };

  const decodeGroup: ShapesWorkerApi["decodeGroup"] = async (...args) => {
    if (idle) clearTimeout(idle);
    if (!worker) {
      worker = new Worker(
        new URL("../workers/shapes.worker.ts", import.meta.url),
        { type: "module" },
      );
      attachLoadMeter(worker);
      remote = Comlink.wrap<ShapesWorkerApi>(worker);
    }
    busy++;
    try {
      return await remote!.decodeGroup(...args);
    } finally {
      if (--busy === 0) {
        idle = setTimeout(() => {
          worker?.terminate();
          worker = null;
          remote = null;
        }, WORKER_IDLE_MS);
      }
    }
  };

  return {
    open() {
      opened ??= (async () => {
        const [b, o, meta, ids] = await Promise.all([
          read("spatial/tile_bounds/0"),
          read("spatial/tile_offsets/0"),
          footer(sd, key),
          instanceIds(),
        ]);

        if (!meta) throw new Error(`${element} has no spatial/shapes.parquet`);
        bounds = b as ArrayLike<number>;
        offsets = o;
        columns = shapeColumns(meta);
        groups = rowGroups(meta, columns);
        rowOf = new Map(ids.map((id, i) => [id, i]));
      })();
      opened.catch(() => {
        opened = null;
      });

      return opened;
    },

    partsIn(rect) {
      const out = new Set<number>();
      let g = 0;

      for (let t = 0; t * 4 < bounds.length; t++) {
        if (
          !(
            bounds[t * 4] <= rect.maxX &&
            bounds[t * 4 + 1] <= rect.maxY &&
            bounds[t * 4 + 2] >= rect.minX &&
            bounds[t * 4 + 3] >= rect.minY
          )
        ) {
          continue;
        }
        const start = Number(offsets[t]);
        const end = Number(offsets[t + 1]);

        // Tiles come in row order, so the row groups are walked once
        while (g < groups.length && groups[g].rowEnd <= start) g++;
        for (let k = g; k < groups.length && groups[k].rowStart < end; k++) {
          out.add(k);
        }
      }

      return Array.from(out);
    },

    async loadPart(part): Promise<CellPolygons> {
      const group = groups[part];
      const bytes = await sd.store.getRange(
        key,
        { offset: group.offset, length: group.length },
        { signal: signal() },
      );

      if (!bytes) throw new Error(`${element} has no spatial/shapes.parquet`);
      // A copy the worker can own; the store may hold on to its bytes
      const buffer = bytes.slice().buffer;
      const decoded = await decodeGroup(
        Comlink.transfer(buffer, [buffer]),
        group.offset,
        group.metadata,
        columns.geoColumn,
        columns.idColumn,
      );
      const cell = new Int32Array(decoded.ids.length);

      decoded.ids.forEach((id, i) => {
        cell[i] = rowOf.get(id) ?? -1;
      });

      return { coords: decoded.coords, starts: decoded.starts, cell };
    },
  };
}

/** Each row group's rows, and the bytes of the columns that are read. */
function rowGroups(
  meta: FileMetaData,
  { geoColumn, idColumn }: { geoColumn: string; idColumn?: string },
): RowGroup[] {
  let row = 0;

  return meta.row_groups.map((rg) => {
    let start = Infinity;
    let end = 0;

    for (const column of rg.columns) {
      const c = column.meta_data!;

      if (c.path_in_schema[0] !== geoColumn && c.path_in_schema[0] !== idColumn)
        continue;
      const at = Number(c.dictionary_page_offset || c.data_page_offset);

      start = Math.min(start, at);
      end = Math.max(end, at + Number(c.total_compressed_size));
    }
    const rows = Number(rg.num_rows);
    const group = {
      rowStart: row,
      rowEnd: row + rows,
      offset: start,
      length: end - start,
      metadata: { ...meta, row_groups: [rg], num_rows: rg.num_rows },
    };

    row += rows;

    return group;
  });
}

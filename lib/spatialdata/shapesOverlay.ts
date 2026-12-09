/**
 * Cell outlines from another SpatialData store, drawn with a cell dataset
 * that has none of its own (`shapes` in its mapping.json). The two share no
 * cell ids, so each outline is given to the cell whose centre lies in it:
 * both must be in the same coordinates (microns).
 */
import type { CellPolygons } from "./shapes";
import type { StandardizedDataset } from "@/lib/StandardizedDataset";

import { cellShapesName, loadCellPolygons } from "./shapes";
import { openSpatialDataStoreFromUrl } from "./store";

import { shapesUrlTarget } from "@/lib/overlays/shapesSource";

/** Bucket size of the index over the cells' centres (µm). */
const GRID = 25;

/**
 * For each polygon, the cell it outlines: the one nearest its centre among
 * those inside its bounding box, or -1 when there is none.
 */
export function assignByPosition(
  polygons: Pick<CellPolygons, "coords" | "starts">,
  xy: (cell: number) => [number, number],
  count: number,
): Int32Array {
  const { coords, starts } = polygons;
  const buckets = new Map<string, number[]>();
  const key = (gx: number, gy: number) => `${gx},${gy}`;

  for (let c = 0; c < count; c++) {
    const [x, y] = xy(c);
    const k = key(Math.floor(x / GRID), Math.floor(y / GRID));
    const list = buckets.get(k);

    if (list) list.push(c);
    else buckets.set(k, [c]);
  }
  const cell = new Int32Array(starts.length - 1).fill(-1);

  for (let p = 0; p + 1 < starts.length; p++) {
    let x0 = Infinity;
    let y0 = Infinity;
    let x1 = -Infinity;
    let y1 = -Infinity;
    let cx = 0;
    let cy = 0;
    const n = starts[p + 1] - starts[p];

    for (let v = starts[p]; v < starts[p + 1]; v++) {
      const x = coords[v * 2];
      const y = coords[v * 2 + 1];

      x0 = Math.min(x0, x);
      x1 = Math.max(x1, x);
      y0 = Math.min(y0, y);
      y1 = Math.max(y1, y);
      cx += x / n;
      cy += y / n;
    }
    let best = Infinity;

    for (let gx = Math.floor(x0 / GRID); gx <= Math.floor(x1 / GRID); gx++) {
      for (let gy = Math.floor(y0 / GRID); gy <= Math.floor(y1 / GRID); gy++) {
        for (const c of buckets.get(key(gx, gy)) ?? []) {
          const [x, y] = xy(c);

          if (x < x0 || x > x1 || y < y0 || y > y1) continue;
          const d = (x - cx) ** 2 + (y - cy) ** 2;

          if (d < best) {
            best = d;
            cell[p] = c;
          }
        }
      }
    }
  }

  return cell;
}

/**
 * Open the outlines a mapping.json names (a public store's URL) for these
 * cells. Returns the loader a shapes layer takes: nothing is read until the
 * outlines are first drawn.
 */
export async function openShapesOverlay(
  url: string,
  cells: StandardizedDataset,
): Promise<() => Promise<CellPolygons>> {
  const target = await shapesUrlTarget(url);

  if (!target) throw new Error(`No cell outlines at ${url}`);
  let polygons: Promise<CellPolygons> | null = null;

  return () => {
    polygons ??= (async () => {
      const store = await openSpatialDataStoreFromUrl(target.url);
      const name = cellShapesName(store) ?? target.name;
      const loaded = await loadCellPolygons(store, name, []);
      const { coordinates, dimensions } = cells.spatial;
      const xy = (c: number): [number, number] =>
        coordinates instanceof Float32Array
          ? [coordinates[c * dimensions], coordinates[c * dimensions + 1]]
          : [coordinates[c][0], coordinates[c][1]];

      return {
        ...loaded,
        cell: assignByPosition(loaded, xy, cells.getPointCount()),
      };
    })();
    polygons.catch(() => {
      polygons = null;
    });

    return polygons;
  };
}

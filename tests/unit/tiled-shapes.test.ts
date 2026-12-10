/**
 * Cell polygons read by tile (lib/spatialdata/tiledShapes.ts), on a shapes
 * element the SpatialData reference implementation wrote with a tile index
 * (RFC 4; scripts/testdata/make-tiny-tiled-shapes.py): the same 30 polygons
 * as the plain element beside it, and only the row groups a view needs.
 */
import type { CellPolygons, ShapesSource } from "@/lib/spatialdata/shapes";
import type { SpatialDataStore } from "@/lib/spatialdata/store";
import type { ShapesWorkerApi } from "@/lib/workers/shapes.worker";

import { readFileSync } from "node:fs";
import path from "node:path";

import * as THREE from "three";
import { beforeAll, describe, expect, it, vi } from "vitest";

// No workers under vitest: the worker's functions are called directly
const worker = vi.hoisted(() => ({ api: null as unknown, wraps: 0 }));

vi.mock("comlink", () => ({
  expose: (api: unknown) => {
    worker.api = api;
  },
  wrap: () => {
    worker.wraps++;

    return worker.api;
  },
  transfer: (value: unknown) => value,
}));
vi.mock("@/lib/net/load-meter", () => ({ attachLoadMeter: () => {} }));

import { LayerHost } from "@/lib/scene/LayerHost";
import { pointsFor, ShapesLayer } from "@/lib/spatialdata/ShapesLayer";
import { shapesFileKey } from "@/lib/spatialdata/shapesFile";
import { openTiledShapes } from "@/lib/spatialdata/tiledShapes";
import { outerRingFromJson } from "@/lib/spatialdata/wkb";

const ZARR = path.resolve(__dirname, "../data/tiny/zarr");
const IDS = Array.from({ length: 30 }, (_, i) => `cell-${i}`);
const FILE = "/shapes/cell_boundaries/spatial/shapes.parquet";

/** One of the two shapes fixtures as a store's `shapes/`, reads recorded. */
function fixtureStore(folder: "shapes_v1" | "shapes_rfc4") {
  const reads: { key: string; bytes: number; whole: boolean }[] = [];
  const file = (key: string) => {
    try {
      return new Uint8Array(
        readFileSync(path.join(ZARR, key.replace(/^\/?shapes/, folder))),
      );
    } catch {
      return undefined;
    }
  };
  const sd = {
    root: undefined,
    keys: [],
    store: {
      get: async (key: string) => {
        const bytes = file(key);

        if (bytes) reads.push({ key, bytes: bytes.length, whole: true });

        return bytes;
      },
      getRange: async (
        key: string,
        range: { suffixLength?: number; offset?: number; length?: number },
      ) => {
        const bytes = file(key);

        if (!bytes) return undefined;
        const part =
          range.suffixLength !== undefined
            ? bytes.slice(Math.max(0, bytes.length - range.suffixLength))
            : bytes.slice(range.offset!, range.offset! + range.length!);

        reads.push({ key, bytes: part.length, whole: false });

        return part;
      },
    },
    sidecar: { get: async () => undefined },
  } as unknown as SpatialDataStore;

  return { sd, reads, size: (key: string) => file(key)!.length };
}

/** Each polygon's ring by the row of its cell. */
function ringsByCell(parts: CellPolygons[]) {
  const out = new Map<number, number[]>();

  for (const { coords, starts, cell } of parts) {
    for (let p = 0; p + 1 < starts.length; p++) {
      out.set(
        cell[p],
        Array.from(coords.subarray(starts[p] * 2, starts[p + 1] * 2)),
      );
    }
  }

  return out;
}

const EVERYWHERE = { minX: -1e9, minY: -1e9, maxX: 1e9, maxY: 1e9 };

beforeAll(async () => {
  vi.stubGlobal("Worker", class {
    terminate() {}
  });
  await import("@/lib/workers/shapes.worker");
});

describe("a shapes element with a tile index (RFC 4)", () => {
  it("is told from a plain one, and its file found one folder down", async () => {
    const plain = fixtureStore("shapes_v1").sd;
    const tiled = fixtureStore("shapes_rfc4").sd;

    expect(await openTiledShapes(plain, "cell_boundaries", async () => IDS)).toBeNull();
    expect(await shapesFileKey(plain, "shapes/cell_boundaries")).toBe(
      "/shapes/cell_boundaries/shapes.parquet",
    );
    expect(await shapesFileKey(tiled, "shapes/cell_boundaries")).toBe(FILE);
  });

  it("holds the same polygons as the plain element, linked to the same cells", async () => {
    const { sd } = fixtureStore("shapes_rfc4");
    const source = (await openTiledShapes(sd, "cell_boundaries", async () => IDS))!;

    await source.open();
    const parts = source.partsIn(EVERYWHERE);

    expect(parts).toEqual([0, 1, 2, 3]);
    const tiled = ringsByCell(await Promise.all(parts.map((p) => source.loadPart(p))));

    // The plain element, decoded as the viewer decodes a whole file
    const api = worker.api as ShapesWorkerApi;
    const whole = await api.decode(
      new Uint8Array(
        readFileSync(path.join(ZARR, "shapes_v1/cell_boundaries/shapes.parquet")),
      ).buffer as ArrayBuffer,
    );
    const plain = ringsByCell([
      { ...whole, cell: Int32Array.from(whole.ids.map((id) => IDS.indexOf(id))) },
    ]);

    expect(tiled.size).toBe(30);
    expect(Array.from(tiled.keys()).sort()).toEqual(Array.from(plain.keys()).sort());
    for (const [cell, ring] of plain) expect(tiled.get(cell)).toEqual(ring);
  });

  it("reads only the row groups that hold the view, by byte range", async () => {
    const { sd, reads, size } = fixtureStore("shapes_rfc4");
    const source = (await openTiledShapes(sd, "cell_boundaries", async () => IDS))!;

    await source.open();
    const everything = await Promise.all(
      source.partsIn(EVERYWHERE).map((p) => source.loadPart(p)),
    );
    // A view of a few units around one polygon's first vertex
    const [x, y] = everything[2].coords;
    const rect = { minX: x - 3, minY: y - 3, maxX: x + 3, maxY: y + 3 };

    reads.length = 0;
    const parts = source.partsIn(rect);

    expect(parts).toContain(2);
    expect(parts.length).toBeLessThan(4);
    await Promise.all(parts.map((p) => source.loadPart(p)));
    const ofFile = reads.filter((r) => r.key === FILE);

    expect(ofFile.length).toBe(parts.length);
    expect(ofFile.every((r) => !r.whole)).toBe(true);
    expect(ofFile.reduce((n, r) => n + r.bytes, 0)).toBeLessThan(size(FILE));
    // Nothing where there are no shapes
    expect(source.partsIn({ minX: 500, minY: 500, maxX: 600, maxY: 600 })).toEqual([]);
  });
});

describe("the worker that decodes row groups", () => {
  // comlink tells a worker to stop listening once a handle to it is
  // collected: with a handle per read, the reads after the first view were
  // never answered, and nothing was drawn after a pan
  it("is reached through one handle, however many parts are read", async () => {
    const { sd } = fixtureStore("shapes_rfc4");
    const source = (await openTiledShapes(sd, "cell_boundaries", async () => IDS))!;

    await source.open();
    worker.wraps = 0;
    await Promise.all([0, 1].map((p) => source.loadPart(p)));
    await source.loadPart(2);
    await source.loadPart(3);
    expect(worker.wraps).toBe(1);
  });
});

describe("a GeoArrow geometry", () => {
  const ring = [
    { x: 0, y: 0 },
    { x: 4, y: 0 },
    { x: 4, y: 4 },
    { x: 0, y: 0 },
  ];

  it("gives a polygon's outer ring", () => {
    expect(Array.from(outerRingFromJson([ring, ring.slice(0, 3)])!)).toEqual([
      0, 0, 4, 0, 4, 4, 0, 0,
    ]);
  });

  it("gives the largest part of a multipolygon", () => {
    const small = ring.slice(0, 3);

    expect(outerRingFromJson([[small], [ring]])!.length).toBe(8);
  });
});

describe("the shapes layer over a source read in parts", () => {
  it("loads the parts of the view only, and draws them as they arrive", async () => {
    const square = (x: number): CellPolygons => ({
      coords: Float32Array.from([x, 0, x + 10, 0, x + 10, 10, x, 10]),
      starts: Uint32Array.from([0, 4]),
      cell: Int32Array.from([0]),
    });
    const loaded: number[] = [];
    // Part k holds one square at x = 1000 k
    const source: ShapesSource = {
      open: async () => {},
      partsIn: (rect) =>
        [0, 1, 2].filter((k) => k * 1000 + 10 >= rect.minX && k * 1000 <= rect.maxX),
      loadPart: async (k) => {
        loaded.push(k);

        return square(k * 1000);
      },
    };
    const host = new LayerHost(
      new THREE.Group(),
      new THREE.PerspectiveCamera(75, 1, 0.1, 1000),
      { domElement: { width: 800, height: 600 } } as never,
      vi.fn(),
      () => null,
      true,
      {},
    );
    const layer = new ShapesLayer(source);

    host.attach(layer);
    const look = (minX: number) =>
      layer.tick({
        frame: 1,
        now: 0,
        view: { minX, minY: -50, maxX: minX + 100, maxY: 50 } as never,
      });
    const settle = () => new Promise((r) => setTimeout(r, 0));

    look(-20);
    await settle();
    look(-20);
    expect(loaded).toEqual([0]);
    expect(layer.status().drawn).toBe(1);
    expect(layer.status().resident).toBe(1);

    // Past the layer's pause between two builds
    await new Promise((r) => setTimeout(r, 150));
    look(1980);
    await settle();
    look(1980);
    expect(loaded).toEqual([0, 2]);
    expect(layer.status().drawn).toBe(1);
    expect(layer.status().resident).toBe(2);
  });

  it("draws a polygon with fewer points when it is small on screen, and keeps what it built while the view stays near", async () => {
    expect([30, 24, 12, 6, 2].map(pointsFor)).toEqual([0, 0, 12, 8, 5]);
    // One cell of 40 points, 10 units across
    const ring = Array.from({ length: 40 }, (_, i) => [
      5 * Math.cos((i * Math.PI) / 20),
      5 * Math.sin((i * Math.PI) / 20),
    ]).flat();
    const host = new LayerHost(
      new THREE.Group(),
      new THREE.PerspectiveCamera(75, 1, 0.1, 1000),
      { domElement: { width: 800, height: 600 } } as never,
      vi.fn(),
      () => null,
      true,
      {},
    );
    const layer = new ShapesLayer(async () => ({
      coords: Float32Array.from(ring),
      starts: Uint32Array.from([0, 40]),
      cell: Int32Array.from([0]),
    }));

    host.attach(layer);
    const look = (minX: number, width: number, unitsPerPixel: number) =>
      layer.tick({
        frame: 1,
        now: 0,
        view: { minX, minY: -50, maxX: minX + width, maxY: 50, unitsPerPixel },
      });
    const outline = () =>
      (layer as unknown as { outline: THREE.LineSegments }).outline;
    const pause = () => new Promise((r) => setTimeout(r, 150));

    // 100 pixels across: every point, two per edge
    look(-50, 100, 0.1);
    await pause();
    look(-50, 100, 0.1);
    expect(outline().geometry.getAttribute("position").count).toBe(80);
    // 6 pixels across: 8 points
    await pause();
    look(-500, 1000, 1.6);
    const far = outline();

    expect(far.geometry.getAttribute("position").count).toBe(16);
    // A pan inside the band that was built: nothing is rebuilt
    await pause();
    look(-400, 1000, 1.6);
    expect(outline()).toBe(far);
    // Out of it: rebuilt
    await pause();
    look(-950, 1000, 1.6);
    expect(outline()).not.toBe(far);
    expect(layer.status().drawn).toBe(1);
  });
});

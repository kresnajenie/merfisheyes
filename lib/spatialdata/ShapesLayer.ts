import type { CellPolygons, ShapesSource } from "./shapes";
import type {
  FrameInfo,
  LayerStatus,
  SceneHandle,
  ViewRect,
} from "@/lib/scene/contract";

import * as THREE from "three";

import { BaseLayer } from "@/lib/scene/BaseLayer";
import {
  markLayerChanged,
  markLayerContent,
  markLayerSettled,
} from "@/lib/utils/test-hooks";
import { SHAPES_SHOW_WIDTH } from "@/lib/spatialdata/shapes-defaults";

export type ShapesMode = "outline" | "filled";
export type ShapesStatus = "idle" | "loading" | "ready" | "error";

export { SHAPES_SHOW_WIDTH };
// Bucket size of the spatial index over polygons (µm).
const GRID = 100;
// Polygons drawn at once, at most, with all their points.
const MAX_SHAPES = 80_000;
// Points drawn at once, at most, when the polygons are thinned.
const MAX_POINTS = 2_400_000;
// Parts of a tiled element kept once read, at most; those out of view go
// first (a part is a row group, about 5,000 shapes).
const MAX_PARTS = 64;
const REBUILD_MS = 100;

const ids = new WeakMap<object, number>();
let nextId = 0;
const idOf = (o: object) => {
  if (!ids.has(o)) ids.set(o, nextId++);

  return ids.get(o)!;
};

/**
 * A cell colour as a vertex colour that comes out the same on screen. The
 * cell dots' shader writes its colour as it is; three's own materials take
 * theirs as linear and encode it for the screen, which made every colour
 * that is not fully on or off lighter than its dot and its legend chip.
 */
export function asDrawn(v: number): number {
  return v <= 0.04045 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4);
}

/**
 * Draws the cells' polygons (a SpatialData shapes element) in the cells'
 * current colours, when zoomed in: as outlines over the cell dots, or filled
 * under them, at a chosen opacity. The polygons are loaded the first time
 * they would be drawn, and only those in view are built; from a tiled
 * element, only the parts holding the view are loaded.
 */
export class ShapesLayer extends BaseLayer {
  readonly kind = "shapes" as const;
  /** Called when status or settings change, for controls to re-render. */
  onChange?: () => void;

  private _visible = true;
  private _mode: ShapesMode = "outline";
  private _opacity = 0.8;
  private _status: ShapesStatus = "idle";
  private _zoomedIn = false;
  private source: ShapesSource;
  /** The parts read so far, by their number in the source. */
  private parts = new Map<number, Part>();
  private pending = new Set<number>();
  private failed = new Set<number>();
  /** The parts the view last asked for. */
  private wanted: number[] = [];
  /** The view and a band around it, as of the last frame. */
  private view: Rect | null = null;
  private outline: THREE.LineSegments | null = null;
  private fill: THREE.Mesh | null = null;
  private lineMaterial = new THREE.LineBasicMaterial({
    vertexColors: true,
    transparent: true,
    depthTest: false,
    depthWrite: false,
  });
  // Blended but drawn in the opaque pass, in render order, so the molecules
  // (opaque, later in that order) go over it; a transparent material would
  // be drawn after every opaque one, over the molecules
  private fillMaterial = new THREE.MeshBasicMaterial({
    vertexColors: true,
    transparent: false,
    blending: THREE.CustomBlending,
    blendSrc: THREE.SrcAlphaFactor,
    blendDst: THREE.OneMinusSrcAlphaFactor,
    side: THREE.DoubleSide,
    depthTest: false,
    depthWrite: false,
  });
  private lastKey = "";
  private lastView = "";
  private lastBuild = 0;
  /** What the polygons on screen were built for: they hold as long as the
   * view stays inside it. */
  private built: Rect | null = null;
  /** Parts that have arrived so far. */
  private arrived = 0;
  /** Extent of a typical polygon (data units); 0 until a part is read. */
  private size = 0;
  private shown = 0;
  /** The cell dots' colour attribute (rgb per cell, in table order). */
  private cellColors: () => THREE.BufferAttribute | null = () => null;
  /** The cell dots' border (rgba bytes) and alpha (negative: unselected). */
  private cellAttribute: (
    name: "border" | "alpha",
  ) => THREE.BufferAttribute | null = () => null;
  /** Opacity of the shapes of cells outside the selection. */
  private unselectedAlpha: () => number = () => 1;
  /** The widest view (µm across) in which the shapes are drawn. */
  private showWidthOf: () => number = () => SHAPES_SHOW_WIDTH;

  /** `from`: a loader of every polygon at once, or a source read in parts. */
  constructor(from: (() => Promise<CellPolygons>) | ShapesSource) {
    super();
    // Every polygon at once is one part, read when the layer opens
    let all: Promise<CellPolygons>;

    this.source =
      typeof from === "function"
        ? {
            open: () => (all = from()).then(() => {}),
            partsIn: () => [0],
            loadPart: () => all,
          }
        : from;
    this.applyOpacity();
  }

  protected onAttach(scene: SceneHandle) {
    this.cellColors = scene.cellColors ?? (() => null);
    this.cellAttribute = scene.cellAttribute ?? (() => null);
    this.unselectedAlpha = scene.unselectedShapesAlpha ?? (() => 1);
    this.showWidthOf = scene.shapesShowWidth ?? (() => SHAPES_SHOW_WIDTH);
    this.lastKey = "";
  }

  status(): LayerStatus {
    return {
      phase: this._status,
      progress: this._status === "ready" ? 1 : null,
      drawn: this.root.visible ? this.shown : 0,
      wanted: this.shown,
      resident: this.resident(),
      bytes: 0,
      requests: 0,
      message:
        this._status === "ready" && !this._zoomedIn
          ? `Zoom in to under ${this.showWidth / 1000} mm across to see them.`
          : undefined,
    };
  }

  get visible() {
    return this._visible;
  }
  set visible(v: boolean) {
    this._visible = v;
    this.settingsChanged();
  }
  get mode() {
    return this._mode;
  }
  set mode(m: ShapesMode) {
    this._mode = m;
    this.settingsChanged();
  }
  get opacity() {
    return this._opacity;
  }
  set opacity(o: number) {
    this._opacity = o;
    this.applyOpacity();
    this.settingsChanged();
  }
  /** idle until first drawn, then loading, ready or error. */
  get shapesStatus() {
    return this._status;
  }
  /** Whether the view is narrow enough for polygons to be drawn. */
  /** The widest view (µm across) in which the shapes are drawn. */
  get showWidth() {
    return this.showWidthOf();
  }

  get zoomedIn() {
    return this._zoomedIn;
  }

  dispose() {
    super.dispose();
    this.outline?.geometry.dispose();
    this.fill?.geometry.dispose();
    this.lineMaterial.dispose();
    this.fillMaterial.dispose();
  }

  private settingsChanged() {
    this.lastKey = "";
    this.lastView = "";
    this.onChange?.();
    this.changed();
  }

  private applyOpacity() {
    this.lineMaterial.opacity = this._opacity;
    this.fillMaterial.opacity = this._opacity;
  }

  tick(frame: FrameInfo) {
    if (this.disposed || !this.scene) return;
    const rect = frame.view;
    const zoomedIn = !!rect && rect.maxX - rect.minX <= this.showWidth;

    if (zoomedIn !== this._zoomedIn) {
      this._zoomedIn = zoomedIn;
      this.onChange?.();
      this.changed();
    }
    this.root.visible = this._visible && zoomedIn && this.parts.size > 0;
    if (!this._visible || !zoomedIn || !rect) return;
    this.view = withMargin(rect);
    if (this._status === "idle") this.open();
    if (this._status !== "ready") return;
    const colors = this.cellColors();
    const versionOf = (a: THREE.BufferAttribute | null) =>
      a ? `${idOf(a)}:${a.version}` : "-";
    const viewKey = [
      Math.round(rect.minX / 25),
      Math.round(rect.minY / 25),
      Math.round(rect.maxX / 25),
      Math.round(rect.maxY / 25),
    ].join(",");
    const moved = viewKey !== this.lastView;

    if (moved) {
      this.lastView = viewKey;
      markLayerChanged("shapes");
      this.wanted = this.source.partsIn(this.view);
      for (const part of this.wanted) this.fetch(part);
    }
    // Fewer points per polygon the smaller it is on screen
    const points = pointsFor(this.size / rect.unitsPerPixel);
    const key = [
      this._mode,
      versionOf(colors),
      versionOf(this.cellAttribute("border")),
      versionOf(this.cellAttribute("alpha")),
      this.unselectedAlpha(),
      points,
      this.arrived,
    ].join(",");
    // What is on screen holds while the view stays inside what was built
    const stale =
      key !== this.lastKey || !this.built || !within(rect, this.built);
    const now = performance.now();

    if (stale && now - this.lastBuild > REBUILD_MS) {
      this.lastKey = key;
      this.lastBuild = now;
      this.built = this.view;
      if (!moved) markLayerChanged("shapes");
      this.build(this.view, colors, points);
      this.report();
      this.changed();
    } else if (moved && !stale) {
      this.report();
    }
  }

  /** Tell the test hooks what is drawn, and whether the view is complete. */
  private report() {
    // Settled once every part of the view is drawn (a build is synchronous)
    const settled = this.wanted.every((part) => !this.pending.has(part));

    if (settled || this.shown > 0) {
      markLayerContent("shapes", {
        drawn: this.shown,
        wanted: this.shown,
        resident: this.resident(),
      });
    }
    if (settled) markLayerSettled("shapes");
  }

  private resident() {
    let n = 0;

    for (const part of this.parts.values())
      n += part.polygons.starts.length - 1;

    return n;
  }

  private fail(e: unknown) {
    console.warn("Failed to load cell shapes:", e);
    this._status = "error";
    this.onChange?.();
    this.changed();
  }

  private open() {
    this._status = "loading";
    this.onChange?.();
    this.changed();
    this.source
      .open()
      .then(() => {
        if (this.disposed) return;
        this._status = "ready";
        // The view's parts are asked for at once, not a frame later
        if (this.view) {
          for (const part of this.source.partsIn(this.view)) this.fetch(part);
        }
        this.settingsChanged();
      })
      .catch((e) => this.fail(e));
  }

  private fetch(part: number) {
    if (
      this.parts.has(part) ||
      this.pending.has(part) ||
      this.failed.has(part)
    ) {
      return;
    }
    this.pending.add(part);
    this.source
      .loadPart(part)
      .then((polygons) => {
        if (this.disposed) return;
        this.parts.set(part, {
          polygons,
          grid: gridOf(polygons),
          triangles: new Map(),
          points: 0,
        });
        this.size ||= sizeOf(polygons);
        this.arrived++;
        // Over the limit: the parts the view does not hold go, oldest first
        for (const old of this.parts.keys()) {
          if (this.parts.size <= MAX_PARTS) break;
          if (!this.wanted.includes(old)) this.parts.delete(old);
        }
      })
      .catch((e) => {
        this.failed.add(part);
        // Nothing to draw at all: say so; a part among others is left out
        if (this.parts.size === 0) this.fail(e);
        else console.warn("Failed to load cell shapes:", e);
      })
      .finally(() => {
        this.pending.delete(part);
        if (this.disposed || this._status !== "ready") return;
        // The last part of the view is drawn at once; the ones before it
        // no more often than any other rebuild
        if (this.wanted.every((p) => !this.pending.has(p))) this.lastBuild = 0;
        this.settingsChanged();
      });
  }

  /**
   * Build the polygons in `rect`, from the parts read so far, each with
   * `points` points at most (0: all of them).
   */
  private build(
    rect: Rect,
    colors: THREE.BufferAttribute | null,
    points: number,
  ) {
    const rgb = colors?.array as ArrayLike<number> | undefined;
    const alphas = this.cellAttribute("alpha")?.array as
      | ArrayLike<number>
      | undefined;
    const borders = this.cellAttribute("border")?.array as
      | ArrayLike<number>
      | undefined;
    const faded = this.unselectedAlpha();
    // A cell outside the selection has a negative alpha
    // (visualization-utils.ts); its shape is drawn at the unselected opacity
    const alphaOf = (c: number) =>
      // "Greyed-out alpha" at 0 gives -0, which is not < 0: the sign is read
      alphas && c >= 0 && c < alphas.length && 1 / alphas[c] < 0 ? faded : 1;
    // What is drawn: per part, its polygons in the view
    const shown: Shown[] = [];
    const most = points ? Math.floor(MAX_POINTS / points) : MAX_SHAPES;
    let count = 0;

    for (const number of this.wanted) {
      const part = this.parts.get(number);

      if (!part || count >= most) continue;
      const { cell } = part.polygons;
      const list = inView(part, rect, most - count).filter(
        (p) => alphaOf(cell[p]) > 0,
      );

      count += list.length;
      shown.push({ part, list });
    }
    this.shown = count;
    const colorOf = (c: number, out: number[]) => {
      if (rgb && c >= 0 && c * 3 + 2 < rgb.length) {
        out[0] = asDrawn(rgb[c * 3]);
        out[1] = asDrawn(rgb[c * 3 + 1]);
        out[2] = asDrawn(rgb[c * 3 + 2]);
      } else {
        out[0] = out[1] = out[2] = 0.6;
      }
      out[3] = alphaOf(c);
    };
    // The colour of the cell's border, when it has one (a selection across
    // columns): its outline is drawn in it
    const borderOf = (c: number, out: number[]) => {
      if (!borders || c < 0 || c * 4 + 3 >= borders.length) return false;
      if (borders[c * 4 + 3] === 0) return false;
      out[0] = asDrawn(borders[c * 4] / 255);
      out[1] = asDrawn(borders[c * 4 + 1] / 255);
      out[2] = asDrawn(borders[c * 4 + 2] / 255);
      out[3] = alphaOf(c);

      return true;
    };
    const col = [0, 0, 0, 1];
    /** Outlines of `which`, each in the colour `pick` puts in `col`. */
    const outlines = (which: Shown[], pick: (cell: number) => void) => {
      let edges = 0;

      for (const { part, list } of which) {
        const { starts } = part.polygons;

        for (const p of list) edges += kept(starts[p + 1] - starts[p], points);
      }
      const pos = new Float32Array(edges * 6);
      const clr = new Float32Array(edges * 8);
      let k = 0;

      for (const { part, list } of which) {
        const { coords, starts, cell } = part.polygons;

        for (const p of list) {
          const a = starts[p];
          const n = starts[p + 1] - a;

          const m = kept(n, points);

          pick(cell[p]);
          for (let i = 0; i < m; i++) {
            const v0 = (a + Math.floor((i * n) / m)) * 2;
            const v1 = (a + Math.floor((((i + 1) % m) * n) / m)) * 2;

            pos[k * 6] = coords[v0];
            pos[k * 6 + 1] = coords[v0 + 1];
            pos[k * 6 + 3] = coords[v1];
            pos[k * 6 + 4] = coords[v1 + 1];
            clr.set(col, k * 8);
            clr.set(col, k * 8 + 4);
            k++;
          }
        }
      }

      return { pos, clr };
    };

    if (this._mode === "outline") {
      this.replace(
        null,
        outlines(shown, (c) => {
          if (!borderOf(c, col)) colorOf(c, col);
        }),
      );
    } else {
      let verts = 0;

      for (const { part, list } of shown) {
        const { starts } = part.polygons;

        for (const p of list) verts += kept(starts[p + 1] - starts[p], points);
      }
      const pos = new Float32Array(verts * 3);
      const clr = new Float32Array(verts * 4);
      const index: number[] = [];
      let base = 0;

      for (const { part, list } of shown) {
        const { coords, starts, cell } = part.polygons;

        for (const p of list) {
          const a = starts[p];
          const n = starts[p + 1] - a;
          const k = kept(n, points);

          colorOf(cell[p], col);
          for (let i = 0; i < k; i++) {
            const v = (a + Math.floor((i * n) / k)) * 2;

            pos[(base + i) * 3] = coords[v];
            pos[(base + i) * 3 + 1] = coords[v + 1];
            clr.set(col, (base + i) * 4);
          }
          for (const t of triangulate(part, p, points)) index.push(base + t);
          base += k;
        }
      }
      // Filled in the cell's colour, outlined in its border's
      const bordered = borders
        ? shown
            .map(({ part, list }) => ({
              part,
              list: list.filter((p) => borderOf(part.polygons.cell[p], col)),
            }))
            .filter(({ list }) => list.length > 0)
        : [];

      this.replace(
        { pos, clr, index },
        bordered.length > 0
          ? outlines(bordered, (c) => borderOf(c, col))
          : null,
      );
    }
  }

  private replace(
    fill: { pos: Float32Array; clr: Float32Array; index: number[] } | null,
    outline: { pos: Float32Array; clr: Float32Array } | null,
  ) {
    // Colours are rgba: a shape's alpha is its cell's (selected or not)
    const geometryOf = (pos: Float32Array, clr: Float32Array) => {
      const geometry = new THREE.BufferGeometry();

      geometry.setAttribute("position", new THREE.BufferAttribute(pos, 3));
      geometry.setAttribute("color", new THREE.BufferAttribute(clr, 4));

      return geometry;
    };

    this.outline?.removeFromParent();
    this.outline?.geometry.dispose();
    this.outline = null;
    this.fill?.removeFromParent();
    this.fill?.geometry.dispose();
    this.fill = null;
    if (fill) {
      const geometry = geometryOf(fill.pos, fill.clr);

      geometry.setIndex(fill.index);
      this.fill = new THREE.Mesh(geometry, this.fillMaterial);
      // Above the image, under the molecules and the cell dots
      this.fill.renderOrder = -999.5;
      this.fill.frustumCulled = false;
      this.root.add(this.fill);
    }
    if (outline) {
      this.outline = new THREE.LineSegments(
        geometryOf(outline.pos, outline.clr),
        this.lineMaterial,
      );
      // Over the cell dots
      this.outline.renderOrder = 0.5;
      this.outline.frustumCulled = false;
      this.root.add(this.outline);
    }
  }
}

type Rect = Pick<ViewRect, "minX" | "minY" | "maxX" | "maxY">;

/** Polygons read together, bucketed by position, with their triangles. */
interface Part {
  polygons: CellPolygons;
  grid: { x0: number; y0: number; nx: number; cells: Map<number, number[]> };
  triangles: Map<number, number[]>;
  /** The points per polygon `triangles` was computed with (0: all). */
  points: number;
}

/** Polygons of one part to draw. */
interface Shown {
  part: Part;
  list: number[];
}

/**
 * The view and a band around it: what is built, so that a pan within the
 * band needs nothing rebuilt.
 */
function withMargin(rect: Rect): Rect {
  const margin = (rect.maxX - rect.minX) * 0.3 + GRID;

  return {
    minX: rect.minX - margin,
    minY: rect.minY - margin,
    maxX: rect.maxX + margin,
    maxY: rect.maxY + margin,
  };
}

const within = (a: Rect, b: Rect) =>
  a.minX >= b.minX && a.minY >= b.minY && a.maxX <= b.maxX && a.maxY <= b.maxY;

/**
 * Points drawn per polygon for one that is `px` pixels across (0: all of
 * them). Under a couple of dozen pixels a polygon of a few points cannot be
 * told from the full one.
 */
export function pointsFor(px: number): number {
  if (!(px > 0) || px >= 24) return 0;
  if (px >= 10) return 12;
  if (px >= 5) return 8;

  return 5;
}

/** Points kept of a polygon of `n`, `points` at most (0: all). */
const kept = (n: number, points: number) => (points && n > points ? points : n);

/** Extent of a typical polygon: the median over a sample of them. */
function sizeOf({ coords, starts }: CellPolygons): number {
  const count = starts.length - 1;
  const step = Math.max(1, Math.floor(count / 256));
  const sizes: number[] = [];

  for (let p = 0; p < count; p += step) {
    let x0 = Infinity;
    let y0 = Infinity;
    let x1 = -Infinity;
    let y1 = -Infinity;

    for (let v = starts[p]; v < starts[p + 1]; v++) {
      x0 = Math.min(x0, coords[v * 2]);
      x1 = Math.max(x1, coords[v * 2]);
      y0 = Math.min(y0, coords[v * 2 + 1]);
      y1 = Math.max(y1, coords[v * 2 + 1]);
    }
    if (x1 >= x0) sizes.push(Math.max(x1 - x0, y1 - y0));
  }
  sizes.sort((a, b) => a - b);

  return sizes[sizes.length >> 1] ?? 0;
}

/** Bucket polygons by their first vertex into a GRID-sized index. */
function gridOf({ coords, starts }: CellPolygons): Part["grid"] {
  let x0 = Infinity;
  let y0 = Infinity;
  let x1 = -Infinity;

  for (let i = 0; i < coords.length; i += 2) {
    x0 = Math.min(x0, coords[i]);
    x1 = Math.max(x1, coords[i]);
    y0 = Math.min(y0, coords[i + 1]);
  }
  const nx = Math.max(1, Math.ceil((x1 - x0) / GRID) + 1);
  const cells = new Map<number, number[]>();

  for (let p = 0; p + 1 < starts.length; p++) {
    const v = starts[p] * 2;
    const key =
      Math.floor((coords[v + 1] - y0) / GRID) * nx +
      Math.floor((coords[v] - x0) / GRID);
    let list = cells.get(key);

    if (!list) cells.set(key, (list = []));
    list.push(p);
  }

  return { x0, y0, nx, cells };
}

/** A part's polygons in `rect` (the buckets it meets), `limit` at most. */
function inView({ grid: g }: Part, rect: Rect, limit: number): number[] {
  const gx0 = Math.max(0, Math.floor((rect.minX - g.x0) / GRID));
  const gx1 = Math.min(g.nx - 1, Math.floor((rect.maxX - g.x0) / GRID));
  const gy0 = Math.max(0, Math.floor((rect.minY - g.y0) / GRID));
  const gy1 = Math.floor((rect.maxY - g.y0) / GRID);
  const out: number[] = [];

  for (let gy = gy0; gy <= gy1; gy++) {
    for (let gx = gx0; gx <= gx1; gx++) {
      const list = g.cells.get(gy * g.nx + gx);

      if (!list) continue;
      for (const p of list) {
        out.push(p);
        if (out.length >= limit) return out;
      }
    }
  }

  return out;
}

/**
 * A polygon's triangles as indices into its `points` kept points (0: all),
 * computed once per level of detail.
 */
function triangulate(part: Part, p: number, points: number): number[] {
  if (part.points !== points) {
    part.triangles.clear();
    part.points = points;
  }
  let tri = part.triangles.get(p);

  if (!tri) {
    const { coords, starts } = part.polygons;
    const a = starts[p];
    const n = starts[p + 1] - a;
    const k = kept(n, points);
    const contour: THREE.Vector2[] = [];

    for (let i = 0; i < k; i++) {
      const v = (a + Math.floor((i * n) / k)) * 2;

      contour.push(new THREE.Vector2(coords[v], coords[v + 1]));
    }
    tri = THREE.ShapeUtils.triangulateShape(contour, []).flat();
    part.triangles.set(p, tri);
  }

  return tri;
}

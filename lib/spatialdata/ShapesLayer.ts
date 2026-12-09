import type { CellPolygons } from "./shapes";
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
// Polygons drawn at once, at most.
const MAX_SHAPES = 80_000;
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
 * they would be drawn, and only those in view are built.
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
  private polygons: CellPolygons | null = null;
  private grid: {
    x0: number;
    y0: number;
    nx: number;
    ny: number;
    cells: Map<number, number[]>;
  } | null = null;
  private triangles = new Map<number, number[]>();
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
  private lastBuild = 0;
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

  constructor(private load: () => Promise<CellPolygons>) {
    super();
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
      resident: this.polygons ? this.polygons.starts.length - 1 : 0,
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
    this.root.visible = this._visible && zoomedIn && !!this.polygons;
    if (!this._visible || !zoomedIn || !rect) return;
    if (!this.polygons) {
      if (this._status === "idle") this.fetch();

      return;
    }
    const colors = this.cellColors();
    const versionOf = (a: THREE.BufferAttribute | null) =>
      a ? `${idOf(a)}:${a.version}` : "-";
    const key = [
      Math.round(rect.minX / 25),
      Math.round(rect.minY / 25),
      Math.round(rect.maxX / 25),
      Math.round(rect.maxY / 25),
      this._mode,
      versionOf(colors),
      versionOf(this.cellAttribute("border")),
      versionOf(this.cellAttribute("alpha")),
      this.unselectedAlpha(),
    ].join(",");
    const now = performance.now();

    if (key !== this.lastKey && now - this.lastBuild > REBUILD_MS) {
      this.lastKey = key;
      this.lastBuild = now;
      markLayerChanged("shapes");
      this.build(rect, colors);
      // A build is synchronous: the view is settled as soon as it returns
      markLayerContent("shapes", {
        drawn: this.shown,
        wanted: this.shown,
        resident: this.polygons.starts.length - 1,
      });
      markLayerSettled("shapes");
      this.changed();
    }
  }

  private fetch() {
    this._status = "loading";
    this.onChange?.();
    this.changed();
    this.load()
      .then((p) => {
        if (this.disposed) return;
        this.polygons = p;
        this.index(p);
        this._status = "ready";
        this.settingsChanged();
      })
      .catch((e) => {
        console.warn("Failed to load cell shapes:", e);
        this._status = "error";
        this.onChange?.();
        this.changed();
      });
  }

  /** Bucket polygons by their first vertex into a GRID-sized index. */
  private index({ coords, starts }: CellPolygons) {
    let x0 = Infinity;
    let y0 = Infinity;
    let x1 = -Infinity;
    let y1 = -Infinity;

    for (let i = 0; i < coords.length; i += 2) {
      x0 = Math.min(x0, coords[i]);
      x1 = Math.max(x1, coords[i]);
      y0 = Math.min(y0, coords[i + 1]);
      y1 = Math.max(y1, coords[i + 1]);
    }
    const nx = Math.max(1, Math.ceil((x1 - x0) / GRID) + 1);
    const ny = Math.max(1, Math.ceil((y1 - y0) / GRID) + 1);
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
    this.grid = { x0, y0, nx, ny, cells };
  }

  /** Polygons of the cells in and just around the view. */
  private inView(rect: Rect): number[] {
    const g = this.grid!;
    const margin = (rect.maxX - rect.minX) * 0.15 + GRID;
    const gx0 = Math.max(0, Math.floor((rect.minX - margin - g.x0) / GRID));
    const gx1 = Math.min(
      g.nx - 1,
      Math.floor((rect.maxX + margin - g.x0) / GRID),
    );
    const gy0 = Math.max(0, Math.floor((rect.minY - margin - g.y0) / GRID));
    const gy1 = Math.min(
      g.ny - 1,
      Math.floor((rect.maxY + margin - g.y0) / GRID),
    );
    const out: number[] = [];

    for (let gy = gy0; gy <= gy1; gy++) {
      for (let gx = gx0; gx <= gx1; gx++) {
        const list = g.cells.get(gy * g.nx + gx);

        if (!list) continue;
        for (const p of list) {
          out.push(p);
          if (out.length >= MAX_SHAPES) return out;
        }
      }
    }

    return out;
  }

  private build(rect: Rect, colors: THREE.BufferAttribute | null) {
    const { coords, starts, cell } = this.polygons!;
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
    const alphaOf = (p: number) => {
      const c = cell[p];

      // "Greyed-out alpha" at 0 gives -0, which is not < 0: the sign is read
      return alphas && c >= 0 && c < alphas.length && 1 / alphas[c] < 0
        ? faded
        : 1;
    };
    const shown = this.inView(rect).filter((p) => alphaOf(p) > 0);

    this.shown = shown.length;
    const colorOf = (p: number, out: number[]) => {
      const c = cell[p];

      if (rgb && c >= 0 && c * 3 + 2 < rgb.length) {
        out[0] = asDrawn(rgb[c * 3]);
        out[1] = asDrawn(rgb[c * 3 + 1]);
        out[2] = asDrawn(rgb[c * 3 + 2]);
      } else {
        out[0] = out[1] = out[2] = 0.6;
      }
      out[3] = alphaOf(p);
    };
    // The colour of the cell's border, when it has one (a selection across
    // columns): its outline is drawn in it
    const borderOf = (p: number, out: number[]) => {
      const c = cell[p];

      if (!borders || c < 0 || c * 4 + 3 >= borders.length) return false;
      if (borders[c * 4 + 3] === 0) return false;
      out[0] = asDrawn(borders[c * 4] / 255);
      out[1] = asDrawn(borders[c * 4 + 1] / 255);
      out[2] = asDrawn(borders[c * 4 + 2] / 255);
      out[3] = alphaOf(p);

      return true;
    };
    const col = [0, 0, 0, 1];
    /** Outlines of `which`, each in the colour `pick` puts in `col`. */
    const outlines = (which: number[], pick: (p: number) => void) => {
      let edges = 0;

      for (const p of which) edges += starts[p + 1] - starts[p];
      const pos = new Float32Array(edges * 6);
      const clr = new Float32Array(edges * 8);
      let k = 0;

      for (const p of which) {
        const a = starts[p];
        const n = starts[p + 1] - a;

        pick(p);
        for (let i = 0; i < n; i++) {
          const v0 = (a + i) * 2;
          const v1 = (a + ((i + 1) % n)) * 2;

          pos[k * 6] = coords[v0];
          pos[k * 6 + 1] = coords[v0 + 1];
          pos[k * 6 + 3] = coords[v1];
          pos[k * 6 + 4] = coords[v1 + 1];
          clr.set(col, k * 8);
          clr.set(col, k * 8 + 4);
          k++;
        }
      }

      return { pos, clr };
    };

    if (this._mode === "outline") {
      this.replace(
        null,
        outlines(shown, (p) => {
          if (!borderOf(p, col)) colorOf(p, col);
        }),
      );
    } else {
      let verts = 0;

      for (const p of shown) verts += starts[p + 1] - starts[p];
      const pos = new Float32Array(verts * 3);
      const clr = new Float32Array(verts * 4);
      const index: number[] = [];
      let base = 0;

      for (const p of shown) {
        const a = starts[p];
        const n = starts[p + 1] - a;

        colorOf(p, col);
        for (let i = 0; i < n; i++) {
          pos[(base + i) * 3] = coords[(a + i) * 2];
          pos[(base + i) * 3 + 1] = coords[(a + i) * 2 + 1];
          clr.set(col, (base + i) * 4);
        }
        for (const t of this.triangulate(p)) index.push(base + t);
        base += n;
      }
      // Filled in the cell's colour, outlined in its border's
      const bordered = borders ? shown.filter((p) => borderOf(p, col)) : [];

      this.replace(
        { pos, clr, index },
        bordered.length > 0
          ? outlines(bordered, (p) => borderOf(p, col))
          : null,
      );
    }
  }

  /** A polygon's triangles as local vertex indices, computed once. */
  private triangulate(p: number): number[] {
    let tri = this.triangles.get(p);

    if (!tri) {
      const { coords, starts } = this.polygons!;
      const contour: THREE.Vector2[] = [];

      for (let v = starts[p]; v < starts[p + 1]; v++) {
        contour.push(new THREE.Vector2(coords[v * 2], coords[v * 2 + 1]));
      }
      tri = THREE.ShapeUtils.triangulateShape(contour, []).flat();
      this.triangles.set(p, tri);
    }

    return tri;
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

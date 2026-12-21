import type { ImageLevel, SpatialDataImage } from "./image";
import type {
  FrameInfo,
  LayerBudget,
  LayerStatus,
  SceneHandle,
  ViewRect,
} from "@/lib/scene/contract";

import * as THREE from "three";

import { type Map2, applyMap, invert, linearScale } from "./coordinates";

import { BaseLayer } from "@/lib/scene/BaseLayer";
import { hint } from "@/lib/storage/ElementStore";
import {
  hooksEnabled,
  markLayer,
  markLayerChanged,
  markLayerContent,
  markLayerSettled,
} from "@/lib/utils/test-hooks";

export interface ImageChannel {
  label: string;
  color: string;
  visible: boolean;
  /** Display window: pixel values mapped to black and to full colour. */
  min: number;
  max: number;
  /**
   * The span the controls' sliders cover, when narrowed by hand (else the
   * whole of the data type). Drawing ignores it.
   */
  range?: [number, number];
}

const CHANNEL_COLORS = [
  "#3d7dff",
  "#00e060",
  "#ff40d0",
  "#ffd000",
  "#00e0ff",
  "#ff7030",
];
const RGB_COLORS = ["#ff0000", "#00ff00", "#0000ff"];

/**
 * A colour photograph (an H&E stain): channels labelled r, g, b (as
 * spatialdata-io writes them), or three unlabelled 8-bit channels (no
 * label, or just their index, as spatialdata names them by default). Shown as
 * itself — red, green and blue, all on, the full 0–255 range — not as three
 * fluorescence channels.
 */
export function isRgb(image: SpatialDataImage): boolean {
  const count = image.levels[0].array.shape[0];
  const labels = image.channelLabels.map((l) => l.toLowerCase());
  const named = ["r", "g", "b"].every(
    (c, i) => labels[i] === c || labels[i] === ["red", "green", "blue"][i],
  );
  const unlabelled =
    count === 3 &&
    labels.every((l, i) => !l || l === `channel ${i}` || l === String(i));

  return (
    image.maxValue === 255 &&
    (count === 3 || count === 4) &&
    (named || unlabelled)
  );
}

// Finer levels are skipped while a view would need more tiles than this
// (a tilted 3D camera can see most of the image at once).
const MAX_TILES_PER_VIEW = 12;
const MAX_CONCURRENT_LOADS = 4;
// Texture memory kept for tiles that have scrolled out of view, unless the
// scene's budget (setBudget) says less.
const CACHE_BYTES = 512 * 1024 * 1024;

/**
 * Channels drawn at once. A fragment shader samples one texture per channel
 * it blends, and WebGL 2 guarantees 16 texture units to a fragment shader —
 * all of them this shader's, which samples nothing else. So a 54- or
 * 84-channel CODEX image cannot have a sampler per channel: the visible
 * channels take one of these slots each, and turning one more on turns off
 * the channel turned on longest ago (`setChannel` says which). It was 8,
 * which left a 17-channel merged MERFISH image (two runs, 8 + 9 rounds)
 * unable to show even one run's rounds with the other's.
 */
export const MAX_VISIBLE_CHANNELS = 16;

interface Tile {
  level: number;
  mesh: THREE.Mesh<THREE.BufferGeometry, THREE.ShaderMaterial>;
  chunkX: number;
  chunkY: number;
  /** Bounds in image units (the layer's group carries the placement). */
  x0: number;
  y0: number;
  x1: number;
  y1: number;
  textures: (THREE.DataTexture | null)[];
  loading: boolean[];
  /** Cancels the chunk read in flight, per channel. */
  controllers: (AbortController | null)[];
  lastWanted: number;
}

/**
 * Draws a multiscale image under the cells of a Three.js scene, fetching only
 * the pyramid level and chunks the camera currently looks at.
 *
 * One mesh per chunk; its shader blends the visible channels additively, each
 * through its own colour and display window. The coarsest level stays loaded
 * as a backdrop while finer chunks stream in on top of it.
 */
export class ImageLayer extends BaseLayer {
  readonly kind = "image" as const;
  readonly channels: ImageChannel[];
  readonly maxValue: number;
  /** Float pixels: channels have no fixed range and move in fractions. */
  readonly float: boolean;
  /** The image's name in its store, and the store's images to choose from. */
  readonly name: string;
  readonly siblings: NonNullable<SpatialDataImage["siblings"]>;
  /** A colour photograph (H&E), which can be drawn in grey. */
  readonly rgb: boolean;
  /** Called when channel settings change on their own (auto contrast). */
  onChange?: () => void;
  /**
   * Another image of the store drawn over this one and seen through (H&E
   * over a fluorescence image). It lives and dies with this layer.
   */
  overlay: ImageLayer | null = null;
  /** This layer is another's overlay; and whether that one is shown. */
  private over = false;
  private shown = true;

  /** Image units → the scene; the group's matrix, so tiles stay axis-aligned. */
  readonly placement: Map2;

  private _visible = true;
  private camera!: THREE.PerspectiveCamera;
  private renderer!: THREE.WebGLRenderer;
  private levels: ImageLevel[];
  private tiles = new Map<string, Tile>();
  private blank: THREE.DataTexture;
  /** Scene → image units, and how many scene units one image unit is. */
  private toImage: Map2;
  private unitScale: number;
  /** The channel each shader slot shows (−1: free), and each channel's slot. */
  private slots: number[] = [];
  private slotOf: number[];
  /** When each channel was last turned on (a counter; 0: never), oldest first to give way. */
  private shownAt: number[];
  private clock = 0;
  private sharedUniforms: {
    uColor: { value: THREE.Color[] };
    uWindow: { value: THREE.Vector2[] };
    uOn: { value: boolean[] };
    uGray: { value: boolean };
    uOpacity: { value: number };
  };
  private fragmentShader: string;
  private queue: { tile: Tile; channel: number }[] = [];
  private activeLoads = 0;
  private frame = 0;
  private windowed: boolean[];
  private lastDrawn = 0;
  private lastWanted = 0;

  constructor(image: SpatialDataImage) {
    super();
    this.levels = image.levels;
    this.maxValue = image.maxValue;
    this.float = image.float;
    this.placement = image.placement;
    this.toImage = invert(image.placement);
    this.unitScale = linearScale(image.placement);
    const count = image.levels[0].array.shape[0];
    const rgb = isRgb(image);

    this.name = image.name;
    this.siblings = image.siblings ?? [];
    this.rgb = rgb;
    this.channels = Array.from({ length: count }, (_, i) => ({
      label: image.channelLabels[i] ?? `Channel ${i}`,
      color:
        rgb && i < 3
          ? RGB_COLORS[i]
          : CHANNEL_COLORS[i % CHANNEL_COLORS.length],
      visible: rgb ? i < 3 : i === 0,
      min: 0,
      // A float channel's range comes with its first pixels (loadChannel)
      max: image.float ? 1 : image.maxValue,
      ...(image.float && { range: [0, 1] as [number, number] }),
    }));
    // A photograph keeps its full range; fluorescence is windowed by the data
    this.windowed = this.channels.map((_, i) => rgb && i < 3);
    this.slotOf = this.channels.map(() => -1);
    this.shownAt = this.channels.map((c) => (c.visible ? ++this.clock : 0));

    const perSlot = <T>(make: () => T) =>
      Array.from({ length: MAX_VISIBLE_CHANNELS }, make);

    this.sharedUniforms = {
      uColor: { value: perSlot(() => new THREE.Color()) },
      uWindow: { value: perSlot(() => new THREE.Vector2()) },
      uOn: { value: perSlot(() => false) },
      uGray: { value: false },
      uOpacity: { value: 1 },
    };
    // Sampler arrays can't be indexed by a loop variable in GLSL ES 3, so
    // the per-slot code is written out.
    const slots = Array.from({ length: MAX_VISIBLE_CHANNELS }, (_, i) => i);

    const sampler = image.float ? "sampler2D" : "usampler2D";

    this.fragmentShader = `
      precision highp float;
      precision highp ${sampler};
      ${slots.map((i) => `uniform ${sampler} uTex${i};`).join("\n")}
      uniform vec3 uColor[${MAX_VISIBLE_CHANNELS}];
      uniform vec2 uWindow[${MAX_VISIBLE_CHANNELS}];
      uniform bool uOn[${MAX_VISIBLE_CHANNELS}];
      uniform bool uGray;
      uniform float uOpacity;
      in vec2 vUv;
      out vec4 fragColor;
      void main() {
        vec3 rgb = vec3(0.0);
        ${slots
          .map(
            (i) => `if (uOn[${i}]) {
          float v = float(texture(uTex${i}, vUv).r);
          rgb += uColor[${i}] * clamp((v - uWindow[${i}].x) / max(uWindow[${i}].y - uWindow[${i}].x, ${image.float ? "1e-12" : "1.0"}), 0.0, 1.0);
        }`,
          )
          .join("\n")}
        // Luma (Rec. 601), so the image does not compete with the colours on it
        if (uGray) rgb = vec3(dot(rgb, vec3(0.299, 0.587, 0.114)));
        fragColor = vec4(rgb, uOpacity);
      }`;

    this.blank = this.makeTexture(
      image.float
        ? new Float32Array(1)
        : image.maxValue === 255
          ? new Uint8Array(1)
          : new Uint16Array(1),
      1,
      1,
    );
    this.assignSlots();

    // The placement, as one matrix on the group (x' = a x + b y + tx, …)
    const [b, c] = image.placement.skew ?? [0, 0];
    const [a, d] = image.placement.scale;
    const [tx, ty] = image.placement.offset;

    this.root.matrixAutoUpdate = false;
    this.root.matrix.set(a, b, 0, tx, c, d, 0, ty, 0, 0, 1, 0, 0, 0, 0, 1);
    this.root.matrixWorldNeedsUpdate = true;
    this.root.renderOrder = -1000;
  }

  /**
   * Give every visible channel a shader slot, in channel order, and point
   * each tile's samplers at the right textures. Called when visibility
   * changes; cheap (one uniform per slot per tile).
   */
  private assignSlots() {
    const visible = this.channels
      .map((c, i) => (c.visible ? i : -1))
      .filter((i) => i >= 0)
      .slice(0, MAX_VISIBLE_CHANNELS);

    this.slots = Array.from({ length: MAX_VISIBLE_CHANNELS }, (_, s) =>
      s < visible.length ? visible[s] : -1,
    );
    this.slotOf = this.channels.map(() => -1);
    this.slots.forEach((channel, s) => {
      if (channel >= 0) this.slotOf[channel] = s;
      this.sharedUniforms.uOn.value[s] = channel >= 0;
      if (channel >= 0) {
        this.sharedUniforms.uColor.value[s].set(this.channels[channel].color);
        this.sharedUniforms.uWindow.value[s].set(
          this.channels[channel].min,
          this.channels[channel].max,
        );
      }
    });
    for (const tile of this.tiles.values()) {
      this.slots.forEach((channel, s) => {
        tile.mesh.material.uniforms[`uTex${s}`].value =
          (channel >= 0 && tile.textures[channel]) || this.blank;
      });
    }
  }

  get visible() {
    return this._visible;
  }
  set visible(v: boolean) {
    this._visible = v;
    if (this.overlay) {
      this.overlay.shown = v;
      this.overlay.changed();
    }
    this.changed();
  }

  /** How much of an overlay covers the image under it (0 to 1). */
  get opacity() {
    return this.sharedUniforms.uOpacity.value;
  }
  set opacity(v: number) {
    this.sharedUniforms.uOpacity.value = Math.min(Math.max(v, 0), 1);
    this.changed();
  }

  /** Draw another image over this one (null takes it away). */
  setOverlay(image: SpatialDataImage | null) {
    if (this.disposed) return;
    this.overlay?.dispose();
    this.overlay = null;
    if (image) {
      const over = new ImageLayer(image);

      over.over = true;
      over.shown = this._visible;
      over.sharedUniforms.uOpacity.value = 0.5;
      over.setBudget(this.budget);
      over.subscribe(() => this.changed());
      if (this.scene) over.attach(this.scene);
      this.overlay = over;
    }
    this.changed();
  }

  /** Drawn in grey instead of its own colours. */
  get grayscale() {
    return this.sharedUniforms.uGray.value;
  }
  set grayscale(v: boolean) {
    this.sharedUniforms.uGray.value = v;
    this.changed();
  }

  protected onAttach(scene: SceneHandle) {
    this.camera = scene.camera;
    this.renderer = scene.renderer;
    this.overlay?.attach(scene);
  }

  protected onDetach() {
    this.overlay?.detach();
  }

  status(): LayerStatus {
    const loading =
      this.activeLoads > 0 ||
      this.queue.length > 0 ||
      this.overlay?.status().phase === "loading";

    return {
      phase: loading ? "loading" : "ready",
      progress: this.lastWanted
        ? Math.min(1, this.lastDrawn / this.lastWanted)
        : null,
      drawn: this.lastDrawn,
      wanted: this.lastWanted,
      resident: this.tiles.size,
      residentBytes: this.residentBytes(),
      bytes: 0,
      requests: 0,
    };
  }

  private residentBytes() {
    let total = 0;

    for (const tile of this.tiles.values()) total += bytesOf(tile);

    return total;
  }

  setBudget(budget: LayerBudget) {
    super.setBudget(budget);
    this.overlay?.setBudget(budget);
    this.changed();
  }

  /** Cancel every chunk read, queued or in flight; what arrived stays. */
  abort() {
    this.overlay?.abort();
    for (const { tile, channel } of this.queue) tile.loading[channel] = false;
    this.queue = [];
    for (const tile of this.tiles.values()) {
      tile.controllers.forEach((c, i) => {
        c?.abort();
        tile.controllers[i] = null;
        tile.loading[i] = false;
      });
    }
  }

  /** Whether a channel's window has been set, by the data or by hand. */
  hasWindow(index: number): boolean {
    return this.windowed[index];
  }

  /**
   * Change a channel. Returns the channel turned off to make room when this
   * one was turned on with every slot taken (the one turned on longest ago),
   * or null.
   */
  setChannel(index: number, patch: Partial<ImageChannel>): number | null {
    const wasVisible = this.channels[index].visible;
    const channel = Object.assign(this.channels[index], patch);
    let off: number | null = null;

    if (patch.min !== undefined || patch.max !== undefined) {
      this.windowed[index] = true;
    }
    if (channel.visible && !wasVisible) {
      this.shownAt[index] = ++this.clock;
      // A slot for it: the channel turned on longest ago gives way when all are taken
      const on = this.channels.filter((c) => c.visible);

      if (on.length > MAX_VISIBLE_CHANNELS) {
        for (let i = 0; i < this.channels.length; i++) {
          if (
            i !== index &&
            this.channels[i].visible &&
            (off === null || this.shownAt[i] < this.shownAt[off])
          ) {
            off = i;
          }
        }
        if (off !== null) this.channels[off].visible = false;
      }
    }
    if (channel.visible !== wasVisible) {
      this.assignSlots();
    } else {
      const s = this.slotOf[index];

      if (s >= 0) {
        this.sharedUniforms.uColor.value[s].set(channel.color);
        this.sharedUniforms.uWindow.value[s].set(channel.min, channel.max);
      }
    }
    this.changed();

    return off;
  }

  dispose() {
    this.overlay?.dispose();
    this.overlay = null;
    super.dispose();
    for (const tile of this.tiles.values()) this.disposeTile(tile);
    this.tiles.clear();
    this.blank.dispose();
  }

  tick(frame: FrameInfo) {
    if (this.disposed || !this.scene) return;
    this.update(frame.view);
    this.overlay?.tick(frame);
  }

  /**
   * The scene's view in image units: its corners through the inverse
   * placement, then their box (a rotated view covers a little more).
   */
  private toImageView(view: ViewRect): ViewRect {
    const corners = [
      [view.minX, view.minY],
      [view.maxX, view.minY],
      [view.minX, view.maxY],
      [view.maxX, view.maxY],
    ].map(([x, y]) => applyMap(this.toImage, x, y));

    return {
      minX: Math.min(...corners.map((c) => c[0])),
      minY: Math.min(...corners.map((c) => c[1])),
      maxX: Math.max(...corners.map((c) => c[0])),
      maxY: Math.max(...corners.map((c) => c[1])),
      unitsPerPixel: view.unitsPerPixel / this.unitScale,
    };
  }

  /** Choose the level and chunks for the current view, and show what's loaded. */
  private update(sceneView: ViewRect | null) {
    this.frame++;
    this.root.visible =
      this._visible && this.shown && this.channels.some((c) => c.visible);
    if (!this.root.visible) return;

    const view = sceneView && this.toImageView(sceneView);
    const base = this.levels.length - 1;
    let level = base;

    if (view) {
      // Finest level that is no finer than the screen, within the tile cap
      for (let l = 0; l < base; l++) {
        if (
          this.levels[l].pixelWidth >= view.unitsPerPixel * 0.75 &&
          this.chunksInView(l, view).length <= MAX_TILES_PER_VIEW
        ) {
          level = l;
          break;
        }
      }
    }

    const wanted = new Set<Tile>();

    for (const l of level === base ? [base] : [base, level]) {
      for (const [cx, cy] of this.chunksInView(l, l === base ? null : view)) {
        const tile = this.getTile(l, cx, cy);

        tile.lastWanted = this.frame;
        wanted.add(tile);
        this.channels.forEach((channel, c) => {
          if (channel.visible && !tile.textures[c] && !tile.loading[c]) {
            // One read fills every channel its chunk holds
            for (const k of this.chunkChannels(l, c)) {
              if (this.channels[k].visible && !tile.textures[k]) {
                tile.loading[k] = true;
              }
            }
            this.queue.push({ tile, channel: c });
          }
        });
      }
    }

    // A tile is drawn once every shown channel has arrived. Coarser tiles
    // stay up underneath, so the view refines instead of blanking.
    let drawn = 0;

    for (const tile of this.tiles.values()) {
      tile.mesh.visible =
        tile.level >= level &&
        this.slots.every((c) => c < 0 || tile.textures[c]);
      if (tile.mesh.visible) drawn++;
    }
    const wantedAtLevel = [...wanted].filter((t) => t.level === level).length;

    if (drawn !== this.lastDrawn || wantedAtLevel !== this.lastWanted) {
      this.lastDrawn = drawn;
      this.lastWanted = wantedAtLevel;
      this.changed();
    }

    for (const tile of this.tiles.values()) {
      if (wanted.has(tile)) continue;
      tile.controllers.forEach((c, i) => {
        if (!c) return;
        c.abort();
        tile.controllers[i] = null;
        tile.loading[i] = false;
      });
    }
    this.report(level, wanted);
    this.pump();
    this.evict(wanted);
  }

  private lastWantedKey = "";

  /**
   * The E2E budget hooks (docs/specs/BUDGETS.md): tiles drawn and wanted at
   * the chosen level, first content, a settled view. No-op in production.
   */
  private report(level: number, wanted: Set<Tile>) {
    if (!hooksEnabled() || this.over) return;
    let drawn = 0;

    for (const tile of this.tiles.values()) if (tile.mesh.visible) drawn++;
    const atLevel = [...wanted].filter((t) => t.level === level);
    const key = atLevel
      .map((t) => this.keyOf(t))
      .sort()
      .join("|");

    if (key !== this.lastWantedKey) {
      this.lastWantedKey = key;
      markLayerChanged("image", atLevel.length);
    }
    markLayer("image", {
      drawn,
      wanted: atLevel.length,
      resident: this.tiles.size,
    });
    if (drawn > 0) markLayerContent("image");
    if (atLevel.length > 0 && atLevel.every((t) => t.mesh.visible)) {
      markLayerSettled("image");
    }
  }

  /** Chunk indices [x, y] of a level overlapping the view (all, if null). */
  private chunksInView(
    l: number,
    view: { minX: number; minY: number; maxX: number; maxY: number } | null,
  ): [number, number][] {
    const lv = this.levels[l];
    const nx = Math.ceil(lv.width / lv.chunkWidth);
    const ny = Math.ceil(lv.height / lv.chunkHeight);
    let x0 = 0;
    let y0 = 0;
    let x1 = nx - 1;
    let y1 = ny - 1;

    if (view) {
      // Scene → pixel index of this level (pixel i spans [i - 0.5, i + 0.5])
      const px = (x: number) => (x - lv.originX) / lv.pixelWidth + 0.5;
      const py = (y: number) => (y - lv.originY) / lv.pixelHeight + 0.5;

      x0 = Math.max(0, Math.floor(px(view.minX) / lv.chunkWidth));
      x1 = Math.min(nx - 1, Math.floor(px(view.maxX) / lv.chunkWidth));
      y0 = Math.max(0, Math.floor(py(view.minY) / lv.chunkHeight));
      y1 = Math.min(ny - 1, Math.floor(py(view.maxY) / lv.chunkHeight));
    }

    const out: [number, number][] = [];

    for (let cy = y0; cy <= y1; cy++) {
      for (let cx = x0; cx <= x1; cx++) out.push([cx, cy]);
    }

    return out;
  }

  private getTile(l: number, chunkX: number, chunkY: number): Tile {
    const key = `${l}/${chunkY}/${chunkX}`;
    const existing = this.tiles.get(key);

    if (existing) return existing;

    const lv = this.levels[l];
    const px0 = chunkX * lv.chunkWidth;
    const py0 = chunkY * lv.chunkHeight;
    const w = Math.min(lv.chunkWidth, lv.width - px0);
    const h = Math.min(lv.chunkHeight, lv.height - py0);
    const x0 = lv.originX + (px0 - 0.5) * lv.pixelWidth;
    const y0 = lv.originY + (py0 - 0.5) * lv.pixelHeight;
    const x1 = x0 + w * lv.pixelWidth;
    const y1 = y0 + h * lv.pixelHeight;
    // Edge chunks are stored full-size; only the valid part is mapped.
    const u = w / lv.chunkWidth;
    const v = h / lv.chunkHeight;

    const geometry = new THREE.BufferGeometry();

    geometry.setAttribute(
      "position",
      new THREE.Float32BufferAttribute(
        [x0, y0, 0, x1, y0, 0, x1, y1, 0, x0, y1, 0],
        3,
      ),
    );
    geometry.setAttribute(
      "uv",
      new THREE.Float32BufferAttribute([0, 0, u, 0, u, v, 0, v], 2),
    );
    geometry.setIndex([0, 1, 2, 0, 2, 3]);

    const uniforms: Record<string, THREE.IUniform> = { ...this.sharedUniforms };

    for (let s = 0; s < MAX_VISIBLE_CHANNELS; s++) {
      uniforms[`uTex${s}`] = { value: this.blank };
    }

    const mesh = new THREE.Mesh(
      geometry,
      new THREE.ShaderMaterial({
        glslVersion: THREE.GLSL3,
        uniforms,
        vertexShader: `
          out vec2 vUv;
          void main() {
            vUv = uv;
            gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
          }`,
        fragmentShader: this.fragmentShader,
        side: THREE.DoubleSide,
        depthTest: false,
        depthWrite: false,
        // An overlay is blended once per pixel: its finer tiles are drawn
        // first and mark the stencil, so the coarser ones under them (kept
        // up while finer ones arrive) do not add to it a second time.
        ...(this.over && {
          blending: THREE.CustomBlending,
          blendSrc: THREE.SrcAlphaFactor,
          blendDst: THREE.OneMinusSrcAlphaFactor,
          stencilWrite: true,
          stencilFunc: THREE.NotEqualStencilFunc,
          stencilRef: 1,
          stencilZPass: THREE.ReplaceStencilOp,
        }),
      }),
    );

    // Behind the points, finer levels over coarser ones. An overlay sits
    // between the image under it and the shapes' fill (-999.5).
    mesh.renderOrder = this.over ? -999.9 + l * 0.001 : -1000 - l;
    mesh.visible = false;
    this.root.add(mesh);

    const tile: Tile = {
      level: l,
      mesh,
      chunkX,
      chunkY,
      x0,
      y0,
      x1,
      y1,
      textures: this.channels.map(() => null),
      loading: this.channels.map(() => false),
      controllers: this.channels.map(() => null),
      lastWanted: this.frame,
    };

    this.tiles.set(key, tile);

    return tile;
  }

  /** Start queued chunk loads, skipping any whose tile has left the view. */
  private pump() {
    while (this.activeLoads < MAX_CONCURRENT_LOADS && this.queue.length > 0) {
      const { tile, channel } = this.queue.shift()!;

      // Scrolled away (or the channel was switched off) before its turn
      if (tile.lastWanted < this.frame - 1 || !this.channels[channel].visible) {
        for (const k of this.chunkChannels(tile.level, channel)) {
          tile.loading[k] = false;
        }
        continue;
      }
      this.activeLoads++;
      this.loadChunk(tile, channel)
        .catch((e) => {
          if ((e as Error)?.name !== "AbortError") {
            console.error("[ImageLayer] Failed to load image chunk:", e);
          }
        })
        .finally(() => {
          for (const k of this.chunkChannels(tile.level, channel)) {
            tile.loading[k] = false;
          }
          tile.controllers[channel] = null;
          this.activeLoads--;
        });
    }
  }

  /**
   * The channels stored in the same chunk as `channel` at a level: itself
   * when the image is chunked one channel at a time, all of r, g, b when a
   * chunk holds the three planes (as an H&E image is written).
   */
  private chunkChannels(level: number, channel: number): number[] {
    const per = this.levels[level].array.chunks[0];
    const first = Math.floor(channel / per) * per;
    const end = Math.min(first + per, this.channels.length);

    return Array.from({ length: end - first }, (_, i) => first + i);
  }

  private async loadChunk(tile: Tile, channel: number) {
    const lv = this.levels[tile.level];
    // Coarser levels first: every tile of the coarsest is wanted at once
    const controller = new AbortController();

    tile.controllers[channel] = controller;
    hint(controller.signal, { tag: "image", priority: tile.level });
    const per = lv.array.chunks[0];
    const chunk = await lv.array.getChunk(
      [Math.floor(channel / per), tile.chunkY, tile.chunkX],
      { signal: controller.signal },
    );

    if (this.disposed || !this.tiles.has(this.keyOf(tile))) return;

    const data = chunk.data as Pixels;
    const plane = lv.chunkWidth * lv.chunkHeight;

    // The chunk is (channels, y, x): one plane per channel it holds
    for (const k of this.chunkChannels(tile.level, channel)) {
      if (k !== channel && (!this.channels[k].visible || tile.textures[k])) {
        continue;
      }
      const offset = (k % per) * plane;
      const pixels = data.subarray(offset, offset + plane);

      if (tile.level === this.levels.length - 1 && !this.windowed[k]) {
        this.windowed[k] = true;
        this.setChannel(
          k,
          pixels instanceof Float32Array
            ? floatWindow(pixels, 0.999)
            : { min: 0, max: percentile(pixels, 0.999) },
        );
        this.onChange?.();
      }

      const texture = this.makeTexture(pixels, lv.chunkWidth, lv.chunkHeight);

      tile.textures[k] = texture;
      if (this.slotOf[k] >= 0) {
        tile.mesh.material.uniforms[`uTex${this.slotOf[k]}`].value = texture;
      }
    }
    this.changed();
  }

  private makeTexture(data: Pixels, width: number, height: number) {
    const float = data instanceof Float32Array;
    const is8 = data instanceof Uint8Array;
    const texture = new THREE.DataTexture(
      data,
      width,
      height,
      float ? THREE.RedFormat : THREE.RedIntegerFormat,
      float
        ? THREE.FloatType
        : is8
          ? THREE.UnsignedByteType
          : THREE.UnsignedShortType,
    );

    texture.internalFormat = float ? "R32F" : is8 ? "R8UI" : "R16UI";
    // Integer textures can't be filtered, and floats are drawn the same way
    texture.minFilter = THREE.NearestFilter;
    texture.magFilter = THREE.NearestFilter;
    texture.unpackAlignment = 1;
    texture.needsUpdate = true;

    return texture;
  }

  /** Drop the textures of out-of-view tiles, oldest first, over the budget. */
  private evict(wanted: Set<Tile>) {
    const cap = Math.min(CACHE_BYTES, this.budget.residentBytes);
    let total = this.residentBytes();

    if (total <= cap) return;

    const idle = Array.from(this.tiles.values())
      .filter((t) => !wanted.has(t) && !t.loading.some(Boolean))
      .sort((a, b) => a.lastWanted - b.lastWanted);

    for (const tile of idle) {
      if (total <= cap) break;
      total -= bytesOf(tile);
      this.disposeTile(tile);
      this.tiles.delete(this.keyOf(tile));
    }
  }

  private keyOf(tile: Tile) {
    return `${tile.level}/${tile.chunkY}/${tile.chunkX}`;
  }

  private disposeTile(tile: Tile) {
    this.root.remove(tile.mesh);
    tile.mesh.geometry.dispose();
    tile.mesh.material.dispose();
    for (const texture of tile.textures) texture?.dispose();
  }
}

/** Texture bytes a tile holds. */
function bytesOf(tile: Tile): number {
  return tile.textures.reduce(
    (sum, t) => sum + (t ? (t.image.data as Uint16Array).byteLength : 0),
    0,
  );
}

type Pixels = Uint8Array | Uint16Array | Float32Array;

const round4 = (v: number) => Number(v.toPrecision(4));

/**
 * A float channel's window and sliders' range, from its coarsest level: 0 to
 * the value below which the given fraction of the non-zero pixels fall, on
 * sliders that reach the largest. Kept to four digits, as they go in links.
 */
export function floatWindow(
  data: Float32Array,
  fraction: number,
): { min: number; max: number; range: [number, number] } {
  const values = data.filter((v) => v > 0 && Number.isFinite(v)).sort();

  if (values.length === 0) return { min: 0, max: 1, range: [0, 1] };
  const max = round4(
    values[Math.min(values.length - 1, Math.floor(values.length * fraction))],
  );

  return {
    min: 0,
    max,
    range: [0, Math.max(max, round4(values[values.length - 1]))],
  };
}

/** Value below which the given fraction of the non-zero pixels fall. */
function percentile(data: Uint8Array | Uint16Array, fraction: number): number {
  const histogram = new Uint32Array(65536);
  let count = 0;

  for (let i = 0; i < data.length; i++) {
    if (data[i] > 0) {
      histogram[data[i]]++;
      count++;
    }
  }

  let seen = 0;

  for (let v = 1; v < histogram.length; v++) {
    seen += histogram[v];
    if (seen >= count * fraction) return v;
  }

  return 1;
}

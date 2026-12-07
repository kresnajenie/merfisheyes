/**
 * SpatialData table adapter
 *
 * Reads the AnnData table of a SpatialData zarr store (`tables/<name>`) with
 * zarrita, straight from the store as written — nothing is converted.
 *
 * Lazy gene expression access works for **dense** and **CSC** X matrices
 * (column slicing on CSC is O(nnz_gene)). A **CSR** X with a CSC copy in
 * `layers/` (e.g. `layers/X_csc`) reads genes from that copy; a CSR X with no
 * such copy is scanned in full for every gene.
 *
 * Cell columns the store doesn't have (e.g. Leiden clusters) and their
 * precomputed DE stats are read from an `annotations/` folder beside the
 * store, written by scripts/spatialdata_cluster.py.
 *
 * Store-agnostic: takes any zarrita `AsyncReadable` + a list of all keys in
 * the store. The key list is used to enumerate `obs`/`obsm`/`var` children
 * since `AsyncReadable` has no LIST operation.
 */
import type { SpatialDataStore } from "./store";

// Zarr v3 string arrays need a newer zarrita than the one the h5ad-zarr
// path is pinned to.
import * as zarr from "zarrita-v3";

import { columnPalette, compareLabels } from "../utils/color-palette";
import { type DeStats, parseDeStatsBuffer } from "../utils/de-stats";
import { isCategorical as detectCategorical } from "../utils/column-type-detection";

import { CONVENTIONS, POSITION_COLUMNS } from "./conventions";
import { defaultTableName } from "./store";

export type XFormat = "dense" | "csr" | "csc" | "missing";

/** Where a table keeps its DE stats (scripts/de_stats.py). */
const DE_MEAN = "de_mean__";
const DE_PCT = "de_pct__";

interface ClusterColumn {
  column: string;
  type: "categorical" | "numerical";
  values: any[];
  valueIndices?: Uint16Array | Uint32Array;
  palette: Record<string, string> | null;
  uniqueValues?: string[];
}

/**
 * One column of per-cell values as the viewer holds it: categorical or
 * numerical (the same detection the readers use), the sorted distinct
 * values, an index per cell, and a palette for categories. The one builder
 * for a column read from a store and one an agent adds to an open view
 * (lib/agent/view-commands.ts, `add_column`).
 */
export function clusterColumnFrom(
  columnName: string,
  values: string[],
  storedColours?: Parameters<typeof columnPalette>[1],
): ClusterColumn {
  const isCategorical = detectCategorical(values, columnName);
  const seen = new Set<string>();
  const uniqueValues: string[] = [];

  for (const v of values)
    if (!seen.has(v)) {
      seen.add(v);
      uniqueValues.push(v);
    }
  uniqueValues.sort(compareLabels);
  const at = new Map(uniqueValues.map((v, i) => [v, i]));
  const IndexArray = uniqueValues.length <= 65535 ? Uint16Array : Uint32Array;
  const valueIndices = new IndexArray(values.length);

  for (let i = 0; i < values.length; i++) valueIndices[i] = at.get(values[i])!;

  return {
    column: columnName,
    type: isCategorical ? "categorical" : "numerical",
    values: [],
    valueIndices,
    palette: isCategorical
      ? columnPalette(uniqueValues, storedColours)
      : null,
    uniqueValues,
  };
}

export class SpatialDataTableAdapter {
  // Routing signal used by umap-panel / visualization-panel / load-cluster-column /
  // sync hooks: "local" means "call this adapter on the main thread, don't ship
  // to the S3 worker." Both FileMap-backed and S3-backed zarr adapters use
  // this signal — the call-site routing only needs to know "is this S3
  // chunked or not?", and zarr (whether local or S3) is "not S3 chunked."
  readonly mode = "local" as const;

  store: SpatialDataStore["store"];
  // Keys under the AnnData root, relative to it
  storeKeys: string[];
  // Path of the table inside the store: "tables/<name>/"
  tablePrefix = "";
  private root: zarr.Group<zarr.Readable> | null = null;
  // Where gene expression is read from: X, or a CSC layer when X is CSR
  private expr: zarr.Array<zarr.DataType, zarr.Readable> | SparseMatrix | null =
    null;
  private indptr: ArrayLike<number | bigint> | null = null;

  numCells = 0;
  numGenes = 0;
  spatialDimensions = 2;
  xFormat: XFormat = "missing";

  // Enumerated up front from `storeKeys` so we don't need group.keys()
  obsColumns: string[] = [];
  obsmKeys: string[] = [];
  varColumns: string[] = [];
  unsKeys: string[] = [];

  // Names + types for cluster columns (filtered subset of obsColumns)
  clusterColumnNames: string[] = [];
  clusterColumnTypes: Record<string, string> = {};

  // Cached gene list
  private genes: string[] | null = null;

  // Cache for lazy gene queries (dense/CSC path)
  // Promises, so two asks for one gene share the read
  private geneExprCache = new Map<string, Promise<number[] | null>>();

  // Columns whose DE stats the table itself carries: varm/de_mean__<column>
  // and varm/de_pct__<column> (scripts/de_stats.py)
  private deInTable: string[] = [];

  // annotations/annotations.json from beside the store, if there is one
  private annotations: {
    columns: Record<string, { categories: string[] }>;
    de_stats: string[];
  } | null = null;

  constructor(
    store: SpatialDataStore["store"],
    storeKeys: string[],
    private sidecar?: SpatialDataStore["sidecar"],
  ) {
    this.store = store;
    this.storeKeys = storeKeys;
  }

  /**
   * Open the table, detect X format, enumerate top-level obs/obsm/var columns.
   * Does NOT eagerly read column values — caller picks what to load.
   */
  async initialize(
    onProgress?: (progress: number, message: string) => Promise<void> | void,
  ) {
    await onProgress?.(15, "Opening zarr store...");

    const storeRoot = await zarr.open.v3(this.store as zarr.Readable, {
      kind: "group",
    });

    this.tablePrefix = spatialDataTablePrefix(storeRoot.attrs, this.storeKeys);
    this.storeKeys = this.storeKeys
      .filter((k) => k.startsWith(this.tablePrefix))
      .map((k) => k.slice(this.tablePrefix.length));
    this.root = await zarr.open.v3(storeRoot.resolve(this.tablePrefix), {
      kind: "group",
    });

    await onProgress?.(25, "Reading dataset shape...");

    // Detect X format and shape
    const x = hasNode(this.storeKeys, "X") ? await this.openMatrix("X") : null;

    if (!x) {
      this.xFormat = "missing";
    } else {
      this.expr = x;
      this.xFormat = "format" in x ? x.format : "dense";
      this.numCells = x.shape[0];
      this.numGenes = x.shape[1];
    }

    // A CSR X can't be sliced by gene; use a CSC copy from layers/ if present.
    // The tiling manifest names one that the key list may not include (it is
    // written after the store's metadata is consolidated).
    if (this.xFormat === "csr") {
      const hinted = (storeRoot.attrs.spatial_tiling as any)?.spatialdata
        ?.expression_index?.csc?.layer;
      const layers = new Set(enumerateChildArrays(this.storeKeys, "layers"));

      if (hinted) layers.add(hinted);

      for (const layer of layers) {
        const m = await this.openMatrix(`layers/${layer}`).catch(() => null);

        if (
          m &&
          "format" in m &&
          m.format === "csc" &&
          m.shape[0] === this.numCells &&
          m.shape[1] === this.numGenes
        ) {
          this.expr = m;
          this.xFormat = "csc";
          break;
        }
      }
    }

    await onProgress?.(35, "Enumerating obs / obsm / var columns...");

    this.obsColumns = enumerateChildArrays(this.storeKeys, "obs");
    this.unsKeys = enumerateChildArrays(this.storeKeys, "uns");
    this.obsmKeys = enumerateChildArrays(this.storeKeys, "obsm");
    this.varColumns = enumerateChildArrays(this.storeKeys, "var");
    const varm = enumerateChildArrays(this.storeKeys, "varm");

    this.deInTable = varm
      .filter((k) => k.startsWith(DE_MEAN))
      .map((k) => k.slice(DE_MEAN.length))
      .filter((column) => varm.includes(`${DE_PCT}${column}`));

    // Spatial dimensions: derive from obsm/spatial or obsm/X_spatial shape if present
    const spatialKey = this.obsmKeys.includes("X_spatial")
      ? "X_spatial"
      : this.obsmKeys.includes("spatial")
        ? "spatial"
        : null;

    if (spatialKey) {
      try {
        const arr = await this.openArray(`obsm/${spatialKey}`);
        const shape = arr.shape;

        if (shape && shape.length === 2) {
          this.spatialDimensions = shape[1] >= 3 ? 3 : 2;
        }
      } catch {
        // fall back to default 2
      }
    }

    // Build cluster column metadata (filter out the cell index — `_index`,
    // or whatever the obs frame names it, `index` in a MALDI table — and
    // the SpatialData join keys, which identify cells rather than annotate
    // them)
    const obsIndex = await zarr.open
      .v3(this.root.resolve("obs"), { kind: "group" })
      .then((g) => g.attrs._index)
      .catch(() => null);

    this.obsIndexName = typeof obsIndex === "string" ? obsIndex : null;
    const notColumns = [
      this.root.attrs.instance_key,
      this.root.attrs.region_key,
      obsIndex,
    ];

    // A cell's position is what is drawn, never a colour (conventions.json,
    // positionColumns; the browser preview leaves the same columns out)
    this.clusterColumnNames = this.obsColumns.filter(
      (k) =>
        !k.startsWith("_") &&
        k !== "_index" &&
        !notColumns.includes(k) &&
        !POSITION_COLUMNS.has(k),
    );
    // Type detection happens on-demand in loadClusters; default everything to
    // "categorical" pre-load so the picker can show them.
    for (const c of this.clusterColumnNames) {
      this.clusterColumnTypes[c] = "categorical";
    }
    // A column stored as floating-point numbers is a continuous one: known
    // from its metadata alone, so it can be offered as such before it is
    // read. (Reading it still decides; whole numbers may be cluster ids and
    // are told apart only then.)
    await Promise.all(
      this.clusterColumnNames.map(async (c) => {
        const node = await zarr.open
          .v3(this.root!.resolve(`obs/${c}`))
          .catch(() => null);

        if (
          node instanceof zarr.Array &&
          String(node.dtype).startsWith("float")
        ) {
          this.clusterColumnTypes[c] = "numerical";
        }
      }),
    );

    const index = await this.sidecar?.get("/annotations/annotations.json");

    if (index) {
      this.annotations = JSON.parse(new TextDecoder().decode(index));
      for (const c of Object.keys(this.annotations!.columns)) {
        this.clusterColumnNames.push(c);
        this.clusterColumnTypes[c] = "categorical";
      }
    }

    await onProgress?.(45, "Initialization complete");
  }

  /** Whether the table carries its cells' coordinates (`obsm/spatial`). */
  hasSpatialCoordinates(): boolean {
    return (
      this.obsmKeys.includes("X_spatial") || this.obsmKeys.includes("spatial")
    );
  }

  /**
   * Read spatial coordinates as a flat Float32Array (numCells × dims, row-major).
   */
  async loadSpatialCoordinates(): Promise<{
    coordinates: Float32Array;
    dimensions: number;
  }> {
    if (!this.root) throw new Error("Adapter not initialized");

    const key = this.obsmKeys.includes("X_spatial")
      ? "X_spatial"
      : this.obsmKeys.includes("spatial")
        ? "spatial"
        : null;

    if (!key) {
      throw new Error(
        "No spatial coordinates found in zarr (looked for obsm/X_spatial and obsm/spatial)",
      );
    }

    const arr = await this.openArray(`obsm/${key}`);
    const chunk = await zarr.get(arr, [null, null]);
    const shape = (chunk as any).shape as number[];
    const numRows = shape[0];
    const dims = shape[1];
    const out = new Float32Array(numRows * Math.min(dims, 3));
    const data = (chunk as any).data as ArrayLike<number>;
    const outDims = Math.min(dims, 3);

    for (let i = 0; i < numRows; i++) {
      for (let d = 0; d < outDims; d++) {
        out[i * outDims + d] = Number(data[i * dims + d]);
      }
    }

    this.spatialDimensions = outDims >= 3 ? 3 : 2;

    return { coordinates: out, dimensions: this.spatialDimensions };
  }

  /**
   * Read the feature list: the column `var`'s `_index` attribute names (the
   * dataframe's index, `_index` by default; `formula_adduct` in a MALDI
   * store, `gene` in a CosMx one), else var/_index, var/gene, var/genes.
   */
  async loadGenes(): Promise<string[]> {
    if (this.genes) return this.genes;
    if (!this.root) throw new Error("Adapter not initialized");

    const named = await zarr.open
      .v3(this.root.resolve("var"), { kind: "group" })
      .then((g) => g.attrs._index)
      .catch(() => null);
    const candidates = [
      ...(typeof named === "string" ? [named] : []),
      ...CONVENTIONS.tables.featureIndexColumns,
    ];

    for (const candidate of candidates) {
      if (!this.varColumns.includes(candidate)) continue;
      try {
        const list = await this.readColumn(`var/${candidate}`);

        if (list.length > 0) {
          this.genes = list;

          return list;
        }
      } catch (e) {
        console.warn(
          `[SpatialDataTableAdapter] Failed to read var/${candidate}:`,
          e,
        );
      }
    }

    throw new Error(
      `No feature list found in var (looked for ${candidates.join(", ")})`,
    );
  }

  /**
   * Read one or more obs columns and build ClusterColumn entries with
   * indexed values + palette.
   */
  /** The obs frame's index column (cell ids), when it names one. */
  private obsIndexName: string | null = null;

  /** Each cell's id (the obs index), in cell order — for joining values
   * computed elsewhere to the cells (an agent's results, pillar D4). */
  async loadCellIds(): Promise<string[] | null> {
    if (!this.root || !this.obsIndexName) return null;

    return this.readColumn(`obs/${this.obsIndexName}`).catch(() => null);
  }

  async loadClusters(columns: string[]): Promise<ClusterColumn[]> {
    if (!this.root) throw new Error("Adapter not initialized");
    const out: ClusterColumn[] = [];

    for (const columnName of columns) {
      const annotated = this.annotations?.columns[columnName];

      if (!annotated && !this.obsColumns.includes(columnName)) continue;
      try {
        const values = annotated
          ? await this.readAnnotation(columnName, annotated.categories)
          : await this.readColumn(`obs/${columnName}`);

        out.push(
          clusterColumnFrom(
            columnName,
            values,
            await this.storedColours(columnName),
          ),
        );
        this.clusterColumnTypes[columnName] = out[out.length - 1].type as
          | "categorical"
          | "numerical";
      } catch (e) {
        console.warn(
          `[SpatialDataTableAdapter] Failed to load cluster column "${columnName}":`,
          e,
        );
      }
    }

    return out;
  }

  /**
   * Read one embedding (e.g. "umap" or "X_umap") on demand.
   * Return shape matches ChunkedDataAdapter.loadEmbedding so callers
   * (umap-panel, etc.) can destructure `{ name, data }`.
   */
  async loadEmbedding(
    name: string,
  ): Promise<{ name: string; data: number[][] } | null> {
    if (!this.root) throw new Error("Adapter not initialized");

    const exact = this.obsmKeys.includes(name) ? name : null;
    const prefixed = this.obsmKeys.includes(`X_${name}`) ? `X_${name}` : null;
    const key = exact ?? prefixed;

    if (!key) return null;

    // Strip the "X_" prefix in the returned name so it matches the convention
    // the rest of the app uses (dataset.embeddings keyed by "umap", not "X_umap").
    const returnedName = key.startsWith("X_") ? key.slice(2) : key;

    const arr = await this.openArray(`obsm/${key}`);
    const chunk = await zarr.get(arr, [null, null]);
    const shape = (chunk as any).shape as number[];
    const data = (chunk as any).data as ArrayLike<number>;
    const rows = shape[0];
    const cols = Math.min(shape[1], 3);
    const out: number[][] = new Array(rows);

    for (let i = 0; i < rows; i++) {
      const row = new Array(cols);

      for (let j = 0; j < cols; j++) {
        row[j] = Number(data[i * shape[1] + j]);
      }
      out[i] = row;
    }

    return { name: returnedName, data: out };
  }

  /**
   * Lazy per-gene fetch. Cheap for **dense** and **CSC**; a **CSR** matrix
   * with no CSC layer is scanned in full, so densify it up-front instead.
   */
  async fetchGeneExpression(geneName: string): Promise<number[] | null> {
    if (!this.expr) return null;

    const cached = this.geneExprCache.get(geneName);

    if (cached) return cached;
    const p = this.readGeneExpression(geneName);

    this.geneExprCache.set(geneName, p);
    p.catch(() => this.geneExprCache.delete(geneName));

    return p;
  }

  private async readGeneExpression(geneName: string): Promise<number[] | null> {
    const expr = this.expr;

    if (!expr) return null;
    const genes = await this.loadGenes();
    const geneIndex = genes.indexOf(geneName);

    if (geneIndex < 0) return null;

    const result: number[] = new Array(this.numCells).fill(0);

    if (!("format" in expr)) {
      const chunk = await zarr.get(expr, [null, geneIndex]);
      const data = (chunk as any).data as ArrayLike<number>;

      for (let i = 0; i < data.length; i++) result[i] = Number(data[i]);
    } else {
      if (!this.indptr) {
        this.indptr = (await zarr.get(expr.indptr, [null])).data as ArrayLike<
          number | bigint
        >;
      }
      const indptr = this.indptr;

      if (expr.format === "csc") {
        const start = Number(indptr[geneIndex]);
        const stop = Number(indptr[geneIndex + 1]);

        if (stop > start) {
          const sel = [zarr.slice(start, stop)];
          const [rows, values] = await Promise.all([
            zarr.get(expr.indices, sel),
            zarr.get(expr.data, sel),
          ]);
          const r = rows.data as ArrayLike<number | bigint>;
          const v = values.data as ArrayLike<number | bigint>;

          for (let k = 0; k < r.length; k++)
            result[Number(r[k])] = Number(v[k]);
        }
      } else {
        console.warn(
          "[SpatialDataTableAdapter] fetchGeneExpression called on CSR X — this will scan the full matrix. Densify CSR up-front instead.",
        );
        const [cols, values] = await Promise.all([
          zarr.get(expr.indices, [null]),
          zarr.get(expr.data, [null]),
        ]);
        const c = cols.data as ArrayLike<number | bigint>;
        const v = values.data as ArrayLike<number | bigint>;

        for (let row = 0; row < this.numCells; row++) {
          const stop = Number(indptr[row + 1]);

          for (let k = Number(indptr[row]); k < stop; k++) {
            if (Number(c[k]) === geneIndex) result[row] = Number(v[k]);
          }
        }
      }
    }

    return result;
  }

  fetchFullMatrix(): null {
    return null;
  }

  /**
   * For interface parity with ChunkedDataAdapter.
   * `matrix` arg is unused; we go through fetchGeneExpression's cache path.
   */
  async fetchColumn(_matrix: any, geneIndex: number): Promise<number[]> {
    const genes = await this.loadGenes();
    const gene = genes[geneIndex];

    if (!gene) throw new Error(`Gene index ${geneIndex} out of range`);
    const result = await this.fetchGeneExpression(gene);

    if (!result) throw new Error(`Failed to fetch expression for ${gene}`);

    return result;
  }

  private openArray(path: string) {
    return zarr.open.v3(this.root!.resolve(path), { kind: "array" });
  }

  /** Open X or a layer: a dense array, or a csr/csc group. */
  private async openMatrix(
    path: string,
  ): Promise<zarr.Array<zarr.DataType, zarr.Readable> | SparseMatrix> {
    const node = await zarr.open.v3(this.root!.resolve(path));

    if (node instanceof zarr.Array) return node;

    const [indptr, indices, data] = await Promise.all(
      ["indptr", "indices", "data"].map((k) =>
        zarr.open.v3(node.resolve(k), { kind: "array" }),
      ),
    );

    return {
      format: String(node.attrs["encoding-type"]).startsWith("csc")
        ? "csc"
        : "csr",
      shape: (node.attrs.shape ?? node.attrs.h5sparse_shape) as number[],
      indptr,
      indices,
      data,
    };
  }

  /**
   * Read a dataframe column (`obs/<name>`, `var/<name>`) as strings,
   * resolving categoricals to their labels.
   */
  /**
   * Each cell's instance id (the table's `instance_key` column, e.g.
   * `cell_id`), in table order — what links a cell to its shapes. Null when
   * the table names none.
   */
  async readInstanceIds(): Promise<string[] | null> {
    const key = this.instanceKey;

    if (!key) return null;

    return this.readColumn(`obs/${key}`).catch(() => null);
  }

  /** The obs column the table's `instance_key` names, if any. */
  get instanceKey(): string | null {
    const key = this.root?.attrs.instance_key;

    return typeof key === "string" && key ? key : null;
  }

  private async readColumn(path: string): Promise<string[]> {
    const node = await zarr.open.v3(this.root!.resolve(path));

    if (
      node instanceof zarr.Array ||
      String(node.attrs["encoding-type"]).startsWith("nullable-")
    ) {
      return this.readValues(node);
    }

    const [codes, labels] = await Promise.all([
      zarr.open
        .v3(node.resolve("codes"), { kind: "array" })
        .then((arr) => zarr.get(arr, [null])),
      zarr.open.v3(node.resolve("categories")).then((n) => this.readValues(n)),
    ]);
    const c = codes.data as ArrayLike<number | bigint>;
    const out: string[] = new Array(c.length);

    // Code -1 marks a missing value
    for (let i = 0; i < c.length; i++) out[i] = labels[Number(c[i])] ?? "";

    return out;
  }

  /**
   * The values of an array, or of one of anndata's nullable arrays (strings,
   * integers, booleans): a group of `values` and a `mask` that is true where
   * the value is missing. Missing values read as "".
   */
  private async readValues(
    node: zarr.Array<zarr.DataType, zarr.Readable> | zarr.Group<zarr.Readable>,
  ): Promise<string[]> {
    if (node instanceof zarr.Array) {
      return arrayToStringArray((await zarr.get(node, [null])).data);
    }

    const [values, mask] = await Promise.all(
      ["values", "mask"].map((k) =>
        zarr.open
          .v3(node.resolve(k), { kind: "array" })
          .then((arr) => zarr.get(arr, [null])),
      ),
    );
    const out = arrayToStringArray(values.data);
    // zarrita hands back booleans as a BoolArray (read with get), not a plain
    // indexable array
    const missing = mask.data as any;

    for (let i = 0; i < out.length; i++) {
      if (typeof missing.get === "function" ? missing.get(i) : missing[i]) {
        out[i] = "";
      }
    }

    return out;
  }

  /**
   * The colours the table stores for a column (scanpy's
   * `uns[<column>_colors]`) and the column's stored category order, which
   * they follow; null when it stores none.
   */
  private async storedColours(
    column: string,
  ): Promise<{ colors: string[]; categories: string[] | null } | null> {
    if (!this.unsKeys.includes(`${column}_colors`)) return null;
    try {
      const colors = await this.readValues(
        await zarr.open.v3(this.root!.resolve(`uns/${column}_colors`)),
      );
      const categories = await zarr.open
        .v3(this.root!.resolve(`obs/${column}/categories`))
        .then((n) => this.readValues(n))
        .catch(() => null);

      return { colors, categories };
    } catch {
      return null;
    }
  }

  /** A column of annotations/: a uint16 category code per cell. */
  private async readAnnotation(
    column: string,
    categories: string[],
  ): Promise<string[]> {
    const bytes = await this.sidecar!.get(`/annotations/${column}.bin`);

    if (!bytes) throw new Error(`annotations/${column}.bin is missing`);
    const codes = new Uint16Array(
      bytes.buffer,
      bytes.byteOffset,
      bytes.byteLength / 2,
    );

    return Array.from(codes, (code) => categories[code]);
  }

  /**
   * Columns with precomputed DE stats: in the table (varm / uns), or in an
   * annotations/de/ folder beside the store (written before they moved in).
   */
  getAvailableDeStatsColumns(): string[] {
    return Array.from(
      new Set([...this.deInTable, ...(this.annotations?.de_stats ?? [])]),
    );
  }

  async loadDeStats(column: string, genes: string[]): Promise<DeStats | null> {
    if (this.deInTable.includes(column)) return this.loadTableDeStats(column);
    if (!this.getAvailableDeStatsColumns().includes(column)) return null;

    const gz = await this.sidecar!.get(`/annotations/de/${column}.bin.gz`);

    if (!gz) return null;
    const buffer = await new Response(
      new Blob([gz]).stream().pipeThrough(new DecompressionStream("gzip")),
    ).arrayBuffer();

    return parseDeStatsBuffer(buffer, column, genes);
  }

  /**
   * DE stats kept in the table: genes × categories means and fractions in
   * varm, the categories and their cell counts in uns/merfisheyes_de.
   */
  private async loadTableDeStats(column: string): Promise<DeStats | null> {
    const record = `uns/merfisheyes_de/${column}`;
    const [mean, pct, celltypes, counts] = await Promise.all([
      this.openArray(`varm/${DE_MEAN}${column}`).then((a) => zarr.get(a)),
      this.openArray(`varm/${DE_PCT}${column}`).then((a) => zarr.get(a)),
      zarr.open
        .v3(this.root!.resolve(`${record}/categories`))
        .then((node) => this.readValues(node)),
      this.openArray(`${record}/cell_counts`).then((a) => zarr.get(a)),
    ]);
    const genes = await this.loadGenes();

    if (mean.shape[0] !== genes.length || mean.shape[1] !== celltypes.length) {
      console.warn(
        `[SpatialDataTableAdapter] varm/${DE_MEAN}${column} is ${mean.shape.join(" × ")}, expected ${genes.length} × ${celltypes.length}`,
      );

      return null;
    }

    return {
      column,
      celltypes,
      cellCounts: Array.from(counts.data as ArrayLike<number | bigint>, Number),
      genes,
      // Row-major genes × categories: index g * C + c, as DeStats has it
      means: Float32Array.from(mean.data as ArrayLike<number>),
      pctExpressing: Float32Array.from(pct.data as ArrayLike<number>),
    };
  }

  getClusterColumnInfo(): { names: string[]; types: Record<string, string> } {
    return {
      names: this.clusterColumnNames,
      types: { ...this.clusterColumnTypes },
    };
  }

  getDatasetInfo() {
    const availableEmbeddings = this.obsmKeys
      .filter((k) => k !== "X_spatial" && k !== "spatial")
      .map((k) => (k.startsWith("X_") ? k.slice(2) : k));

    return {
      id: undefined as string | undefined,
      name: undefined as string | undefined,
      type: "h5ad-zarr",
      numCells: this.numCells,
      numGenes: this.numGenes,
      spatialDimensions: this.spatialDimensions,
      availableEmbeddings,
      clusterCount: this.clusterColumnNames.length,
      normalized: false,
      xFormat: this.xFormat,
    };
  }
}

interface SparseMatrix {
  format: "csr" | "csc";
  shape: number[];
  indptr: zarr.Array<zarr.DataType, zarr.Readable>;
  indices: zarr.Array<zarr.DataType, zarr.Readable>;
  data: zarr.Array<zarr.DataType, zarr.Readable>;
}

/** The path of the store's table (`tables/<name>/`). */
function spatialDataTablePrefix(
  rootAttrs: Record<string, any>,
  storeKeys: string[],
): string {
  if (!rootAttrs.spatialdata_attrs) {
    throw new Error(
      "Not a SpatialData store (no spatialdata_attrs at the root)",
    );
  }

  const tables = enumerateChildArrays(storeKeys, "tables");

  if (tables.length === 0) {
    throw new Error("SpatialData store has no table under tables/");
  }

  return `tables/${defaultTableName(rootAttrs, tables)}/`;
}

function hasNode(storeKeys: string[], path: string): boolean {
  return storeKeys.some((k) => k.startsWith(`${path}/`));
}

/**
 * Enumerate immediate child names under a top-level zarr group prefix by
 * inspecting which keys in the store start with `${prefix}/...`.
 *
 * A child is considered an array/group if any of its keys looks like
 * `<prefix>/<child>/.zarray`, `.zgroup`, or `zarr.json`.
 */
function enumerateChildArrays(storeKeys: string[], prefix: string): string[] {
  const found = new Set<string>();
  const markers = [".zarray", ".zgroup", "zarr.json"];

  for (const key of storeKeys) {
    if (!key.startsWith(`${prefix}/`)) continue;
    const rest = key.slice(prefix.length + 1);
    const parts = rest.split("/");

    if (parts.length < 2) continue;
    const child = parts[0];
    const last = parts[parts.length - 1];

    if (markers.includes(last)) {
      // We only mark when the marker is at depth-1 (direct child) or deeper
      // (the deeper case still implies the child group exists).
      found.add(child);
    }
  }

  return Array.from(found).sort();
}

/**
 * A value as a label. Booleans read as pandas prints them, True / False —
 * the labels the browser preview gives them too, so a column keeps its
 * labels (and colours) when it is saved.
 */
function label(value: unknown): string {
  if (typeof value === "boolean") return value ? "True" : "False";

  return String(value);
}

function arrayToStringArray(data: any): string[] {
  // zarrita returns TypedArray, string[] or a fixed-width string array.
  if (
    data &&
    typeof data.length === "number" &&
    typeof data.get === "function"
  ) {
    // zarr.UnicodeStringArray / ByteStringArray
    const out: string[] = new Array(data.length);

    for (let i = 0; i < data.length; i++) out[i] = label(data.get(i));

    return out;
  }
  if (Array.isArray(data) || ArrayBuffer.isView(data)) {
    const arr = data as ArrayLike<unknown>;
    const out: string[] = new Array(arr.length);

    for (let i = 0; i < arr.length; i++) out[i] = label(arr[i]);

    return out;
  }

  return [];
}


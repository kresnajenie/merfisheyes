/**
 * Visualization Configuration
 *
 * This file contains all configurable constants for the visualization system.
 * Modify these values to adjust the appearance and behavior of the 3D visualization.
 */

export const VISUALIZATION_CONFIG = {
  /**
   * Gene Expression Normalization
   * Percentile used to normalize gene expression values (0.0 - 1.0)
   * Higher percentile = more lenient scaling, lower percentile = more aggressive scaling
   * Default: 0.95 (95th percentile)
   */
  GENE_EXPRESSION_PERCENTILE: 0.95,

  /**
   * Numerical Cluster Normalization
   * Percentile used to normalize numerical cluster values (0.0 - 1.0)
   * Default: 0.95 (95th percentile)
   */
  NUMERICAL_CLUSTER_PERCENTILE: 0.95,

  /**
   * Point Sizes
   * Base size for rendered points before any scaling is applied (single cell visualization)
   * This multiplies with dotSize in the shader: gl_PointSize = size * dotSize * proj / distance
   */
  POINT_BASE_SIZE: 1.0,

  /**
   * Single Cell Size Scale Slider Range
   * Min/max/step values for the size scale slider in single cell viewer
   */
  SINGLE_CELL_SIZE_SCALE_MIN: 0.1,
  SINGLE_CELL_SIZE_SCALE_MAX: 10.0,
  SINGLE_CELL_SIZE_SCALE_STEP: 0.1,
  SINGLE_CELL_SIZE_SCALE_DEFAULT: 1.0,

  /**
   * Single Molecule Point Base Size
   * Base size for single molecule points (separate from cell visualization)
   * Default: 2.0
   */
  SINGLE_MOLECULE_POINT_BASE_SIZE: 2.0,

  /**
   * Single Molecule Global Scale Slider Range
   * Min/max/step values for the global scale slider in single molecule viewer
   */
  SINGLE_MOLECULE_GLOBAL_SCALE_MIN: 0.2,
  SINGLE_MOLECULE_GLOBAL_SCALE_MAX: 4.0,
  SINGLE_MOLECULE_GLOBAL_SCALE_STEP: 0.1,

  /**
   * Single Molecule Local Scale Slider Range
   * Min/max/step values for per-gene local scale slider in legend settings
   */
  SINGLE_MOLECULE_LOCAL_SCALE_MIN: 0.1,
  SINGLE_MOLECULE_LOCAL_SCALE_MAX: 5.0,
  SINGLE_MOLECULE_LOCAL_SCALE_STEP: 0.1,
  SINGLE_MOLECULE_LOCAL_SCALE_DEFAULT: 1.0,

  /**
   * Point Size Multiplier Range
   * Controls how much the point size varies based on expression level
   * Formula: baseSize * (sizeMin + normalizedValue * (sizeMax - sizeMin)) * sizeScale
   *
   * sizeMin: Minimum multiplier for low expression (e.g., 0.5 = half size)
   * sizeMax: Maximum multiplier for high expression (e.g., 2.0 = double size)
   *
   * Default: min=0.5, max=2.0 (points range from 50% to 200% of base size)
   */
  POINT_SIZE_MULTIPLIER_MIN: 1.0,
  POINT_SIZE_MULTIPLIER_MAX: 2.0,

  /**
   * Point Alpha (Opacity)
   * Base alpha/opacity for rendered points (0.0 - 1.0)
   * 1.0 = fully opaque, 0.0 = fully transparent
   */
  POINT_BASE_ALPHA: 1.0,

  /**
   * Colour of every cell when there is no column to colour by (a table
   * with only positional obs columns, as many Visium stores have)
   */
  NEUTRAL_POINT_COLOR: "#d0d0d0",

  /**
   * Their opacity: translucent, so an image under them (an H&E under Visium
   * spots or bins, which tile it) still shows; a colouring makes them opaque
   */
  NEUTRAL_POINT_ALPHA: 0.35,

  /**
   * Expression-Based Alpha Range
   * Controls how much alpha varies based on gene expression / numerical value
   * Min alpha for zero/NaN expression, max alpha for full expression
   */
  EXPRESSION_ALPHA_MIN: 1.0,
  EXPRESSION_ALPHA_MAX: 1.0,

  /**
   * Selected Cells (Celltype Mode)
   * Size multiplier for cells belonging to selected celltypes
   */
  SELECTED_SIZE_MULTIPLIER: 2.0,

  /**
   * Greyed-Out (Non-Selected) Cells
   * Appearance of cells that are not part of the selected celltypes
   */
  GREYED_OUT_ALPHA: 1.0,
  GREYED_OUT_SIZE_MULTIPLIER: 1.0,

  /**
   * Non-selected cells fade as the view zooms out, so the selected cell
   * types stand out against the tissue instead of being buried in grey.
   * Zoom is counted from the view that shows the whole dataset (1): there
   * and further out a non-selected cell has FAR_ALPHA of its alpha, and it
   * has all of it again once zoomed in FULL_ZOOM times. FULL_ZOOM is the
   * default of "Unselected fade" in Advanced settings; 1 there is no fade.
   */
  UNSELECTED_FADE: { FAR_ALPHA: 0.15, FULL_ZOOM: 4.0 },

  /**
   * Scale Bar Settings
   * Default min/max values for gene and numerical cluster scales
   */
  SCALE_BAR_DEFAULT_MIN: 0,
  SCALE_BAR_DEFAULT_MAX: 3,

  /**
   * Advanced Settings Panel — Slider Ranges
   * Range/step for each slider in the Advanced Settings panel.
   * The default value each slider starts at is set elsewhere in this config
   * (e.g. SELECTED_SIZE_MULTIPLIER, GREYED_OUT_ALPHA, etc.).
   * Keys mirror the store keys used by setAdvancedViz.
   */
  ADVANCED_SLIDER_RANGES: {
    selectedSizeMultiplier: { min: 0.1, max: 10.0, step: 0.1 },
    greyedOutSizeMultiplier: { min: 0.01, max: 10.0, step: 0.01 },
    greyedOutAlpha: { min: 0.0, max: 1.0, step: 0.05 },
    unselectedFadeZoom: { min: 1.0, max: 16.0, step: 0.5 },
    unselectedShapesAlpha: { min: 0.0, max: 1.0, step: 0.05 },
    // How wide a view (mm) still draws the cells' shapes
    shapesShowWidthMm: { min: 0.5, max: 20.0, step: 0.5 },
    pointSizeMultiplierMin: { min: 0.1, max: 10.0, step: 0.1 },
    pointSizeMultiplierMax: { min: 0.1, max: 10.0, step: 0.1 },
    expressionAlphaMin: { min: 0.0, max: 1.0, step: 0.05 },
    expressionAlphaMax: { min: 0.0, max: 1.0, step: 0.05 },
  },

  /**
   * Scale Bar Step Size
   * Percentage of max value used for step size when scrubbing (0.0 - 1.0)
   * Default: 0.001 (0.1% of max value)
   */
  SCALE_BAR_STEP_PERCENTAGE: 0.001,

  /**
   * Scale Bar Minimum Step
   * Minimum step size to prevent too-fine control on very small values
   * Default: 0.001
   */
  SCALE_BAR_MIN_STEP: 0.001,

  /**
   * Scale Bar Display Decimals
   * Number of decimal places to show on scale bar numbers
   * Default: 3
   */
  SCALE_BAR_DECIMALS: 3,

  /**
   * UMAP Panel Point Size
   * Base dot size for UMAP/embedding visualization
   * Higher values = bigger dots. Goes into shader as dotSize uniform.
   */
  /**
   * Initial Dot Size (targetPx)
   * Base pixel size of dots at the initial zoom level
   * The dotSize uniform is back-calculated from this value
   */
  TARGET_PX_DEFAULT: 0.1,
  TARGET_PX_MIN: 0.01,
  TARGET_PX_MAX: 5.0,
  TARGET_PX_STEP: 0.01,

  /**
   * Single-molecule genes with at least this many molecules are STREAMED into
   * the scene (points appear while the file downloads) instead of being
   * downloaded whole first. A 50M-molecule gene is ~600 MB of float32; loading
   * that in one shot is minutes of blank canvas.
   */
  SINGLE_MOLECULE_STREAM_THRESHOLD: 100_000,

  UMAP_POINT_SIZE: 5.0,
  UMAP_POINT_SIZE_MIN: 0.5,
  UMAP_POINT_SIZE_MAX: 100.0,
  UMAP_POINT_SIZE_STEP: 0.5,
} as const;

/**
 * Helper function to calculate size multiplier based on normalized value
 * @param normalizedValue - Value between 0 and 1
 * @returns Size multiplier
 */
export function calculateSizeMultiplier(normalizedValue: number): number {
  if (isNaN(normalizedValue)) {
    return 1.0;
  }

  return (
    VISUALIZATION_CONFIG.POINT_SIZE_MULTIPLIER_MIN +
    normalizedValue *
      (VISUALIZATION_CONFIG.POINT_SIZE_MULTIPLIER_MAX -
        VISUALIZATION_CONFIG.POINT_SIZE_MULTIPLIER_MIN)
  );
}

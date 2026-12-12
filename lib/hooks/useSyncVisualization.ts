"use client";

import type { VisualizationStore } from "../stores/createVisualizationStore";
import type { VisualizationState } from "../stores/createVisualizationStore";
import type { DatasetStore } from "../stores/createDatasetStore";
import type { StandardizedDataset } from "../StandardizedDataset";

import { toast } from "react-toastify";
import { useEffect, useRef } from "react";

import { useVisualizationStore } from "../stores/visualizationStore";
import { useDatasetStore } from "../stores/datasetStore";
import { useSplitScreenStore } from "../stores/splitScreenStore";

/**
 * How the cells are drawn: copied as they are, whatever the two datasets
 * hold. The camera, 2D/3D, rotation and flips stay each panel's own (two
 * stores need not share a frame).
 */
const DISPLAY_FIELDS = [
  "sizeScale",
  "alphaScale",
  "colormap",
  "scLayerVisible",
  "hideZeroExpression",
  "whiteBackground",
  "selectedSizeMultiplier",
  "greyedOutSizeMultiplier",
  "greyedOutAlpha",
  "unselectedFadeZoom",
  "unselectedShapesAlpha",
  "shapesShowWidthMm",
  "expressionAlphaMin",
  "expressionAlphaMax",
  "pointSizeMultiplierMin",
  "pointSizeMultiplierMax",
  "targetPx",
  "geneScaleMode",
] as const;

/**
 * The colour scale's bounds. Each panel finds its own when its gene or
 * column changes (three-scene's autoscale); with sync on, the panel the
 * change came from keeps its bounds and the other takes them.
 */
const SCALE_FIELDS = [
  "geneScaleMin",
  "geneScaleMax",
  "numericalScaleMin",
  "numericalScaleMax",
] as const;

type DisplayField =
  | (typeof DISPLAY_FIELDS)[number]
  | (typeof SCALE_FIELDS)[number];

type SyncFields = Pick<VisualizationState, DisplayField> &
  Pick<
    VisualizationState,
    | "selectedColumn"
    | "selectedCelltypes"
    | "selectedGene"
    | "colorPalette"
    | "coexpressEnabled"
    | "selectedGene2"
    | "coexpressSwapped"
    | "hiddenCelltypes"
  >;

function pickSyncFields(state: VisualizationState): SyncFields {
  const display = {} as Pick<VisualizationState, DisplayField>;

  for (const f of [...DISPLAY_FIELDS, ...SCALE_FIELDS]) {
    (display as Record<string, unknown>)[f] = state[f];
  }

  return {
    ...display,
    selectedColumn: state.selectedColumn,
    selectedCelltypes: state.selectedCelltypes,
    selectedGene: state.selectedGene,
    colorPalette: state.colorPalette,
    coexpressEnabled: state.coexpressEnabled,
    selectedGene2: state.selectedGene2,
    coexpressSwapped: state.coexpressSwapped,
    hiddenCelltypes: state.hiddenCelltypes,
  };
}

function getStandardizedDataset(
  store: DatasetStore | typeof useDatasetStore,
): StandardizedDataset | null {
  const state = store.getState();
  const dataset = state.currentDatasetId
    ? state.datasets.get(state.currentDatasetId)
    : null;

  if (dataset && "clusters" in dataset) {
    return dataset as StandardizedDataset;
  }

  return null;
}

function datasetHasColumnLoaded(
  dataset: StandardizedDataset,
  column: string,
): boolean {
  return dataset.clusters?.some((c) => c.column === column) ?? false;
}

/**
 * Checks if the dataset knows about a column (available in manifest metadata)
 * even if it hasn't been lazily loaded yet.
 */
function datasetKnowsColumn(
  dataset: StandardizedDataset,
  column: string,
): boolean {
  if (datasetHasColumnLoaded(dataset, column)) return true;

  return dataset.allClusterColumnNames?.includes(column) ?? false;
}

/**
 * Lazily loads a cluster column on demand for sync.
 * Returns true if loading succeeded and the column is now available.
 */
async function loadColumnOnDemand(
  dataset: StandardizedDataset,
  column: string,
  targetVizStore: VisualizationStore | typeof useVisualizationStore,
): Promise<boolean> {
  if (datasetHasColumnLoaded(dataset, column)) return true;
  if (!dataset.adapter) return false;

  const toastId = toast.loading(`Sync: Loading cluster column "${column}"...`);

  try {
    let newClusters: Array<{
      column: string;
      type: string;
      values: any[];
      palette: Record<string, string> | null;
      uniqueValues?: string[];
    }> | null = null;

    if (dataset.adapter.mode === "local") {
      newClusters = await dataset.adapter.loadClusters([column]);
    } else {
      const { getStandardizedDatasetWorker } = await import(
        "@/lib/workers/standardizedDatasetWorkerManager"
      );
      const worker = await getStandardizedDatasetWorker();

      newClusters = await worker.loadClusterFromS3(
        dataset.id,
        [column],
        dataset.metadata?.customS3BaseUrl,
      );
    }

    if (newClusters && newClusters.length > 0) {
      dataset.addClusters(newClusters);
      targetVizStore.getState().incrementClusterVersion();
      toast.dismiss(toastId);

      return true;
    }

    toast.update(toastId, {
      render: `Failed to load "${column}". Please retry.`,
      type: "error",
      isLoading: false,
      autoClose: 3000,
    });

    return false;
  } catch (error) {
    console.warn(`[Sync] Failed to load cluster column "${column}":`, error);
    toast.update(toastId, {
      render: `Failed to load "${column}". Please retry.`,
      type: "error",
      isLoading: false,
      autoClose: 3000,
    });

    return false;
  }
}

function datasetHasGene(dataset: StandardizedDataset, gene: string): boolean {
  return dataset.genes?.includes(gene) ?? false;
}

function getColumnValues(
  dataset: StandardizedDataset,
  column: string,
  overrides: Record<string, "categorical" | "numerical"> = {},
): Set<string> {
  // If override says numerical, treat as no categorical values
  if (overrides[column] === "numerical") return new Set();

  const cluster = dataset.clusters?.find((c) => c.column === column);

  if (!cluster) return new Set();

  // If override says categorical, ignore the stored type
  if (overrides[column] === "categorical") {
    return new Set(cluster.uniqueValues ?? cluster.values?.map(String) ?? []);
  }

  if (cluster.type === "numerical") return new Set();

  return new Set(cluster.uniqueValues ?? cluster.values?.map(String) ?? []);
}

function isNumericalColumn(
  dataset: StandardizedDataset,
  column: string,
  overrides: Record<string, "categorical" | "numerical"> = {},
): boolean {
  if (overrides[column]) return overrides[column] === "numerical";

  const cluster = dataset.clusters?.find((c) => c.column === column);

  return cluster?.type === "numerical";
}

let lastToastTime = 0;

function throttledToast(message: string) {
  const now = Date.now();

  if (now - lastToastTime < 2000) return;
  lastToastTime = now;
  toast.warning(message, { autoClose: 3000 });
}

/**
 * Bidirectional sync between left (global) and right (panel) visualization stores.
 * Active when syncEnabled and both panels have cells open (`available`, from
 * useSyncCapabilities): a cell folder or a SpatialData store's table, either side.
 */
export function useSyncVisualization(
  rightVizStore: VisualizationStore,
  rightDatasetStore: DatasetStore,
  available: boolean,
) {
  const syncingRef = useRef(false);
  const prevLeftRef = useRef<SyncFields | null>(null);
  const prevRightRef = useRef<SyncFields | null>(null);

  const syncEnabled = useSplitScreenStore((s) => s.syncEnabled);
  const syncFromUrl = useSplitScreenStore((s) => s.syncFromUrl);
  const settlingRef = useRef(false);

  const isActive = syncEnabled && available;

  useEffect(() => {
    if (!isActive) {
      prevLeftRef.current = null;
      prevRightRef.current = null;
      settlingRef.current = false;

      return;
    }

    const propagate = async (
      sourceFields: SyncFields,
      prevFields: SyncFields | null,
      targetStore: VisualizationStore | typeof useVisualizationStore,
      targetDatasetStore: DatasetStore | typeof useDatasetStore,
    ) => {
      if (syncingRef.current) return;
      syncingRef.current = true;
      try {
        const targetDataset = getStandardizedDataset(targetDatasetStore);

        if (!targetDataset) return;

        const targetState = targetStore.getState();
        const overrides = targetState.columnTypeOverrides ?? {};

        // 1. selectedColumn changed
        if (sourceFields.selectedColumn !== prevFields?.selectedColumn) {
          const column = sourceFields.selectedColumn;

          if (column) {
            let columnReady = datasetHasColumnLoaded(targetDataset, column);

            // Column not loaded but exists in manifest — lazy load it
            if (!columnReady && datasetKnowsColumn(targetDataset, column)) {
              columnReady = await loadColumnOnDemand(
                targetDataset,
                column,
                targetStore,
              );
            }

            if (!columnReady) {
              if (!datasetKnowsColumn(targetDataset, column)) {
                throttledToast(
                  `Column "${column}" not found in the other dataset`,
                );
              }
              // If loadColumnOnDemand failed, toast was already shown there
            } else {
              const numerical = isNumericalColumn(
                targetDataset,
                column,
                overrides,
              );

              targetStore.getState().setSelectedColumn(column, numerical);

              // Re-apply celltypes after column change (setSelectedColumn clears them)
              if (!numerical) {
                const targetValues = getColumnValues(
                  targetDataset,
                  column,
                  overrides,
                );

                for (const ct of sourceFields.selectedCelltypes) {
                  if (targetValues.has(ct)) {
                    targetStore.getState().toggleCelltype(ct);
                  }
                }
              }
            }
          } else {
            targetStore.getState().setSelectedColumn(null);
          }
        }

        // 2. selectedCelltypes changed (but column didn't change)
        else if (
          !setsEqual(
            sourceFields.selectedCelltypes,
            prevFields?.selectedCelltypes,
          )
        ) {
          const column = sourceFields.selectedColumn;

          if (column && datasetHasColumnLoaded(targetDataset, column)) {
            const targetValues = getColumnValues(
              targetDataset,
              column,
              overrides,
            );
            const prevCelltypes = prevFields?.selectedCelltypes ?? new Set();
            const currentTargetCelltypes = targetState.selectedCelltypes;

            // Find added celltypes
            for (const ct of sourceFields.selectedCelltypes) {
              if (!prevCelltypes.has(ct)) {
                if (!targetValues.has(ct)) {
                  throttledToast(
                    `Celltype "${ct}" not found in the other dataset`,
                  );
                } else if (!currentTargetCelltypes.has(ct)) {
                  targetStore.getState().toggleCelltype(ct);
                }
              }
            }

            // Find removed celltypes
            for (const ct of prevCelltypes) {
              if (!sourceFields.selectedCelltypes.has(ct)) {
                if (currentTargetCelltypes.has(ct)) {
                  targetStore.getState().toggleCelltype(ct);
                }
              }
            }
          }
        }

        // 2b. hiddenCelltypes changed (per-celltype eye toggle / cmd-click solo).
        // Diff source vs target so solo state stays in sync between panels.
        // Runs independently of the column/celltypes branches above so it
        // catches both per-celltype toggles AND the bulk reassignment from
        // soloCelltype().
        {
          const sourceHidden = sourceFields.hiddenCelltypes;
          // Re-read target state — earlier blocks may have toggled celltypes
          // and `targetState` was captured before that.
          const targetHidden = targetStore.getState().hiddenCelltypes;
          const targetSelected = targetStore.getState().selectedCelltypes;

          // Hide on target: in source's hidden set, not yet hidden on target,
          // and the celltype is currently selected on target.
          for (const ct of sourceHidden) {
            if (!targetHidden.has(ct) && targetSelected.has(ct)) {
              targetStore.getState().toggleCelltypeVisibility(ct);
            }
          }
          // Unhide on target: hidden on target but not in source.
          for (const ct of targetHidden) {
            if (!sourceHidden.has(ct)) {
              targetStore.getState().toggleCelltypeVisibility(ct);
            }
          }
        }

        // 3. selectedGene changed
        if (sourceFields.selectedGene !== prevFields?.selectedGene) {
          const gene = sourceFields.selectedGene;

          if (gene) {
            if (!datasetHasGene(targetDataset, gene)) {
              throttledToast(`Gene "${gene}" not found in the other dataset`);
            } else {
              targetStore.getState().setSelectedGene(gene);
            }
          } else {
            targetStore.getState().setSelectedGene(null);
          }
        }

        // 3b. selectedGene2 changed (coexpression mode's second gene)
        if (sourceFields.selectedGene2 !== prevFields?.selectedGene2) {
          const gene2 = sourceFields.selectedGene2;

          if (gene2) {
            if (!datasetHasGene(targetDataset, gene2)) {
              throttledToast(`Gene "${gene2}" not found in the other dataset`);
            } else {
              targetStore.getState().setSelectedGene2(gene2);
            }
          } else {
            targetStore.getState().setSelectedGene2(null);
          }
        }

        // 3c. coexpressEnabled toggle
        if (sourceFields.coexpressEnabled !== prevFields?.coexpressEnabled) {
          targetStore
            .getState()
            .setCoexpressEnabled(sourceFields.coexpressEnabled);
        }

        // 3d. coexpressSwapped (color channel swap)
        if (sourceFields.coexpressSwapped !== prevFields?.coexpressSwapped) {
          targetStore
            .getState()
            .setCoexpressSwapped(sourceFields.coexpressSwapped);
        }

        // 4. colorPalette changed
        if (
          !shallowEqual(sourceFields.colorPalette, prevFields?.colorPalette)
        ) {
          const column = sourceFields.selectedColumn;

          if (column && datasetHasColumnLoaded(targetDataset, column)) {
            const targetValues = getColumnValues(
              targetDataset,
              column,
              overrides,
            );
            // Only sync colors for celltypes that exist in both datasets
            const currentTargetPalette = targetState.colorPalette;
            const newPalette = { ...currentTargetPalette };
            let changed = false;

            for (const [key, value] of Object.entries(
              sourceFields.colorPalette,
            )) {
              if (targetValues.has(key) && newPalette[key] !== value) {
                newPalette[key] = value;
                changed = true;
              }
            }
            if (changed) {
              targetStore.getState().setColorPalette(newPalette);

              // Also update in-memory palette on the target dataset
              const targetCluster = targetDataset.clusters?.find(
                (c) => c.column === column,
              );

              if (targetCluster) {
                targetCluster.palette = newPalette;
              }
            }
          }
        }

        // 5. How the cells are drawn, and the colour scale's bounds. A panel
        // that autoscales after a synced gene change hands its bounds back
        // the same way, so the two end on one scale.
        const patch: Partial<SyncFields> = {};
        const current = targetStore.getState();

        for (const f of [...DISPLAY_FIELDS, ...SCALE_FIELDS]) {
          if (
            sourceFields[f] !== prevFields?.[f] &&
            current[f] !== sourceFields[f]
          ) {
            (patch as Record<string, unknown>)[f] = sourceFields[f];
          }
        }
        if (Object.keys(patch).length) targetStore.setState(patch);
      } finally {
        syncingRef.current = false;
      }
    };

    // When sync was restored from URL, both panels need time to restore their
    // own URL state before sync subscriptions start propagating changes.
    // During settling, subscriptions only update prev-state snapshots.
    const isFromUrl = syncFromUrl;

    if (isFromUrl) {
      settlingRef.current = true;
    }

    if (!isFromUrl) {
      // Manual toggle: push left panel state → right panel immediately
      const leftFields = pickSyncFields(useVisualizationStore.getState());

      propagate(leftFields, null, rightVizStore, rightDatasetStore);
    }

    // Initialize prev snapshots
    prevLeftRef.current = pickSyncFields(useVisualizationStore.getState());
    prevRightRef.current = pickSyncFields(rightVizStore.getState());

    const unsubLeft = useVisualizationStore.subscribe((state) => {
      const fields = pickSyncFields(state);

      if (settlingRef.current) {
        // During settling, only track state — don't propagate
        prevLeftRef.current = fields;

        return;
      }
      propagate(fields, prevLeftRef.current, rightVizStore, rightDatasetStore);
      prevLeftRef.current = fields;
    });

    const unsubRight = rightVizStore.subscribe((state) => {
      const fields = pickSyncFields(state);

      if (settlingRef.current) {
        // During settling, only track state — don't propagate
        prevRightRef.current = fields;

        return;
      }
      propagate(
        fields,
        prevRightRef.current,
        useVisualizationStore,
        useDatasetStore,
      );
      prevRightRef.current = fields;
    });

    // After settling period, take fresh snapshots and enable propagation
    let settleTimer: ReturnType<typeof setTimeout> | undefined;

    if (isFromUrl) {
      settleTimer = setTimeout(() => {
        settlingRef.current = false;

        const leftFields = pickSyncFields(useVisualizationStore.getState());
        const rightFields = pickSyncFields(rightVizStore.getState());

        // After settling, reconcile palette: left is source of truth for colors
        if (
          leftFields.selectedColumn &&
          leftFields.selectedColumn === rightFields.selectedColumn &&
          !shallowEqual(leftFields.colorPalette, rightFields.colorPalette)
        ) {
          const rightDataset = getStandardizedDataset(rightDatasetStore);

          if (rightDataset) {
            const overrides =
              rightVizStore.getState().columnTypeOverrides ?? {};
            const targetValues = getColumnValues(
              rightDataset,
              leftFields.selectedColumn,
              overrides,
            );
            const currentRightPalette = rightFields.colorPalette;
            const newPalette = { ...currentRightPalette };
            let changed = false;

            for (const [key, value] of Object.entries(
              leftFields.colorPalette,
            )) {
              if (targetValues.has(key) && newPalette[key] !== value) {
                newPalette[key] = value;
                changed = true;
              }
            }

            if (changed) {
              syncingRef.current = true;
              try {
                rightVizStore.getState().setColorPalette(newPalette);

                const rightCluster = rightDataset.clusters?.find(
                  (c) => c.column === leftFields.selectedColumn,
                );

                if (rightCluster) {
                  rightCluster.palette = newPalette;
                }
              } finally {
                syncingRef.current = false;
              }
            }
          }
        }

        prevLeftRef.current = pickSyncFields(useVisualizationStore.getState());
        prevRightRef.current = pickSyncFields(rightVizStore.getState());
        useSplitScreenStore.getState().setSyncFromUrl(false);
      }, 3000);
    }

    return () => {
      unsubLeft();
      unsubRight();
      if (settleTimer) clearTimeout(settleTimer);
    };
  }, [isActive, rightVizStore, rightDatasetStore]);
}

function setsEqual(a: Set<string>, b: Set<string> | undefined): boolean {
  if (!b) return false;
  if (a.size !== b.size) return false;
  for (const item of a) {
    if (!b.has(item)) return false;
  }

  return true;
}

function shallowEqual(
  a: Record<string, string>,
  b: Record<string, string> | undefined,
): boolean {
  if (!b) return false;
  const aKeys = Object.keys(a);
  const bKeys = Object.keys(b);

  if (aKeys.length !== bKeys.length) return false;
  for (const key of aKeys) {
    if (a[key] !== b[key]) return false;
  }

  return true;
}

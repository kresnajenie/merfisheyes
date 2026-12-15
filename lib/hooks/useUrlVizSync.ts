"use client";

import type { StandardizedDataset } from "@/lib/StandardizedDataset";
import type { SingleMoleculeDataset } from "@/lib/SingleMoleculeDataset";
import type { VisualizationState } from "@/lib/stores/createVisualizationStore";
import type { SingleMoleculeVisualizationState } from "@/lib/stores/createSingleMoleculeVisualizationStore";

import React, { useEffect, useRef, useState } from "react";

import { registerViewTarget } from "@/lib/agent/view-targets";
import { usePanelId } from "@/lib/hooks/usePanelStores";
import {
  encodeCellVizState,
  decodeCellVizState,
  encodeSMVizState,
  decodeSMVizState,
  type CellVizUrlState,
  type SMVizUrlState,
  decodeCameraPose,
} from "@/lib/utils/url-visualization-state";
import {
  scheduleUrlUpdate,
  readUrlVizState,
} from "@/lib/utils/url-state-writer";
import { useSingleMoleculeVisualizationStore } from "@/lib/stores/singleMoleculeVisualizationStore";
import { selectBestClusterColumn } from "@/lib/utils/dataset-utils";
import { loadClusterColumn } from "@/lib/utils/load-cluster-column";
import { technologyPresetOf } from "@/lib/config/technology-presets";
import { pickDefaultGenes } from "@/lib/utils/auto-select-genes";

// --- Panel helpers ---

function getPanel(panelId: string | null): "left" | "right" {
  return panelId === "right" ? "right" : "left";
}

// --- Apply decoded state to stores (exported for imperative use) ---

export async function applyCellVizState(
  decoded: CellVizUrlState,
  store: VisualizationState,
  dataset: StandardizedDataset,
) {
  // Check loaded clusters first, then fall back to all known column names
  const loadedColumnNames = dataset.clusters?.map((c) => c.column) ?? [];
  const allColumnNames =
    dataset.allClusterColumnNames && dataset.allClusterColumnNames.length > 0
      ? dataset.allClusterColumnNames
      : loadedColumnNames;
  let validColumn: string | null = null;

  if (decoded.c && allColumnNames.includes(decoded.c)) {
    validColumn = decoded.c;
  }

  if (!validColumn) {
    validColumn = selectBestClusterColumn(dataset);
  }

  // Apply type overrides before resolving isNumerical
  if (decoded.to && typeof decoded.to === "object") {
    store.setColumnTypeOverrides(decoded.to);
  }

  const overrides = decoded.to ?? {};
  const isNumerical = overrides[validColumn ?? ""]
    ? overrides[validColumn ?? ""] === "numerical"
    : dataset.allClusterColumnTypes?.[validColumn ?? ""] === "numerical";

  store.setSelectedColumn(validColumn, isNumerical);

  // If the selected column is known but not loaded, fetch it on demand
  if (
    validColumn &&
    !dataset.clusters?.some((c) => c.column === validColumn) &&
    dataset.adapter
  ) {
    try {
      let newClusters: Array<{
        column: string;
        type: string;
        values: any[];
        palette: Record<string, string> | null;
        uniqueValues?: string[];
      }> | null = null;

      if (dataset.adapter.mode === "local") {
        newClusters = await dataset.adapter.loadClusters([validColumn]);
      } else {
        const { getStandardizedDatasetWorker } = await import(
          "@/lib/workers/standardizedDatasetWorkerManager"
        );
        const worker = await getStandardizedDatasetWorker();

        newClusters = await worker.loadClusterFromS3(
          dataset.id,
          [validColumn],
          dataset.metadata?.customS3BaseUrl,
        );
      }

      if (newClusters && newClusters.length > 0) {
        dataset.addClusters(newClusters);
        store.incrementClusterVersion();
      }
    } catch (error) {
      console.warn(
        `Failed to load cluster column "${validColumn}" from URL:`,
        error,
      );
    }
  }

  if (decoded.e) {
    const embeddingNames =
      dataset.allEmbeddingNames && dataset.allEmbeddingNames.length > 0
        ? dataset.allEmbeddingNames
        : Object.keys(dataset.embeddings ?? {});

    if (embeddingNames.includes(decoded.e)) {
      store.setSelectedEmbedding(decoded.e);
    }
  }

  if (decoded.g && dataset.genes?.includes(decoded.g)) {
    store.setSelectedGene(decoded.g);
  }

  // Apply celltypes (cluster data should now be loaded from the on-demand fetch above)
  if (decoded.ct && decoded.ct.length > 0 && validColumn) {
    const cluster = dataset.clusters?.find((c) => c.column === validColumn);

    if (cluster) {
      const validValues = new Set(
        cluster.uniqueValues ?? cluster.values.map(String),
      );

      decoded.ct.forEach((ct) => {
        if (validValues.has(ct)) {
          store.toggleCelltype(ct);
        }
      });
    }
  }

  // The continuous column the cells are coloured by, loaded first
  if (decoded.cc && allColumnNames.includes(decoded.cc)) {
    try {
      if (await loadClusterColumn(dataset, decoded.cc)) {
        store.incrementClusterVersion();
      }
      store.setColorColumn(decoded.cc);
    } catch {
      // the cells keep their cell type colours
    }
  }

  // Selections kept in other columns: their values are loaded first, as
  // the scene needs them to tell which cells match
  if (decoded.os) {
    const kept: Record<string, string[]> = {};

    for (const [column, values] of Object.entries(decoded.os)) {
      if (column === validColumn || !allColumnNames.includes(column)) continue;
      try {
        if (await loadClusterColumn(dataset, column)) {
          store.incrementClusterVersion();
        }
        kept[column] = values;
      } catch {
        // that column's part of the selection is left out
      }
    }
    store.setOtherSelections(kept);
  }
  // Links made when Any was the default carry no sc
  if (decoded.os)
    store.setSelectionCombine(decoded.sc === "all" ? "all" : "any");

  if (decoded.m && Array.isArray(decoded.m)) {
    const validModes = decoded.m.filter(
      (m) => m === "gene" || m === "celltype",
    );

    if (validModes.includes("gene") && !decoded.g) {
      const filtered = validModes.filter((m) => m !== "gene");

      store.setMode(filtered.length > 0 ? filtered : ["celltype"]);
    } else if (validModes.length > 0) {
      store.setMode(validModes);
    }
  }

  if (decoded.gs) {
    store.setGeneScaleMin(decoded.gs[0]);
    store.setGeneScaleMax(decoded.gs[1]);
  }
  if (decoded.ns) {
    store.setNumericalScaleMin(decoded.ns[0]);
    store.setNumericalScaleMax(decoded.ns[1]);
  }

  if (decoded.sz !== undefined) {
    store.setSizeScale(decoded.sz);
  }

  if (decoded.vm) {
    store.setViewMode(decoded.vm);
  }

  // The link's camera wins over the owner's saved one, and stays in the link
  const pose = decodeCameraPose(decoded.cam);

  if (pose) {
    const camera = { ...pose, viewMode: decoded.vm ?? store.viewMode };

    store.setSavedCamera(camera);
    store.setLinkCamera(camera);
  }

  if (decoded.av) {
    for (const [key, value] of Object.entries(decoded.av)) {
      store.setAdvancedViz(key, value);
    }
  }

  if (decoded.rot !== undefined) {
    store.setSceneRotation(decoded.rot);
  }
  if (decoded.fx !== undefined) {
    store.setFlipX(decoded.fx);
  }
  if (decoded.fy !== undefined) {
    store.setFlipY(decoded.fy);
  }
  if (decoded.cm) {
    store.setColormap(decoded.cm);
  }
  if (decoded.op !== undefined) {
    store.setAlphaScale(decoded.op);
  }
  if (decoded.hz !== undefined) {
    store.setHideZeroExpression(decoded.hz);
  }

  // Two-gene coexpression
  if (decoded.g2 && dataset.genes?.includes(decoded.g2)) {
    store.setSelectedGene2(decoded.g2);
  }
  if (decoded.gs2) {
    store.setGene2ScaleMin(decoded.gs2[0]);
    store.setGene2ScaleMax(decoded.gs2[1]);
  }
  if (decoded.ce !== undefined) {
    store.setCoexpressEnabled(decoded.ce);
  }
  if (decoded.cw !== undefined) {
    store.setCoexpressSwapped(decoded.cw);
  }
}

export function applySMVizState(
  decoded: SMVizUrlState,
  store: SingleMoleculeVisualizationState,
  dataset: SingleMoleculeDataset,
) {
  const validGenes = new Set(dataset.uniqueGenes);

  store.clearGenes();

  // Restore global assigned/unassigned toggles first (before addGene uses them as defaults)
  if (decoded.sa !== undefined) {
    store.setShowAssigned(decoded.sa);
  }
  if (decoded.su !== undefined) {
    store.setShowUnassigned(decoded.su);
  }

  if (decoded.genes && decoded.genes.length > 0) {
    decoded.genes.forEach(
      ([
        name,
        color,
        localScale,
        isVisible,
        showAssigned,
        showUnassigned,
        unassignedColor,
        unassignedLocalScale,
        colorSynced,
      ]) => {
        if (!validGenes.has(name)) return;
        store.addGene(name, color, localScale);

        if (!isVisible) {
          store.toggleGeneVisibility(name);
        }

        // Restore per-gene assigned/unassigned state if present
        if (showAssigned !== undefined) {
          store.setGeneShowAssigned(name, showAssigned);
        }
        if (showUnassigned !== undefined) {
          store.setGeneShowUnassigned(name, showUnassigned);
        }
        if (unassignedColor !== undefined) {
          store.setGeneUnassignedColor(name, unassignedColor);
        }
        if (unassignedLocalScale !== undefined) {
          store.setGeneUnassignedLocalScale(name, unassignedLocalScale);
        }
        if (colorSynced !== undefined) {
          store.setGeneColorSynced(name, colorSynced);
        }
      },
    );
  }

  // Only auto-select defaults if the URL had NO gene entries at all.
  // If the URL specified genes but none were valid for this dataset, don't add defaults
  // (the user intentionally shared a link with specific genes).
  if (
    store.selectedGenes.size === 0 &&
    (!decoded.genes || decoded.genes.length === 0)
  ) {
    pickDefaultGenes(dataset.uniqueGenes).forEach((gene) =>
      store.addGene(gene),
    );
  }

  if (decoded.gs !== undefined) {
    store.setGlobalScale(decoded.gs);
  }

  if (decoded.vm) {
    store.setViewMode(decoded.vm);
  }

  const pose = decodeCameraPose(decoded.cam);

  if (pose) {
    const camera = { ...pose, viewMode: decoded.vm ?? ("2D" as const) };

    store.setPendingCamera(camera);
    store.setLinkCamera(camera);
  }

  if (decoded.op !== undefined) {
    store.setMoleculeOpacity(decoded.op);
  }
}

/**
 * Try to read and decode cell viz state from URL for a given panel.
 * Returns the decoded state if valid, null otherwise.
 * This is a synchronous, non-hook function for use in imperative code (load callbacks).
 */
export function tryReadCellVizFromUrl(
  panel: "left" | "right",
): CellVizUrlState | null {
  const urlState = readUrlVizState();
  const encoded = panel === "left" ? urlState.left : urlState.right;

  if (!encoded) return null;

  return decodeCellVizState(encoded);
}

/**
 * Try to read and decode SM viz state from URL for a given panel.
 */
export function tryReadSMVizFromUrl(
  panel: "left" | "right",
): SMVizUrlState | null {
  const urlState = readUrlVizState();
  const encoded = panel === "left" ? urlState.left : urlState.right;

  if (!encoded) return null;

  return decodeSMVizState(encoded);
}

// --- Hooks ---

/**
 * Syncs single cell visualization state to/from URL params.
 * Call `tryApplyUrlState(dataset)` once after dataset loads to apply URL state.
 * Returns { hasUrlState, tryApplyUrlState }.
 */
export function useCellVizUrlSync(
  datasetReady: boolean,
  dataset: StandardizedDataset | null,
  store: VisualizationState,
): { hasUrlState: boolean; hasUrlStateRef: React.RefObject<boolean> } {
  const panelId = usePanelId();
  const panel = getPanel(panelId);
  const [hasUrlState, setHasUrlState] = useState(false);
  const hasUrlStateRef = useRef(false);
  const appliedRef = useRef(false);

  // An agent can drive this view (lib/agent/view-targets.ts): the latest
  // store and dataset, read when a command runs.
  const storeRef = useRef(store);
  const datasetRef = useRef(dataset);

  storeRef.current = store;
  datasetRef.current = dataset;
  useEffect(
    () =>
      registerViewTarget(`cells:${panel}`, {
        kind: "cells",
        panel,
        store: () => storeRef.current,
        dataset: () => datasetRef.current,
      }),
    [panel],
  );

  // Reading: apply URL state once after dataset is ready
  useEffect(() => {
    if (!datasetReady || !dataset || appliedRef.current) return;
    appliedRef.current = true;

    const decoded = tryReadCellVizFromUrl(panel);

    if (!decoded) return;

    // Set flag synchronously so auto-select effects skip
    hasUrlStateRef.current = true;
    setHasUrlState(true);

    // Apply state (may trigger async cluster loading for unloaded columns)
    applyCellVizState(decoded, store, dataset);
  }, [datasetReady, dataset, store, panel]);

  // Writing: encode state changes to URL (debounced)
  const {
    selectedGene,
    selectedColumn,
    selectedCelltypes,
    mode,
    geneScaleMin,
    geneScaleMax,
    numericalScaleMin,
    numericalScaleMax,
    sizeScale,
    selectedEmbedding,
    columnTypeOverrides,
    viewMode,
    selectedSizeMultiplier,
    greyedOutSizeMultiplier,
    greyedOutAlpha,
    unselectedFadeZoom,
    unselectedShapesAlpha,
    shapesShowWidthMm,
    otherSelections,
    colorColumn,
    selectionCombine,
    expressionAlphaMin,
    expressionAlphaMax,
    pointSizeMultiplierMin,
    pointSizeMultiplierMax,
    targetPx,
    sceneRotation,
    flipX,
    flipY,
    colormap,
    alphaScale,
    hideZeroExpression,
    selectedGene2,
    gene2ScaleMin,
    gene2ScaleMax,
    coexpressEnabled,
    coexpressSwapped,
    linkCamera,
  } = store;

  useEffect(() => {
    if (!datasetReady) return;

    const encoded = encodeCellVizState(
      {
        selectedGene,
        selectedColumn,
        selectedCelltypes,
        mode,
        geneScaleMin,
        geneScaleMax,
        numericalScaleMin,
        numericalScaleMax,
        sizeScale,
        selectedEmbedding,
        columnTypeOverrides,
        viewMode,
        selectedSizeMultiplier,
        greyedOutSizeMultiplier,
        greyedOutAlpha,
        unselectedFadeZoom,
        unselectedShapesAlpha,
        shapesShowWidthMm,
        otherSelections,
        colorColumn,
        selectionCombine,
        expressionAlphaMin,
        expressionAlphaMax,
        pointSizeMultiplierMin,
        pointSizeMultiplierMax,
        targetPx,
        sceneRotation,
        flipX,
        flipY,
        colormap,
        alphaScale,
        hideZeroExpression,
        selectedGene2,
        gene2ScaleMin,
        gene2ScaleMax,
        coexpressEnabled,
        coexpressSwapped,
        linkCamera,
      },
      dataset ? technologyPresetOf(dataset) : {},
    );

    scheduleUrlUpdate(panel, encoded);
  }, [
    datasetReady,
    dataset,
    panel,
    selectedGene,
    selectedColumn,
    selectedCelltypes,
    mode,
    geneScaleMin,
    geneScaleMax,
    numericalScaleMin,
    numericalScaleMax,
    sizeScale,
    selectedEmbedding,
    columnTypeOverrides,
    viewMode,
    selectedSizeMultiplier,
    greyedOutSizeMultiplier,
    greyedOutAlpha,
    unselectedFadeZoom,
    unselectedShapesAlpha,
    shapesShowWidthMm,
    otherSelections,
    colorColumn,
    selectionCombine,
    expressionAlphaMin,
    expressionAlphaMax,
    pointSizeMultiplierMin,
    pointSizeMultiplierMax,
    targetPx,
    sceneRotation,
    flipX,
    flipY,
    colormap,
    alphaScale,
    hideZeroExpression,
    selectedGene2,
    gene2ScaleMin,
    gene2ScaleMax,
    coexpressEnabled,
    coexpressSwapped,
    linkCamera,
  ]);

  return { hasUrlState, hasUrlStateRef };
}

/**
 * Syncs single molecule visualization state to/from URL params.
 */
export function useSMVizUrlSync(
  datasetReady: boolean,
  dataset: SingleMoleculeDataset | null,
  store: SingleMoleculeVisualizationState,
): { hasUrlState: boolean; hasUrlStateRef: React.RefObject<boolean> } {
  const panelId = usePanelId();
  const panel = getPanel(panelId);
  const [hasUrlState, setHasUrlState] = useState(false);
  const hasUrlStateRef = useRef(false);
  const appliedRef = useRef(false);

  // An agent can drive these molecules (lib/agent/view-targets.ts).
  const smStoreRef = useRef(store);
  const smDatasetRef = useRef(dataset);

  smStoreRef.current = store;
  smDatasetRef.current = dataset;
  useEffect(
    () =>
      registerViewTarget(`molecules:${panel}`, {
        kind: "molecules",
        panel,
        overlay: false,
        store: () => smStoreRef.current,
        dataset: () => smDatasetRef.current,
      }),
    [panel],
  );

  // Reading: apply URL state once after dataset is ready
  useEffect(() => {
    if (!datasetReady || !dataset || appliedRef.current) return;
    appliedRef.current = true;

    const decoded = tryReadSMVizFromUrl(panel);

    if (!decoded) return;

    applySMVizState(decoded, store, dataset);
    hasUrlStateRef.current = true;
    setHasUrlState(true);
  }, [datasetReady, dataset, store, panel]);

  // Writing: encode state changes to URL (debounced)
  const {
    selectedGenes,
    geneDataCache,
    globalScale,
    viewMode,
    showAssigned,
    showUnassigned,
    moleculeOpacity,
    linkCamera,
  } = store;

  useEffect(() => {
    if (!datasetReady) return;

    const encoded = encodeSMVizState({
      selectedGenes,
      geneDataCache,
      globalScale,
      viewMode,
      showAssigned,
      showUnassigned,
      moleculeOpacity,
      linkCamera,
    });

    scheduleUrlUpdate(panel, encoded);
  }, [
    datasetReady,
    panel,
    selectedGenes,
    geneDataCache,
    globalScale,
    viewMode,
    showAssigned,
    showUnassigned,
    moleculeOpacity,
    linkCamera,
  ]);

  return { hasUrlState, hasUrlStateRef };
}

/**
 * Read a panel's SM overlay URL slot (ov= on the left, rov= on the right).
 */
export function tryReadSMOverlayFromUrl(
  panel: "left" | "right" = "left",
): SMVizUrlState | null {
  const urlState = readUrlVizState();
  const encoded = panel === "right" ? urlState.rightOverlay : urlState.overlay;

  return encoded ? decodeSMVizState(encoded) : null;
}

/**
 * The left panel's overlay, as the starting point for a right panel that has
 * no state of its own: its live selection, or its URL slot when that hasn't
 * been applied yet (both panels load at once from a shared link).
 */
function leftOverlayState(): SMVizUrlState | null {
  const left = useSingleMoleculeVisualizationStore.getState();
  const encoded =
    left.selectedGenesLegend.size > 0 ? encodeSMVizState(left) : null;

  return encoded ? decodeSMVizState(encoded) : tryReadSMOverlayFromUrl("left");
}

/**
 * Syncs a panel's SM overlay state on the SC viewer to/from its URL param
 * (ov= on the left, rov= on the right) — dedicated slots, so they don't
 * collide with the SC viz (v= / rv=) on the same page. With no slot, a right
 * panel starts from the left panel's overlay; otherwise 3 default genes are
 * auto-selected.
 */
export function useSMOverlayUrlSync(
  datasetReady: boolean,
  dataset: SingleMoleculeDataset | null,
  store: SingleMoleculeVisualizationState,
  // Owner-configured default overlay genes resolver (combined viewer). Returns
  // the genes to auto-show, or null to fall back to the pickDefaultGenes
  // heuristic. Awaited so the apply is race-free.
  resolveDefaultGenes?: (
    dataset: SingleMoleculeDataset,
  ) => Promise<string[] | null>,
): { hasUrlState: boolean; hasUrlStateRef: React.RefObject<boolean> } {
  const panel = getPanel(usePanelId());
  const slot = panel === "right" ? "rightOverlay" : "overlay";
  const [hasUrlState, setHasUrlState] = useState(false);
  const hasUrlStateRef = useRef(false);
  const appliedRef = useRef(false);

  // An agent can drive these molecules (lib/agent/view-targets.ts).
  const smStoreRef = useRef(store);
  const smDatasetRef = useRef(dataset);

  smStoreRef.current = store;
  smDatasetRef.current = dataset;
  useEffect(
    () =>
      registerViewTarget(`molecules-overlay:${panel}`, {
        kind: "molecules",
        panel,
        overlay: true,
        store: () => smStoreRef.current,
        dataset: () => smDatasetRef.current,
      }),
    [panel],
  );

  // Reading: apply URL state once after dataset is ready. If the panel has no
  // slot, fall back to owner default genes (else the pickDefaultGenes
  // heuristic).
  useEffect(() => {
    if (!datasetReady || !dataset || appliedRef.current) return;
    appliedRef.current = true;

    const fromUrl = tryReadSMOverlayFromUrl(panel);
    const decoded = fromUrl ?? (panel === "right" ? leftOverlayState() : null);

    if (decoded) {
      applySMVizState(decoded, store, dataset);
      if (fromUrl) {
        hasUrlStateRef.current = true;
        setHasUrlState(true);
      }

      return;
    }

    let cancelled = false;
    let done = false;

    (async () => {
      const owner = resolveDefaultGenes
        ? await resolveDefaultGenes(dataset)
        : null;

      if (cancelled) return;
      const genes =
        owner && owner.length > 0
          ? owner
          : pickDefaultGenes(dataset.uniqueGenes);

      genes.forEach((gene) => store.addGene(gene));
      done = true;
    })();

    // `store` changes identity on every store update (and effects run twice
    // under StrictMode), so this can be torn down while the defaults are
    // still resolving — let the next run try again instead of giving up.
    return () => {
      cancelled = true;
      if (!done) appliedRef.current = false;
    };
  }, [datasetReady, dataset, store]);

  // Writing: encode state changes to URL (debounced) using the overlay slot.
  const {
    selectedGenes,
    geneDataCache,
    globalScale,
    viewMode,
    showAssigned,
    showUnassigned,
    moleculeOpacity,
  } = store;

  useEffect(() => {
    if (!datasetReady) return;

    const encoded = encodeSMVizState({
      selectedGenes,
      geneDataCache,
      globalScale,
      viewMode,
      showAssigned,
      showUnassigned,
      moleculeOpacity,
    });

    scheduleUrlUpdate(slot, encoded);
  }, [
    datasetReady,
    slot,
    selectedGenes,
    geneDataCache,
    globalScale,
    viewMode,
    showAssigned,
    showUnassigned,
    moleculeOpacity,
  ]);

  // The right panel's slot goes away with the panel.
  useEffect(() => {
    if (slot !== "rightOverlay") return;

    return () => scheduleUrlUpdate(slot, null);
  }, [slot]);

  return { hasUrlState, hasUrlStateRef };
}

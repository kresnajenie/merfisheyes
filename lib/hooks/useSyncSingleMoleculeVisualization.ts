"use client";

import type { SingleMoleculeVisualizationStore } from "../stores/createSingleMoleculeVisualizationStore";
import type {
  GeneVisualization,
  SingleMoleculeVisualizationState,
} from "../stores/createSingleMoleculeVisualizationStore";
import type { SingleMoleculeStore } from "../stores/createSingleMoleculeStore";
import type { SingleMoleculeDataset } from "../SingleMoleculeDataset";

import { toast } from "react-toastify";
import { useEffect, useRef } from "react";

import { useSingleMoleculeVisualizationStore } from "../stores/singleMoleculeVisualizationStore";
import { useSingleMoleculeStore } from "../stores/singleMoleculeStore";
import { useSplitScreenStore } from "../stores/splitScreenStore";

/** The molecule layer's own settings, copied as they are. */
const LAYER_FIELDS = [
  "globalScale",
  "moleculeOpacity",
  "showAssigned",
  "showUnassigned",
  "smLayerVisible",
] as const;

type LayerField = (typeof LAYER_FIELDS)[number];

type SMSyncFields = Pick<SingleMoleculeVisualizationState, LayerField> & {
  selectedGenes: Map<string, GeneVisualization>;
  selectedGenesLegend: Set<string>;
  geneDataCache: Map<string, GeneVisualization>;
};

function pickSMSyncFields(
  state: SingleMoleculeVisualizationState,
): SMSyncFields {
  return {
    selectedGenes: state.selectedGenes,
    selectedGenesLegend: state.selectedGenesLegend,
    geneDataCache: state.geneDataCache,
    globalScale: state.globalScale,
    moleculeOpacity: state.moleculeOpacity,
    showAssigned: state.showAssigned,
    showUnassigned: state.showUnassigned,
    smLayerVisible: state.smLayerVisible,
  };
}

/** A gene's style, whether it is shown or hidden in the legend. */
function geneViz(
  fields: Pick<SMSyncFields, "selectedGenes" | "geneDataCache">,
  gene: string,
): GeneVisualization | undefined {
  return fields.selectedGenes.get(gene) ?? fields.geneDataCache.get(gene);
}

type SMState = SingleMoleculeVisualizationState;

/** A gene's style, field by field, and the setter that changes each. */
const GENE_STYLE: {
  [K in keyof GeneVisualization]?: (
    s: SMState,
    gene: string,
    value: GeneVisualization[K],
  ) => void;
} = {
  color: (s, g, v) => s.setGeneColor(g, v),
  localScale: (s, g, v) => s.setGeneLocalScale(g, v),
  showAssigned: (s, g, v) => s.setGeneShowAssigned(g, v),
  showUnassigned: (s, g, v) => s.setGeneShowUnassigned(g, v),
  assignedShape: (s, g, v) => s.setGeneAssignedShape(g, v),
  unassignedShape: (s, g, v) => s.setGeneUnassignedShape(g, v),
  unassignedColor: (s, g, v) => s.setGeneUnassignedColor(g, v),
  unassignedLocalScale: (s, g, v) => s.setGeneUnassignedLocalScale(g, v),
};

const LAYER_SETTERS: {
  [K in LayerField]: (s: SMState, value: SMState[K]) => void;
} = {
  globalScale: (s, v) => s.setGlobalScale(v),
  moleculeOpacity: (s, v) => s.setMoleculeOpacity(v),
  showAssigned: (s, v) => s.setShowAssigned(v),
  showUnassigned: (s, v) => s.setShowUnassigned(v),
  smLayerVisible: (s, v) => s.setSmLayerVisible(v),
};

function getSMDataset(
  store: SingleMoleculeStore | typeof useSingleMoleculeStore,
): SingleMoleculeDataset | null {
  const state = store.getState();
  const dataset = state.currentDatasetId
    ? state.datasets.get(state.currentDatasetId)
    : null;

  return dataset ?? null;
}

let lastToastTime = 0;

function throttledToast(message: string) {
  const now = Date.now();

  if (now - lastToastTime < 2000) return;
  lastToastTime = now;
  toast.warning(message, { autoClose: 3000 });
}

/**
 * Bidirectional sync between left (global) and right (panel) SM visualization stores.
 * Syncs gene selection, each gene's style, and the layer's dot size, opacity,
 * assigned/unassigned switches and visibility. Active when syncEnabled and both panels
 * have molecules open (`available`, from useSyncCapabilities): a molecule
 * dataset, a SpatialData store's points, or a cell dataset's linked molecules,
 * which all live in the panel's molecule store.
 */
export function useSyncSingleMoleculeVisualization(
  rightSMVizStore: SingleMoleculeVisualizationStore,
  rightSMDatasetStore: SingleMoleculeStore,
  available: boolean,
) {
  const syncingRef = useRef(false);
  const prevLeftRef = useRef<SMSyncFields | null>(null);
  const prevRightRef = useRef<SMSyncFields | null>(null);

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

    const propagate = (
      sourceFields: SMSyncFields,
      prevFields: SMSyncFields | null,
      targetStore:
        | SingleMoleculeVisualizationStore
        | typeof useSingleMoleculeVisualizationStore,
      targetDatasetStore: SingleMoleculeStore | typeof useSingleMoleculeStore,
    ) => {
      if (syncingRef.current) return;
      syncingRef.current = true;
      try {
        const targetDataset = getSMDataset(targetDatasetStore);

        if (!targetDataset) return;

        const targetState = targetStore.getState();
        const prevLegend = prevFields?.selectedGenesLegend ?? new Set<string>();

        // Detect added genes
        for (const gene of sourceFields.selectedGenesLegend) {
          if (!prevLegend.has(gene)) {
            if (!targetDataset.uniqueGenes.includes(gene)) {
              throttledToast(`Gene "${gene}" not found in the other dataset`);
            } else if (!targetState.selectedGenesLegend.has(gene)) {
              // Add with same color from source
              const geneViz = sourceFields.geneDataCache.get(gene);

              targetStore
                .getState()
                .addGene(gene, geneViz?.color, geneViz?.localScale);
            }
          }
        }

        // Detect removed genes
        for (const gene of prevLegend) {
          if (!sourceFields.selectedGenesLegend.has(gene)) {
            if (targetState.selectedGenesLegend.has(gene)) {
              targetStore.getState().removeGene(gene);
            }
          }
        }

        // Detect visibility toggles (gene in legend but checked/unchecked)
        if (prevFields) {
          for (const gene of sourceFields.selectedGenesLegend) {
            if (!prevLegend.has(gene)) continue; // newly added, already handled above

            const wasVisible = prevFields.selectedGenes.has(gene);
            const isVisible = sourceFields.selectedGenes.has(gene);

            if (
              wasVisible !== isVisible &&
              targetState.selectedGenesLegend.has(gene)
            ) {
              const targetVisible = targetStore
                .getState()
                .selectedGenes.has(gene);

              if (targetVisible !== isVisible) {
                targetStore.getState().toggleGeneVisibility(gene);
              }
            }
          }
        }

        // The layer's own settings (before the genes': switching assigned or
        // unassigned for the layer sets every gene's too)
        for (const field of LAYER_FIELDS) {
          const value = sourceFields[field];

          if (
            value !== prevFields?.[field] &&
            targetStore.getState()[field] !== value
          ) {
            (LAYER_SETTERS[field] as (s: SMState, v: unknown) => void)(
              targetStore.getState(),
              value,
            );
          }
        }

        // Each gene's style (colour, sizes, shapes, assigned/unassigned), for
        // genes both panels have; a new one takes every field
        for (const gene of sourceFields.selectedGenesLegend) {
          const curr = geneViz(sourceFields, gene);
          const prev = prevFields ? geneViz(prevFields, gene) : undefined;

          if (!curr || !targetStore.getState().selectedGenesLegend.has(gene)) {
            continue;
          }
          for (const [key, set] of Object.entries(GENE_STYLE)) {
            const k = key as keyof GeneVisualization;
            const value = curr[k];

            if (prev?.[k] === value) continue;
            if (geneViz(targetStore.getState(), gene)?.[k] === value) continue;
            (set as (s: SMState, g: string, v: unknown) => void)(
              targetStore.getState(),
              gene,
              value,
            );
          }
        }
      } finally {
        syncingRef.current = false;
      }
    };

    // When sync was restored from URL, both panels need time to restore their
    // own URL state before sync subscriptions start propagating changes.
    const isFromUrl = syncFromUrl;

    if (isFromUrl) {
      settlingRef.current = true;
    }

    if (!isFromUrl) {
      // Manual toggle: push left panel state → right panel immediately
      const leftFields = pickSMSyncFields(
        useSingleMoleculeVisualizationStore.getState(),
      );

      propagate(leftFields, null, rightSMVizStore, rightSMDatasetStore);
    }

    // Initialize prev snapshots
    prevLeftRef.current = pickSMSyncFields(
      useSingleMoleculeVisualizationStore.getState(),
    );
    prevRightRef.current = pickSMSyncFields(rightSMVizStore.getState());

    const unsubLeft = useSingleMoleculeVisualizationStore.subscribe((state) => {
      const fields = pickSMSyncFields(state);

      if (settlingRef.current) {
        prevLeftRef.current = fields;

        return;
      }
      propagate(
        fields,
        prevLeftRef.current,
        rightSMVizStore,
        rightSMDatasetStore,
      );
      prevLeftRef.current = fields;
    });

    const unsubRight = rightSMVizStore.subscribe((state) => {
      const fields = pickSMSyncFields(state);

      if (settlingRef.current) {
        prevRightRef.current = fields;

        return;
      }
      propagate(
        fields,
        prevRightRef.current,
        useSingleMoleculeVisualizationStore,
        useSingleMoleculeStore,
      );
      prevRightRef.current = fields;
    });

    // After settling period, take fresh snapshots and enable propagation
    let settleTimer: ReturnType<typeof setTimeout> | undefined;

    if (isFromUrl) {
      settleTimer = setTimeout(() => {
        settlingRef.current = false;
        prevLeftRef.current = pickSMSyncFields(
          useSingleMoleculeVisualizationStore.getState(),
        );
        prevRightRef.current = pickSMSyncFields(rightSMVizStore.getState());
        useSplitScreenStore.getState().setSyncFromUrl(false);
      }, 3000);
    }

    return () => {
      unsubLeft();
      unsubRight();
      if (settleTimer) clearTimeout(settleTimer);
    };
  }, [isActive, rightSMVizStore, rightSMDatasetStore]);
}

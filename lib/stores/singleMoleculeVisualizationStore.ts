import { create } from "zustand";

import {
  getColorForSlot,
  findLowestAvailableSlot,
} from "@/lib/utils/gene-color-palette";

export type MoleculeShape = "circle" | "square";

export interface GeneVisualization {
  gene: string;
  color: string;
  localScale: number;
  showAssigned: boolean;
  showUnassigned: boolean;
  assignedShape: MoleculeShape;
  unassignedShape: MoleculeShape;
  unassignedColor: string;
  unassignedLocalScale: number;
  colorSynced: boolean;
}

export type ViewMode = "2D" | "3D";

/** A camera pose in the scene's coordinates and the view mode it belongs to. */
export interface SMCameraPose {
  position: [number, number, number];
  target: [number, number, number];
  up?: [number, number, number];
  viewMode: ViewMode;
}

interface SingleMoleculeVisualizationState {
  // Selected genes with their visualization properties (visible in scene)
  selectedGenes: Map<string, GeneVisualization>;

  // Genes that appear in legend panel (may be hidden from scene)
  selectedGenesLegend: Set<string>;

  // Cache of gene visualization data for all legend genes (even if hidden)
  geneDataCache: Map<string, GeneVisualization>;

  // Maps gene name to its color slot index
  geneColorSlots: Map<string, number>;

  // Global scale multiplier (affects all genes)
  globalScale: number;
  /** Opacity of every molecule, 0-1. Below 1 they blend, so dense spots
   * build up and stand out when zoomed out. */
  moleculeOpacity: number;

  // Camera view mode
  viewMode: ViewMode;
  /** Where the user moved the camera to, with the view mode they did it in:
   * what a shared link carries. Null until they move it. */
  linkCamera: SMCameraPose | null;
  setLinkCamera: (camera: SMCameraPose | null) => void;
  /** A pose from a shared link, for the scene to take once it is framed. */
  pendingCamera: SMCameraPose | null;
  setPendingCamera: (camera: SMCameraPose | null) => void;

  // Assigned/unassigned molecule visibility
  showAssigned: boolean;
  showUnassigned: boolean;
  // Master show/hide for the whole single-molecule layer (all gene clouds).
  smLayerVisible: boolean;
  sceneRotation: number;
  flipX: boolean;
  flipY: boolean;

  // "Export box" overlay tool — exact-mm rectangle for cropped PNG screenshots.
  exportBoxEnabled: boolean;
  exportBoxWidthMm: number;
  exportBoxHeightMm: number;
  exportBoxCenterPx: { x: number; y: number } | null;
  setExportBoxEnabled: (enabled: boolean) => void;
  setExportBoxWidthMm: (mm: number) => void;
  setExportBoxHeightMm: (mm: number) => void;
  setExportBoxCenterPx: (pos: { x: number; y: number } | null) => void;

  // Actions
  addGene: (gene: string, color?: string, localScale?: number) => void;
  removeGene: (gene: string) => void;
  toggleGeneVisibility: (gene: string) => void;
  soloGene: (gene: string) => void;
  setGeneColor: (gene: string, color: string) => void;
  setGeneLocalScale: (gene: string, scale: number) => void;
  setGlobalScale: (scale: number) => void;
  setMoleculeOpacity: (opacity: number) => void;
  setViewMode: (mode: ViewMode) => void;
  setShowAssigned: (show: boolean) => void;
  setShowUnassigned: (show: boolean) => void;
  setSmLayerVisible: (visible: boolean) => void;
  setGeneShowAssigned: (gene: string, show: boolean) => void;
  setGeneShowUnassigned: (gene: string, show: boolean) => void;
  setGeneAssignedShape: (gene: string, shape: MoleculeShape) => void;
  setGeneUnassignedShape: (gene: string, shape: MoleculeShape) => void;
  setGeneUnassignedColor: (gene: string, color: string) => void;
  setGeneUnassignedLocalScale: (gene: string, scale: number) => void;
  setGeneColorSynced: (gene: string, synced: boolean) => void;
  setSceneRotation: (degrees: number) => void;
  setFlipX: (flip: boolean) => void;
  setFlipY: (flip: boolean) => void;
  clearGenes: () => void;
  /** Fresh-open state for a newly opened dataset (lib/viewer/open-dataset.ts). */
  reset: () => void;
}

export const useSingleMoleculeVisualizationStore =
  create<SingleMoleculeVisualizationState>((set, get) => ({
    selectedGenes: new Map(),
    selectedGenesLegend: new Set(),
    geneDataCache: new Map(),
    geneColorSlots: new Map(),
    globalScale: 1.0,
    moleculeOpacity: 1,
    viewMode: "2D",
    linkCamera: null as SMCameraPose | null,
    pendingCamera: null as SMCameraPose | null,
    showAssigned: true,
    showUnassigned: true,
    smLayerVisible: true,
    sceneRotation: 0,
    flipX: false,
    flipY: false,
    exportBoxEnabled: false,
    exportBoxWidthMm: 1,
    exportBoxHeightMm: 1,
    exportBoxCenterPx: null as { x: number; y: number } | null,

    setExportBoxEnabled: (enabled: boolean) =>
      set({ exportBoxEnabled: enabled }),
    setExportBoxWidthMm: (mm: number) =>
      set({ exportBoxWidthMm: Math.max(0.01, mm) }),
    setExportBoxHeightMm: (mm: number) =>
      set({ exportBoxHeightMm: Math.max(0.01, mm) }),
    setExportBoxCenterPx: (pos: { x: number; y: number } | null) =>
      set({ exportBoxCenterPx: pos }),

    addGene: (gene: string, color?: string, localScale?: number) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newSelectedGenesLegend = new Set(state.selectedGenesLegend);
        const newGeneDataCache = new Map(state.geneDataCache);
        const newGeneColorSlots = new Map(state.geneColorSlots);

        // Assign color by lowest-available-slot if no explicit color provided
        let assignedColor = color;

        if (!assignedColor) {
          let slot = newGeneColorSlots.get(gene);

          if (slot === undefined) {
            const usedSlots = new Set(newGeneColorSlots.values());

            slot = findLowestAvailableSlot(usedSlots);
            newGeneColorSlots.set(gene, slot);
          }
          assignedColor = getColorForSlot(slot);
        } else if (!newGeneColorSlots.has(gene)) {
          // Even with explicit color (URL restore), assign a slot
          const usedSlots = new Set(newGeneColorSlots.values());
          const slot = findLowestAvailableSlot(usedSlots);

          newGeneColorSlots.set(gene, slot);
        }

        const geneViz: GeneVisualization = {
          gene,
          color: assignedColor,
          localScale: localScale || 1.0,
          showAssigned: state.showAssigned,
          showUnassigned: state.showUnassigned,
          assignedShape: "circle",
          unassignedShape: "square",
          unassignedColor: assignedColor,
          unassignedLocalScale: localScale || 1.0,
          colorSynced: true,
        };

        if (!newSelectedGenes.has(gene)) {
          newSelectedGenes.set(gene, geneViz);
        }

        // Also add to legend and cache
        newSelectedGenesLegend.add(gene);
        newGeneDataCache.set(gene, geneViz);

        return {
          selectedGenes: newSelectedGenes,
          selectedGenesLegend: newSelectedGenesLegend,
          geneDataCache: newGeneDataCache,
          geneColorSlots: newGeneColorSlots,
        };
      }),

    removeGene: (gene: string) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newSelectedGenesLegend = new Set(state.selectedGenesLegend);
        const newGeneDataCache = new Map(state.geneDataCache);
        const newGeneColorSlots = new Map(state.geneColorSlots);

        // Remove from visibility, legend, cache, and color slot
        newSelectedGenes.delete(gene);
        newSelectedGenesLegend.delete(gene);
        newGeneDataCache.delete(gene);
        newGeneColorSlots.delete(gene);

        return {
          selectedGenes: newSelectedGenes,
          selectedGenesLegend: newSelectedGenesLegend,
          geneDataCache: newGeneDataCache,
          geneColorSlots: newGeneColorSlots,
        };
      }),

    toggleGeneVisibility: (gene: string) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);

        if (newSelectedGenes.has(gene)) {
          // Gene is visible, hide it (but keep in legend and cache)
          newSelectedGenes.delete(gene);
        } else {
          // Gene is hidden, show it (restore from cache)
          const cachedData = state.geneDataCache.get(gene);

          if (cachedData) {
            newSelectedGenes.set(gene, cachedData);
          }
        }

        return { selectedGenes: newSelectedGenes };
      }),

    // Isolate a single gene: hide every other legend gene (⌘-click on the
    // eye toggle). Re-solo'ing the already-solo'd gene restores everything.
    soloGene: (gene: string) =>
      set((state) => {
        const others = [...state.selectedGenesLegend].filter((g) => g !== gene);
        const alreadySolo =
          others.length > 0 &&
          state.selectedGenes.has(gene) &&
          others.every((g) => !state.selectedGenes.has(g));

        const newSelectedGenes = new Map<string, GeneVisualization>();
        const visibleGenes = alreadySolo
          ? state.selectedGenesLegend
          : new Set([gene]);

        for (const g of visibleGenes) {
          const cachedData = state.geneDataCache.get(g);

          if (cachedData) newSelectedGenes.set(g, cachedData);
        }

        return { selectedGenes: newSelectedGenes };
      }),

    setGeneColor: (gene: string, color: string) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);
        const geneViz =
          newSelectedGenes.get(gene) || newGeneDataCache.get(gene);

        if (geneViz) {
          const updatedGeneViz = geneViz.colorSynced
            ? { ...geneViz, color, unassignedColor: color }
            : { ...geneViz, color };

          // Update in both visible genes (if present) and cache
          if (newSelectedGenes.has(gene)) {
            newSelectedGenes.set(gene, updatedGeneViz);
          }
          newGeneDataCache.set(gene, updatedGeneViz);
        }

        return {
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setGeneLocalScale: (gene: string, scale: number) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);
        const geneViz =
          newSelectedGenes.get(gene) || newGeneDataCache.get(gene);

        if (geneViz) {
          const updatedGeneViz = { ...geneViz, localScale: scale };

          // Update in both visible genes (if present) and cache
          if (newSelectedGenes.has(gene)) {
            newSelectedGenes.set(gene, updatedGeneViz);
          }
          newGeneDataCache.set(gene, updatedGeneViz);
        }

        return {
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setGlobalScale: (scale: number) => set({ globalScale: scale }),
    setMoleculeOpacity: (opacity: number) =>
      set({ moleculeOpacity: Math.min(1, Math.max(0.01, opacity)) }),

    setSmLayerVisible: (visible: boolean) => set({ smLayerVisible: visible }),

    setViewMode: (mode: ViewMode) => set({ viewMode: mode }),
    setLinkCamera: (camera) => set({ linkCamera: camera }),
    setPendingCamera: (camera) => set({ pendingCamera: camera }),

    setShowAssigned: (show: boolean) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);

        for (const [key, geneViz] of newSelectedGenes) {
          newSelectedGenes.set(key, { ...geneViz, showAssigned: show });
        }
        for (const [key, geneViz] of newGeneDataCache) {
          newGeneDataCache.set(key, { ...geneViz, showAssigned: show });
        }

        return {
          showAssigned: show,
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setShowUnassigned: (show: boolean) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);

        for (const [key, geneViz] of newSelectedGenes) {
          newSelectedGenes.set(key, { ...geneViz, showUnassigned: show });
        }
        for (const [key, geneViz] of newGeneDataCache) {
          newGeneDataCache.set(key, { ...geneViz, showUnassigned: show });
        }

        return {
          showUnassigned: show,
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setGeneShowAssigned: (gene: string, show: boolean) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);
        const geneViz =
          newSelectedGenes.get(gene) || newGeneDataCache.get(gene);

        if (geneViz) {
          const updated = { ...geneViz, showAssigned: show };

          if (newSelectedGenes.has(gene)) newSelectedGenes.set(gene, updated);
          newGeneDataCache.set(gene, updated);
        }

        return {
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setGeneShowUnassigned: (gene: string, show: boolean) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);
        const geneViz =
          newSelectedGenes.get(gene) || newGeneDataCache.get(gene);

        if (geneViz) {
          const updated = { ...geneViz, showUnassigned: show };

          if (newSelectedGenes.has(gene)) newSelectedGenes.set(gene, updated);
          newGeneDataCache.set(gene, updated);
        }

        return {
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setGeneAssignedShape: (gene: string, shape: MoleculeShape) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);
        const geneViz =
          newSelectedGenes.get(gene) || newGeneDataCache.get(gene);

        if (geneViz) {
          const updated = { ...geneViz, assignedShape: shape };

          if (newSelectedGenes.has(gene)) newSelectedGenes.set(gene, updated);
          newGeneDataCache.set(gene, updated);
        }

        return {
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setGeneUnassignedShape: (gene: string, shape: MoleculeShape) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);
        const geneViz =
          newSelectedGenes.get(gene) || newGeneDataCache.get(gene);

        if (geneViz) {
          const updated = { ...geneViz, unassignedShape: shape };

          if (newSelectedGenes.has(gene)) newSelectedGenes.set(gene, updated);
          newGeneDataCache.set(gene, updated);
        }

        return {
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setGeneUnassignedColor: (gene: string, color: string) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);
        const geneViz =
          newSelectedGenes.get(gene) || newGeneDataCache.get(gene);

        if (geneViz) {
          const updated = {
            ...geneViz,
            unassignedColor: color,
            colorSynced: false,
          };

          if (newSelectedGenes.has(gene)) newSelectedGenes.set(gene, updated);
          newGeneDataCache.set(gene, updated);
        }

        return {
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setGeneUnassignedLocalScale: (gene: string, scale: number) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);
        const geneViz =
          newSelectedGenes.get(gene) || newGeneDataCache.get(gene);

        if (geneViz) {
          const updated = { ...geneViz, unassignedLocalScale: scale };

          if (newSelectedGenes.has(gene)) newSelectedGenes.set(gene, updated);
          newGeneDataCache.set(gene, updated);
        }

        return {
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setGeneColorSynced: (gene: string, synced: boolean) =>
      set((state) => {
        const newSelectedGenes = new Map(state.selectedGenes);
        const newGeneDataCache = new Map(state.geneDataCache);
        const geneViz =
          newSelectedGenes.get(gene) || newGeneDataCache.get(gene);

        if (geneViz) {
          const updated = synced
            ? { ...geneViz, colorSynced: true, unassignedColor: geneViz.color }
            : { ...geneViz, colorSynced: false };

          if (newSelectedGenes.has(gene)) newSelectedGenes.set(gene, updated);
          newGeneDataCache.set(gene, updated);
        }

        return {
          selectedGenes: newSelectedGenes,
          geneDataCache: newGeneDataCache,
        };
      }),

    setSceneRotation: (degrees: number) => set({ sceneRotation: degrees }),
    setFlipX: (flip: boolean) => set({ flipX: flip }),
    setFlipY: (flip: boolean) => set({ flipY: flip }),

    clearGenes: () =>
      set({
        selectedGenes: new Map(),
        selectedGenesLegend: new Set(),
        geneDataCache: new Map(),
        geneColorSlots: new Map(),
      }),

    // Back to a fresh-open state — called when a new dataset opens into this
    // store (see lib/viewer/open-dataset.ts) so nothing bleeds across.
    reset: () =>
      set({
        selectedGenes: new Map(),
        selectedGenesLegend: new Set(),
        geneDataCache: new Map(),
        geneColorSlots: new Map(),
        globalScale: 1.0,
        moleculeOpacity: 1,
        viewMode: "2D",
        linkCamera: null,
        pendingCamera: null,
        showAssigned: true,
        showUnassigned: true,
        smLayerVisible: true,
        sceneRotation: 0,
        flipX: false,
        flipY: false,
        exportBoxEnabled: false,
        exportBoxWidthMm: 1,
        exportBoxHeightMm: 1,
        exportBoxCenterPx: null,
      }),
  }));

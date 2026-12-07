"use client";

import type { StandardizedDataset } from "@/lib/StandardizedDataset";

import React, { useCallback, useEffect, useMemo, useState } from "react";
import { X, Globe, Eye, EyeOff } from "lucide-react";
import { Popover, PopoverTrigger, PopoverContent } from "@heroui/popover";

import { generateColorPalette } from "@/lib/utils/color-palette";
import {
  usePanelVisualizationStore,
  usePanelDatasetStore,
} from "@/lib/hooks/usePanelStores";
import { GeneScalebar } from "@/components/gene-scalebar";
import { ChannelScalebar } from "@/components/channel-scalebar";
import { LegendColorActions } from "@/components/legend-color-actions";
import { LegendColorJson } from "@/components/legend-color-json";
import { useLegendSelection } from "@/lib/hooks/useLegendSelection";
import { getEffectiveColumnType } from "@/lib/utils/column-type-utils";
import {
  ColorPicker,
  ColorPickerEyeDropper,
  ColorPickerHue,
  ColorPickerOutput,
  ColorPickerSelection,
} from "@/components/ui/shadcn-io/color-picker";

interface VisualizationLegendsProps {
  // When true, render without the outer absolute positioning so the parent
  // can stack this with other legends in a single container.
  embedded?: boolean;
}

export const VisualizationLegends: React.FC<VisualizationLegendsProps> = ({
  embedded = false,
}) => {
  const {
    selectedGene,
    setSelectedGene,
    selectedColumn,
    selectedCelltypes,
    geneEverywhere,
    setGeneEverywhere,
    hiddenCelltypes,
    toggleCelltypeVisibility,
    soloCelltype,
    toggleCelltype,
    setDegTarget,
    setDegTargetAuto,
    setDegPanelOpen,
    mode,
    geneScaleMin,
    geneScaleMax,
    setGeneScaleMin,
    setGeneScaleMax,
    numericalScaleMin,
    numericalScaleMax,
    setNumericalScaleMin,
    setNumericalScaleMax,
    colorPalette: storeColorPalette,
    setColorPalette,
    clusterVersion,
    columnTypeOverrides,
    coexpressEnabled,
    selectedGene2,
    setSelectedGene2,
    coexpressSwapped,
    gene2ScaleMin,
    gene2ScaleMax,
    setGene2ScaleMin,
    setGene2ScaleMax,
    otherSelections,
    clearOtherSelection,
    selectionCombine,
    setSelectionCombine,
    setSelectedColumn,
    colorColumn,
    setColorColumn,
  } = usePanelVisualizationStore();

  const { getCurrentDataset } = usePanelDatasetStore();
  const dataset = getCurrentDataset();
  const [openPopoverCelltype, setOpenPopoverCelltype] = useState<string | null>(
    null,
  );

  // Sync palette with selected cluster + local overrides
  useEffect(() => {
    if (!dataset || !selectedColumn) {
      setColorPalette({});

      return;
    }

    if (!("clusters" in dataset)) {
      setColorPalette({});

      return;
    }

    const standardizedDataset = dataset as StandardizedDataset;
    const selectedCluster = standardizedDataset.clusters?.find(
      (c) => c.column === selectedColumn,
    );

    if (!selectedCluster) {
      setColorPalette({});

      return;
    }

    // If palette is missing (e.g. column was loaded as numerical), generate one
    let basePalette = selectedCluster.palette;

    if (!basePalette || Object.keys(basePalette).length === 0) {
      const uniqueValues = selectedCluster.uniqueValues ?? [
        ...new Set(selectedCluster.values?.map(String) ?? []),
      ];

      basePalette = generateColorPalette(uniqueValues);
    }

    let palette = { ...basePalette };
    const storageKey = `cluster_palette_${standardizedDataset.id}_${selectedColumn}`;

    try {
      const stored = localStorage.getItem(storageKey);

      if (stored) {
        const overrides = JSON.parse(stored);

        palette = { ...palette, ...overrides };
      }
    } catch (error) {
      console.warn(
        "[VisualizationLegends] Failed to load palette overrides:",
        error,
      );
    }

    selectedCluster.palette = palette;
    setColorPalette(palette);
  }, [dataset, selectedColumn, setColorPalette, clusterVersion]);

  const handleClusterColorChange = useCallback(
    (celltype: string, color: string) => {
      if (!dataset || !selectedColumn) return;
      if (!("clusters" in dataset)) return;

      const standardizedDataset = dataset as StandardizedDataset;
      const selectedCluster = standardizedDataset.clusters?.find(
        (c) => c.column === selectedColumn,
      );

      if (!selectedCluster) return;

      const updatedPalette = {
        ...(selectedCluster.palette || {}),
        [celltype]: color,
      };

      selectedCluster.palette = updatedPalette;
      setColorPalette(updatedPalette);

      const storageKey = `cluster_palette_${standardizedDataset.id}_${selectedColumn}`;

      try {
        localStorage.setItem(storageKey, JSON.stringify(updatedPalette));
      } catch (error) {
        console.warn(
          "[VisualizationLegends] Failed to persist palette overrides:",
          error,
        );
      }
    },
    [dataset, selectedColumn, setColorPalette],
  );

  // Check if selected column is numerical
  const isNumericalColumn = useMemo(() => {
    if (!dataset || !selectedColumn) return false;
    if (!("clusters" in dataset)) return false;

    return (
      getEffectiveColumnType(
        selectedColumn,
        dataset as StandardizedDataset,
        columnTypeOverrides,
      ) === "numerical"
    );
  }, [dataset, selectedColumn, clusterVersion, columnTypeOverrides]);

  // Whether this dataset supports DEG (drives the right-click-to-rank action)
  const hasDeStats = useMemo(() => {
    if (!dataset || !("clusters" in dataset)) return false;
    const ds = dataset as StandardizedDataset;

    return !!ds.deStats || (ds.availableDeStatsColumns?.length ?? 0) > 0;
  }, [dataset]);

  // Debug logging removed for performance

  // Don't render if nothing is selected
  const hasGene = !!selectedGene;
  const hasCelltypes = selectedCelltypes.size > 0;
  // The chips in the order they are drawn, which is what a shift range
  // means (lib/hooks/useLegendSelection.ts)
  const celltypeList = useMemo(
    () => Array.from(selectedCelltypes),
    [selectedCelltypes],
  );
  const {
    selected: picked,
    onChipClick,
    clear: clearPicked,
  } = useLegendSelection(celltypeList);
  // A continuous column colouring the cells while a categorical one is open
  // (a gene, or a continuous column opened itself, wins over it)
  const colorBy =
    colorColumn &&
    !selectedGene &&
    !isNumericalColumn &&
    colorColumn !== selectedColumn &&
    dataset &&
    "clusters" in dataset &&
    (dataset as StandardizedDataset).clusters?.some(
      (c) => c.column === colorColumn,
    )
      ? colorColumn
      : null;
  const showScalebar =
    (mode.includes("gene") && selectedGene) ||
    (mode.includes("celltype") &&
      !selectedGene &&
      selectedColumn &&
      isNumericalColumn) ||
    !!colorBy;

  // Selections kept in other columns: with this column's they are one
  // selection across columns (lib/utils/multi-selection.ts)
  const otherColumns = Object.entries(otherSelections).filter(
    ([, values]) => values.length > 0,
  );

  if (!hasGene && !hasCelltypes && !showScalebar && otherColumns.length === 0) {
    return null;
  }

  return (
    <div
      data-ui-overlay
      className={`flex flex-col items-end gap-4 max-w-xs ${embedded ? "" : "absolute right-6 top-24 z-[var(--z-legends)]"}`}
    >
      {/* The continuous column the cells are coloured by */}
      {colorBy && (
        <div className="flex flex-col items-end gap-2">
          <div className="text-xs text-white/70 font-medium">Coloured by</div>
          <button
            className="flex items-center gap-1.5 rounded-full bg-primary px-3 py-1 text-sm font-medium text-white transition-opacity hover:opacity-80"
            data-testid="color-column-chip"
            title="Stop colouring by this column"
            type="button"
            onClick={() => setColorColumn(null)}
          >
            {colorBy}
            <span aria-hidden>×</span>
          </button>
        </div>
      )}

      {/* Selected Gene Badge */}
      {hasGene &&
        (() => {
          const coexpressActive =
            coexpressEnabled && selectedGene && selectedGene2;
          const gene1Color = coexpressActive
            ? coexpressSwapped
              ? "#FF00FF"
              : "#00FF00"
            : null;
          const gene2Color = coexpressActive
            ? coexpressSwapped
              ? "#00FF00"
              : "#FF00FF"
            : null;

          return (
            <div className="flex flex-col items-end gap-2">
              <div className="text-xs text-white/70 font-medium">
                {coexpressActive ? "Co-expression" : "Selected Gene"}
              </div>
              <div className="flex items-center gap-2">
                {/* Show-everywhere toggle — only meaningful while celltypes are
                selected (otherwise the gene already shows on every cell). */}
                {hasCelltypes && (
                  <button
                    className={`flex items-center justify-center w-9 h-9 rounded-full transition-colors ${
                      geneEverywhere
                        ? "bg-blue-500 text-white"
                        : "bg-white/10 text-white/60 hover:bg-white/20"
                    }`}
                    title={
                      geneEverywhere
                        ? "Showing gene on all cells — click to limit to selected celltypes"
                        : "Show gene expression on all cells (ignore celltype selection)"
                    }
                    type="button"
                    onClick={() => setGeneEverywhere(!geneEverywhere)}
                  >
                    <Globe className="w-4 h-4" />
                  </button>
                )}
                <button
                  aria-label={`Remove gene ${selectedGene}`}
                  className="group flex items-center gap-2 px-4 py-2 rounded-full hover:opacity-100 transition-colors cursor-pointer"
                  data-gene={selectedGene ?? ""}
                  data-testid="selected-gene-badge"
                  style={{
                    backgroundColor: coexpressActive
                      ? `${gene1Color}b3` // 70% alpha
                      : "rgb(59 130 246 / 0.7)", // blue-500/70
                  }}
                  type="button"
                  onClick={() => setSelectedGene(null)}
                >
                  <span
                    className="text-xs font-medium"
                    style={{ color: coexpressActive ? "#000000" : "#ffffff" }}
                  >
                    {selectedGene}
                  </span>
                  <X className="w-3.5 h-3.5 text-black/60 group-hover:text-black" />
                </button>
              </div>
              {coexpressActive && (
                <button
                  aria-label={`Remove gene ${selectedGene2}`}
                  className="group flex items-center gap-2 px-4 py-2 rounded-full hover:opacity-100 transition-colors cursor-pointer"
                  style={{ backgroundColor: `${gene2Color}b3` }}
                  type="button"
                  onClick={() => setSelectedGene2(null)}
                >
                  <span className="text-xs font-medium text-black">
                    {selectedGene2}
                  </span>
                  <X className="w-3.5 h-3.5 text-black/60 group-hover:text-black" />
                </button>
              )}
            </div>
          );
        })()}

      {/* Gene/Numerical Scale Bar */}
      {showScalebar && (
        <div className="flex flex-col items-end">
          {coexpressEnabled && selectedGene && selectedGene2 ? (
            <div className="flex items-start gap-3">
              <ChannelScalebar
                color={coexpressSwapped ? "#FF00FF" : "#00FF00"}
                label={selectedGene}
                maxValue={geneScaleMax}
                minValue={geneScaleMin}
                onMaxChange={setGeneScaleMax}
                onMinChange={setGeneScaleMin}
              />
              <ChannelScalebar
                color={coexpressSwapped ? "#00FF00" : "#FF00FF"}
                label={selectedGene2}
                maxValue={gene2ScaleMax}
                minValue={gene2ScaleMin}
                onMaxChange={setGene2ScaleMax}
                onMinChange={setGene2ScaleMin}
              />
            </div>
          ) : mode.includes("gene") && selectedGene ? (
            <GeneScalebar
              maxValue={geneScaleMax}
              minValue={geneScaleMin}
              onMaxChange={setGeneScaleMax}
              onMinChange={setGeneScaleMin}
            />
          ) : (
            <GeneScalebar
              maxValue={numericalScaleMax}
              minValue={numericalScaleMin}
              onMaxChange={setNumericalScaleMax}
              onMinChange={setNumericalScaleMin}
            />
          )}
        </div>
      )}

      {/* Selections kept in other columns */}
      {otherColumns.length > 0 && (
        <div
          className="flex flex-col items-end gap-2"
          data-testid="other-selections"
        >
          <div className="flex items-center gap-1 text-xs text-white/70">
            <span>Cells matching</span>
            {(["any", "all"] as const).map((combine) => (
              <button
                key={combine}
                aria-pressed={selectionCombine === combine}
                className={`rounded-full px-2 py-0.5 font-medium transition-colors ${
                  selectionCombine === combine
                    ? "bg-white text-black"
                    : "bg-white/10 text-white/70 hover:text-white"
                }`}
                title={
                  combine === "any"
                    ? "Cells in any of the selections (union)"
                    : "Cells in every one of the selections (intersection)"
                }
                type="button"
                onClick={() => setSelectionCombine(combine)}
              >
                {combine === "any" ? "Any" : "All"}
              </button>
            ))}
          </div>
          {otherColumns.map(([column, values], i) => {
            const palette =
              (dataset as StandardizedDataset | null)?.clusters?.find(
                (c) => c.column === column,
              )?.palette ?? {};

            return (
              <div key={column} className="flex flex-col items-end gap-1">
                <button
                  className="text-xs text-white/70 font-medium hover:text-white transition-colors"
                  type="button"
                  onClick={() => clearOtherSelection(column)}
                >
                  {column} ({values.length}){i === 0 ? ", border" : ""} - Clear
                </button>
                <div className="flex flex-wrap justify-end gap-1 max-w-xs">
                  {values.map((value) => (
                    // Outlined, as it is drawn: a border round the cell
                    <button
                      key={value}
                      className="rounded-full border-2 bg-black/40 px-3 py-1 text-xs font-medium text-white hover:bg-black/60"
                      data-testid="other-selection-chip"
                      style={{ borderColor: palette[value] ?? "#ffffff" }}
                      title={`Open ${column}`}
                      type="button"
                      onClick={() => setSelectedColumn(column, false)}
                    >
                      {value}
                    </button>
                  ))}
                </div>
              </div>
            );
          })}
        </div>
      )}

      {/* Selected Celltypes Badges */}
      {hasCelltypes && (
        <div className="flex flex-col items-end gap-2">
          <div
            className="text-xs text-white/70 font-medium cursor-pointer hover:text-white transition-colors"
            onClick={() => {
              // Clear all selected celltypes
              Array.from(selectedCelltypes).forEach((celltype) => {
                toggleCelltype(celltype);
              });
            }}
          >
            {selectedColumn || "Celltypes"} ({selectedCelltypes.size}) - Clear
            All
          </div>
          <LegendColorJson
            apply={handleClusterColorChange}
            colors={storeColorPalette}
            known={Object.keys(storeColorPalette)}
          />
          <LegendColorActions
            apply={handleClusterColorChange}
            selected={celltypeList.filter((c) => picked.has(c))}
            taken={Object.values(storeColorPalette)}
            onDone={clearPicked}
          />
          <div className="flex flex-col items-end gap-2 px-3 py-1">
            {Array.from(selectedCelltypes).map((celltype) => {
              const color = storeColorPalette[celltype] || "#888888";
              const hidden = hiddenCelltypes.has(celltype);
              const isPicked = picked.has(celltype);

              return (
                <Popover
                  key={celltype}
                  isOpen={openPopoverCelltype === celltype}
                  onOpenChange={(open) => {
                    if (!open) setOpenPopoverCelltype(null);
                  }}
                >
                  <PopoverTrigger>
                    <div
                      className={`group flex items-center gap-2 px-4 py-2 rounded-full transition-all cursor-pointer hover:scale-105 hover:ring-2 hover:ring-white/60 ${
                        isPicked ? "ring-2 ring-white" : ""
                      }`}
                      data-testid="celltype-chip"
                      style={{
                        backgroundColor: color,
                        opacity: hidden ? 0.4 : 1,
                      }}
                      title={
                        hasDeStats
                          ? "Shift- or \u2318-click to pick several; right-click to rank DEGs for this celltype"
                          : "Shift- or \u2318-click to pick several"
                      }
                      onClick={(e) => {
                        // Shift / \u2318 pick several chips to recolour at once;
                        // a plain click opens this chip's own picker
                        if (onChipClick(celltype, e)) return;
                        setOpenPopoverCelltype(celltype);
                      }}
                      onContextMenu={(e) => {
                        // Right-click → make this the DEG target and open
                        // the DEG panel. No-op (native menu) when the
                        // dataset has no DEG support.
                        if (!hasDeStats) return;
                        e.preventDefault();
                        setDegTarget(celltype);
                        // Manual mode so the right-clicked target sticks.
                        setDegTargetAuto(false);
                        setDegPanelOpen(true);
                      }}
                    >
                      <button
                        className="flex items-center justify-center rounded-full p-1 text-black/60 hover:text-black hover:bg-black/15 cursor-pointer transition-colors"
                        title={
                          hidden
                            ? "Hidden — click to show, ⌘-click to solo"
                            : "Visible — click to hide, ⌘-click to solo"
                        }
                        type="button"
                        onClick={(e) => {
                          e.stopPropagation();
                          if (e.metaKey || e.ctrlKey || e.altKey) {
                            soloCelltype(celltype);
                          } else {
                            toggleCelltypeVisibility(celltype);
                          }
                        }}
                      >
                        {hidden ? (
                          <EyeOff className="w-3 h-3" />
                        ) : (
                          <Eye className="w-3 h-3" />
                        )}
                      </button>
                      <span className="text-xs font-medium text-black cursor-pointer hover:underline">
                        {celltype}
                      </span>
                      <button
                        className="flex items-center justify-center rounded-full p-1 text-black/70 hover:text-black hover:bg-black/15 cursor-pointer transition-colors"
                        type="button"
                        onClick={(e) => {
                          e.stopPropagation();
                          toggleCelltype(celltype);
                        }}
                      >
                        <X className="w-3 h-3" />
                      </button>
                    </div>
                  </PopoverTrigger>
                  <PopoverContent className="glass-panel p-3 w-64">
                    <div className="space-y-3">
                      <div className="flex items-center justify-between">
                        <h4 className="text-sm font-semibold">{celltype}</h4>
                        <button
                          className="text-xs text-white/70 hover:text-white transition-colors"
                          type="button"
                          onClick={() => setOpenPopoverCelltype(null)}
                        >
                          Close
                        </button>
                      </div>
                      <ColorPicker
                        key={celltype}
                        className="rounded-md p-2"
                        value={color}
                        onChange={(value) =>
                          handleClusterColorChange(celltype, value)
                        }
                      >
                        <ColorPickerSelection />
                        <div className="flex items-center gap-2 mt-2">
                          <ColorPickerEyeDropper />
                          <div className="grid w-full gap-1">
                            <ColorPickerHue />
                          </div>
                        </div>
                        <div className="mt-2 text-center">
                          <ColorPickerOutput />
                        </div>
                      </ColorPicker>
                    </div>
                  </PopoverContent>
                </Popover>
              );
            })}
          </div>
        </div>
      )}
    </div>
  );
};

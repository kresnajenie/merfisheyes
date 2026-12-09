"use client";

import React, { useEffect, useMemo, useState } from "react";
import { X, Eye, EyeOff } from "lucide-react";
import { Switch } from "@heroui/switch";
import { Tooltip } from "@heroui/tooltip";
import { Popover, PopoverTrigger, PopoverContent } from "@heroui/popover";
import { Button } from "@heroui/button";
import { Slider } from "@heroui/react";

import {
  usePanelSingleMoleculeVisualizationStore,
  usePanelSingleMoleculeStore,
} from "@/lib/hooks/usePanelStores";
import { VISUALIZATION_CONFIG } from "@/lib/config/visualization.config";
import type { MoleculeShape } from "@/lib/stores/createSingleMoleculeVisualizationStore";
import {
  ColorPicker,
  ColorPickerEyeDropper,
  ColorPickerHue,
  ColorPickerOutput,
  ColorPickerSelection,
} from "@/components/ui/shadcn-io/color-picker";
import { FadeScroll } from "@/components/fade-scroll";
import { LegendColorActions } from "@/components/legend-color-actions";
import { LegendColorJson } from "@/components/legend-color-json";
import { useLegendSelection } from "@/lib/hooks/useLegendSelection";

interface SingleMoleculeLegendsProps {
  // When true, render without the outer absolute positioning so the parent
  // can stack this with other legends in a single container.
  embedded?: boolean;
}

export const SingleMoleculeLegends: React.FC<SingleMoleculeLegendsProps> = ({
  embedded = false,
}) => {
  const {
    selectedGenes,
    selectedGenesLegend,
    geneDataCache,
    removeGene,
    toggleGeneVisibility,
    soloGene,
    setGeneColor,
    setGeneLocalScale,
    setGeneShowAssigned,
    setGeneShowUnassigned,
    setGeneAssignedShape,
    setGeneUnassignedShape,
    setGeneUnassignedColor,
    setGeneUnassignedLocalScale,
    setGeneColorSynced,
  } = usePanelSingleMoleculeVisualizationStore();
  const dataset = usePanelSingleMoleculeStore((state) => {
    const id = state.currentDatasetId;

    return id ? state.datasets.get(id) : null;
  });

  const [openPopoverGene, setOpenPopoverGene] = useState<string | null>(null);
  const [popoverMode, setPopoverMode] = useState<"assigned" | "unassigned">(
    "assigned",
  );

  // Debug logging
  useEffect(() => {
    console.log("[SingleMoleculeLegends] Component mounted/updated");
    console.log(
      "[SingleMoleculeLegends] selectedGenesLegend size:",
      selectedGenesLegend.size,
    );
    console.log(
      "[SingleMoleculeLegends] selectedGenes size:",
      selectedGenes.size,
    );
  }, [selectedGenesLegend, selectedGenes]);

  // The chips in the order they are drawn, which is what a shift range
  // means. Before the early return below: hooks run on every render.
  const legendGeneNames = useMemo(
    () => Array.from(selectedGenesLegend),
    [selectedGenesLegend],
  );
  const {
    selected: picked,
    onChipClick,
    clear: clearPicked,
  } = useLegendSelection(legendGeneNames);

  // Don't render if no genes are in legend
  if (selectedGenesLegend.size === 0) {
    console.log("[SingleMoleculeLegends] No genes in legend, returning null");

    return null;
  }

  // Create array of legend genes with their data and visibility state
  const legendGenesArray = Array.from(selectedGenesLegend).map((gene) => {
    const geneViz = geneDataCache.get(gene);
    const isVisible = selectedGenes.has(gene);

    return { gene, geneViz, isVisible };
  });

  console.log(
    "[SingleMoleculeLegends] Rendering",
    legendGenesArray.length,
    "gene badges",
  );

  const handleRightClick = (e: React.MouseEvent, gene: string) => {
    e.preventDefault();
    setOpenPopoverGene(gene);
  };

  const handleColorChange = (gene: string, color: string) => {
    if (dataset) {
      // Update visualization store immediately
      setGeneColor(gene, color);

      // Update dataset localStorage
      dataset.geneColors[gene] = {
        ...dataset.geneColors[gene],
        color: color,
      };
      const storageKey = `sm_gene_colors_${dataset.id}`;

      try {
        localStorage.setItem(storageKey, JSON.stringify(dataset.geneColors));
      } catch (error) {
        console.warn(
          `[SingleMoleculeLegends] Failed to update localStorage:`,
          error,
        );
      }
    }
  };

  const handleScaleChange = (gene: string, scale: number) => {
    if (dataset) {
      // Update visualization store immediately
      setGeneLocalScale(gene, scale);

      // Update dataset localStorage
      dataset.geneColors[gene] = {
        ...dataset.geneColors[gene],
        size: scale,
      };
      const storageKey = `sm_gene_colors_${dataset.id}`;

      try {
        localStorage.setItem(storageKey, JSON.stringify(dataset.geneColors));
      } catch (error) {
        console.warn(
          `[SingleMoleculeLegends] Failed to update localStorage:`,
          error,
        );
      }
    }
  };

  const handleUnassignedColorChange = (gene: string, color: string) => {
    setGeneUnassignedColor(gene, color);
  };

  // On its own (the molecule viewer) the legend is its own scroll area;
  // embedded, the column it sits in scrolls
  const Root = embedded ? "div" : FadeScroll;

  return (
    <Root
      className={`flex flex-col items-end gap-4 max-w-xs ${embedded ? "" : "absolute right-4 top-24 z-10 max-h-[calc(100%-9rem-var(--points-status-h,0px))] px-2 py-1"}`}
      data-testid={embedded ? undefined : "legends"}
    >
      {/* Selected Genes Badges */}
      <div className="flex flex-col items-end gap-2">
        <div
          className="text-xs text-white/70 font-medium cursor-pointer hover:text-white transition-colors"
          onClick={() => {
            console.log("[SingleMoleculeLegends] Clear All clicked");
            // Clear all legend genes
            Array.from(selectedGenesLegend).forEach((gene) => {
              removeGene(gene);
            });
          }}
        >
          Selected Genes ({selectedGenesLegend.size}) - Clear All
        </div>
        <LegendColorJson
          apply={handleColorChange}
          colors={Object.fromEntries(
            legendGenesArray.flatMap(({ gene, geneViz }) =>
              geneViz ? [[gene, geneViz.color]] : [],
            ),
          )}
          known={legendGeneNames}
        />
        <LegendColorActions
          apply={handleColorChange}
          selected={legendGeneNames.filter((g) => picked.has(g))}
          taken={legendGenesArray.map(({ geneViz }) => geneViz?.color ?? "")}
          onDone={clearPicked}
        />
        <div className="flex flex-col items-end gap-2 px-3 py-1">
          {legendGenesArray.map(({ gene, geneViz, isVisible }) => {
            if (!geneViz) return null;

            console.log(
              "[SingleMoleculeLegends] Rendering badge for gene:",
              gene,
              "color:",
              geneViz.color,
              "visible:",
              isVisible,
            );

            return (
              <Popover
                key={gene}
                isOpen={openPopoverGene === gene}
                placement="left"
                onOpenChange={(open) => {
                  if (!open) setOpenPopoverGene(null);
                }}
              >
                <Tooltip
                  content="Click to change color and size; shift- or \u2318-click to pick several"
                  delay={0}
                  placement="left"
                >
                  <PopoverTrigger>
                    <div
                      className={`group flex items-center gap-2 px-4 py-2 rounded-full transition-all cursor-pointer hover:scale-105 hover:ring-2 hover:ring-white/60 ${
                        picked.has(gene) ? "ring-2 ring-white" : ""
                      }`}
                      data-testid="gene-chip"
                      style={{
                        backgroundColor: isVisible
                          ? geneViz.color
                          : `${geneViz.color}80`, // 50% opacity when hidden
                      }}
                      onClick={(e) => {
                        // Shift / \u2318 pick several chips to recolour at once;
                        // a plain click opens this chip's own picker
                        if (onChipClick(gene, e)) return;
                        setOpenPopoverGene(gene);
                      }}
                    >
                      {/* Eye toggle for visibility — ⌘/Ctrl/Alt-click to solo */}
                      <button
                        className="flex items-center justify-center rounded-full p-1 text-black/60 hover:text-black hover:bg-black/15 cursor-pointer transition-colors"
                        title={
                          isVisible
                            ? "Visible — click to hide, ⌘-click to solo"
                            : "Hidden — click to show, ⌘-click to solo"
                        }
                        type="button"
                        onClick={(e) => {
                          e.stopPropagation();
                          if (e.metaKey || e.ctrlKey || e.altKey) {
                            soloGene(gene);
                          } else {
                            toggleGeneVisibility(gene);
                          }
                        }}
                      >
                        {isVisible ? (
                          <Eye className="w-3 h-3" />
                        ) : (
                          <EyeOff className="w-3 h-3" />
                        )}
                      </button>

                      {/* Gene name with strikethrough when hidden */}
                      <span
                        className={`text-xs font-medium text-black cursor-pointer hover:underline ${!isVisible ? "line-through" : ""}`}
                      >
                        {gene}
                      </span>

                      {/* X button to remove from legend */}
                      <button
                        className="flex items-center justify-center rounded-full p-1 text-black/70 hover:text-black hover:bg-black/15 cursor-pointer transition-colors"
                        type="button"
                        onClick={(e) => {
                          e.stopPropagation();
                          removeGene(gene);
                        }}
                      >
                        <X className="w-3 h-3" />
                      </button>
                    </div>
                  </PopoverTrigger>
                </Tooltip>
                <PopoverContent className="glass-panel p-3 w-64">
                  <div className="space-y-3">
                    {/* Header */}
                    <div className="flex items-center justify-between">
                      <h4 className="text-sm font-semibold">{gene}</h4>
                      <Button
                        isIconOnly
                        className="h-6 w-6 min-w-0"
                        size="sm"
                        variant="light"
                        onPress={() => setOpenPopoverGene(null)}
                      >
                        <X className="w-3 h-3" />
                      </Button>
                    </div>

                    {/* Mode Toggle: Assigned / Unassigned */}
                    {dataset?.hasUnassigned && (
                      <div className="flex gap-1 items-center">
                        <div className="flex gap-1 flex-1">
                          <Button
                            className="flex-1 text-xs"
                            color={
                              popoverMode === "assigned"
                                ? "primary"
                                : "default"
                            }
                            size="sm"
                            variant={
                              popoverMode === "assigned" ? "solid" : "bordered"
                            }
                            onPress={() => setPopoverMode("assigned")}
                          >
                            Assigned
                          </Button>
                          <Button
                            className="flex-1 text-xs"
                            color={
                              popoverMode === "unassigned"
                                ? "primary"
                                : "default"
                            }
                            size="sm"
                            variant={
                              popoverMode === "unassigned"
                                ? "solid"
                                : "bordered"
                            }
                            onPress={() => setPopoverMode("unassigned")}
                          >
                            Unassigned
                          </Button>
                        </div>
                        {/* Per-gene visibility toggle for current mode */}
                        <Tooltip
                          content={
                            popoverMode === "assigned"
                              ? geneViz.showAssigned
                                ? "Hide assigned"
                                : "Show assigned"
                              : geneViz.showUnassigned
                                ? "Hide unassigned"
                                : "Show unassigned"
                          }
                          placement="top"
                        >
                          <div>
                            <Switch
                              isSelected={
                                popoverMode === "assigned"
                                  ? geneViz.showAssigned
                                  : geneViz.showUnassigned
                              }
                              size="sm"
                              onValueChange={(val) =>
                                popoverMode === "assigned"
                                  ? setGeneShowAssigned(gene, val)
                                  : setGeneShowUnassigned(gene, val)
                              }
                            />
                          </div>
                        </Tooltip>
                      </div>
                    )}

                    {/* Sync Colors Toggle */}
                    {dataset?.hasUnassigned && (
                      <div className="flex items-center justify-between">
                        <span className="text-xs text-default-500">
                          Sync colors
                        </span>
                        <Switch
                          isSelected={geneViz.colorSynced}
                          size="sm"
                          onValueChange={(val) =>
                            setGeneColorSynced(gene, val)
                          }
                        />
                      </div>
                    )}

                    {/* Color Picker — switches between assigned/unassigned */}
                    <ColorPicker
                      key={`${gene}-${popoverMode}-${geneViz.colorSynced}`}
                      className="rounded-md p-2"
                      defaultValue={
                        popoverMode === "unassigned"
                          ? geneViz.unassignedColor
                          : geneViz.color
                      }
                      onChange={(color) =>
                        popoverMode === "unassigned"
                          ? handleUnassignedColorChange(gene, color)
                          : handleColorChange(gene, color)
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

                    {/* Size Slider — switches between assigned/unassigned */}
                    <div>
                      <label className="text-xs font-medium mb-1 block">
                        Size:{" "}
                        {popoverMode === "unassigned"
                          ? geneViz.unassignedLocalScale.toFixed(1)
                          : geneViz.localScale.toFixed(1)}
                        x
                      </label>
                      <Slider
                        aria-label="Local dot size"
                        className="w-full"
                        maxValue={
                          VISUALIZATION_CONFIG.SINGLE_MOLECULE_LOCAL_SCALE_MAX
                        }
                        minValue={
                          VISUALIZATION_CONFIG.SINGLE_MOLECULE_LOCAL_SCALE_MIN
                        }
                        size="sm"
                        step={
                          VISUALIZATION_CONFIG.SINGLE_MOLECULE_LOCAL_SCALE_STEP
                        }
                        value={
                          popoverMode === "unassigned"
                            ? geneViz.unassignedLocalScale
                            : geneViz.localScale
                        }
                        onChange={(value) =>
                          popoverMode === "unassigned"
                            ? setGeneUnassignedLocalScale(
                                gene,
                                value as number,
                              )
                            : handleScaleChange(gene, value as number)
                        }
                      />
                      <div className="flex justify-between text-[10px] text-default-400 mt-1">
                        <span>
                          {VISUALIZATION_CONFIG.SINGLE_MOLECULE_LOCAL_SCALE_MIN}
                          x
                        </span>
                        <span>
                          {VISUALIZATION_CONFIG.SINGLE_MOLECULE_LOCAL_SCALE_MAX}
                          x
                        </span>
                      </div>
                    </div>

                    {/* Shape Selector — switches between assigned/unassigned */}
                    <div>
                      <label className="text-xs font-medium mb-1 block">
                        Shape
                      </label>
                      <div className="flex gap-1">
                        {(["circle", "square"] as MoleculeShape[]).map(
                          (shape) => {
                            const currentShape =
                              popoverMode === "unassigned"
                                ? geneViz.unassignedShape
                                : geneViz.assignedShape;

                            return (
                              <Button
                                key={shape}
                                className="flex-1 capitalize text-xs"
                                color={
                                  currentShape === shape
                                    ? "primary"
                                    : "default"
                                }
                                size="sm"
                                variant={
                                  currentShape === shape
                                    ? "solid"
                                    : "bordered"
                                }
                                onPress={() =>
                                  popoverMode === "unassigned"
                                    ? setGeneUnassignedShape(gene, shape)
                                    : setGeneAssignedShape(gene, shape)
                                }
                              >
                                {shape}
                              </Button>
                            );
                          },
                        )}
                      </div>
                    </div>
                  </div>
                </PopoverContent>
              </Popover>
            );
          })}
        </div>
      </div>
    </Root>
  );
};

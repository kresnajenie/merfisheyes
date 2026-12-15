"use client";

import type { CatalogDatasetItem } from "./types";

import { Pagination } from "@heroui/pagination";
import { Spinner } from "@heroui/spinner";

import { ExploreDatasetCard } from "./explore-dataset-card";
import { ExploreDatasetRow } from "./explore-dataset-row";

/** How the results are laid out: rows, cards, or small cards. */
export type ExploreView = "list" | "tile" | "dense";

const VIEW_ICONS: Record<ExploreView, { label: string; path: string }> = {
  list: { label: "List", path: "M4 6h16M4 12h16M4 18h16" },
  tile: {
    label: "Tiles",
    path: "M4 4h7v7H4zM13 4h7v7h-7zM4 13h7v7H4zM13 13h7v7h-7z",
  },
  dense: {
    label: "Small tiles",
    path: "M4 4h4v4H4zM10 4h4v4h-4zM16 4h4v4h-4zM4 10h4v4H4zM10 10h4v4h-4zM16 10h4v4h-4zM4 16h4v4H4zM10 16h4v4h-4zM16 16h4v4h-4z",
  },
};

export function ExploreViewToggle({
  value,
  onChange,
}: {
  value: ExploreView;
  onChange: (next: ExploreView) => void;
}) {
  return (
    <div
      aria-label="Layout"
      className="glass flex rounded-full p-1"
      role="radiogroup"
    >
      {(Object.keys(VIEW_ICONS) as ExploreView[]).map((v) => (
        <button
          key={v}
          aria-checked={value === v}
          aria-label={VIEW_ICONS[v].label}
          className={`flex h-7 w-9 cursor-pointer items-center justify-center rounded-full border-0 ${
            value === v
              ? "bg-white/15 text-foreground"
              : "bg-transparent text-default-500 hover:text-foreground"
          }`}
          role="radio"
          title={VIEW_ICONS[v].label}
          type="button"
          onClick={() => onChange(v)}
        >
          <svg
            className="h-4 w-4"
            fill="none"
            stroke="currentColor"
            strokeLinecap="round"
            strokeLinejoin="round"
            strokeWidth={1.8}
            viewBox="0 0 24 24"
          >
            <path d={VIEW_ICONS[v].path} />
          </svg>
        </button>
      ))}
    </div>
  );
}

interface ExploreDatasetGridProps {
  datasets: CatalogDatasetItem[];
  loading: boolean;
  total: number;
  page: number;
  limit: number;
  onPageChange: (page: number) => void;
  geneHighlight?: string;
  onCardClick?: (dataset: CatalogDatasetItem) => void;
  /** A sidebar sits beside the grid: one column fewer at each width. */
  narrow?: boolean;
  view?: ExploreView;
  /** Controls drawn beside the count (the layout toggle). */
  toolbar?: React.ReactNode;
}

export function ExploreDatasetGrid({
  datasets,
  loading,
  total,
  page,
  limit,
  onPageChange,
  geneHighlight,
  onCardClick,
  narrow = false,
  view = "tile",
  toolbar,
}: ExploreDatasetGridProps) {
  const totalPages = Math.max(1, Math.ceil(total / limit));

  if (!loading && datasets.length === 0) {
    return (
      <p className="text-default-500 text-center py-12">
        No datasets found. Try adjusting your search or filters.
      </p>
    );
  }

  const rangeStart = (page - 1) * limit + 1;
  const rangeEnd = Math.min(page * limit, total);

  return (
    <div className="relative">
      {/* Loading overlay — keeps content visible */}
      {loading && (
        <div className="absolute inset-0 z-10 flex items-start justify-center pt-12 bg-background/50 rounded-xl">
          <Spinner size="lg" />
        </div>
      )}

      <div className={loading ? "opacity-50 pointer-events-none" : ""}>
        <div className="flex items-center justify-between mb-4">
          <p className="text-sm text-default-500">
            Showing {rangeStart.toLocaleString("en-US")}–
            {rangeEnd.toLocaleString("en-US")} of{" "}
            {total.toLocaleString("en-US")} dataset
            {total !== 1 ? "s" : ""}
          </p>
          <div className="flex items-center gap-3">
            {totalPages > 1 && (
              <Pagination
                showControls
                page={page}
                size="sm"
                total={totalPages}
                onChange={onPageChange}
              />
            )}
            {toolbar}
          </div>
        </div>

        {view === "list" ? (
          <div className="flex flex-col gap-2">
            {datasets.map((dataset) => (
              <ExploreDatasetRow key={dataset.id} dataset={dataset} />
            ))}
          </div>
        ) : (
          <div
            className={`grid gap-4 ${
              view === "dense"
                ? "grid-cols-2 sm:grid-cols-3 xl:grid-cols-4 2xl:grid-cols-6"
                : // A sidebar beside the grid takes one column's room
                  narrow
                  ? "grid-cols-1 sm:grid-cols-2 xl:grid-cols-3 2xl:grid-cols-4"
                  : "grid-cols-1 sm:grid-cols-2 lg:grid-cols-3 xl:grid-cols-4"
            }`}
          >
            {datasets.map((dataset) => (
              <ExploreDatasetCard
                key={dataset.id}
                dataset={dataset}
                dense={view === "dense"}
                geneHighlight={geneHighlight}
                onCardClick={onCardClick}
              />
            ))}
          </div>
        )}

        {totalPages > 1 && (
          <div className="flex items-center justify-between mt-8">
            <p className="text-sm text-default-500">
              Page {page} of {totalPages}
            </p>
            <Pagination
              showControls
              page={page}
              total={totalPages}
              onChange={onPageChange}
            />
          </div>
        )}
      </div>
    </div>
  );
}

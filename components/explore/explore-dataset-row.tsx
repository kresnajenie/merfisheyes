"use client";

import type { CatalogDatasetItem } from "./types";

import NextLink from "next/link";

import { catalogPageHref } from "@/lib/explore/links";
import { cardThumbnailUrl } from "@/lib/sddb/thumbnail";

const count = (n: number) =>
  Intl.NumberFormat("en-US", { notation: "compact" }).format(n);

/** A dataset as one line of Explore's list view; a link to its page. */
export function ExploreDatasetRow({
  dataset,
}: {
  dataset: CatalogDatasetItem;
}) {
  const thumbnail = cardThumbnailUrl(dataset);
  const facts = [
    dataset.platform,
    dataset.species,
    dataset.tissue,
    dataset.numCells != null && `${count(dataset.numCells)} cells/molecules`,
    dataset.numGenes != null && `${count(dataset.numGenes)} genes`,
  ].filter(Boolean);

  return (
    <NextLink
      className="glass flex items-center gap-4 rounded-2xl p-2 pr-4 transition-colors hover:border-white/50"
      href={catalogPageHref(dataset)}
    >
      <div className="relative h-14 w-20 shrink-0 overflow-hidden rounded-xl bg-default-200/30">
        {thumbnail && (
          <img
            alt=""
            className="absolute inset-0 h-full w-full object-cover"
            loading="lazy"
            src={thumbnail}
            onError={(e) => {
              e.currentTarget.style.display = "none";
            }}
          />
        )}
      </div>
      <div className="min-w-0 flex-1">
        <h3 className="m-0 truncate text-sm font-semibold text-foreground">
          {dataset.title}
        </h3>
        <p className="m-0 mt-0.5 flex flex-wrap gap-x-4 text-xs text-default-500">
          {facts.map((f) => (
            <span key={String(f)}>{f}</span>
          ))}
        </p>
      </div>
      {dataset.source === "sddb" && (
        <span className="hidden shrink-0 text-xs text-default-400 sm:block">
          SpatialData-DB
        </span>
      )}
    </NextLink>
  );
}

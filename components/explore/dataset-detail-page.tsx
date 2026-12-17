"use client";

import type { CatalogDatasetItem, CatalogDatasetEntry } from "./types";

import { Button } from "@heroui/button";
import { useRouter } from "next/navigation";
import { useEffect, useRef, useState } from "react";

import { METADATA_LABELS } from "./metadata-labels";

import { glassPanel, title } from "@/components/primitives";
import { KIND_LABEL, datasetKind, type DatasetKind } from "@/lib/datasets/kind";
import { entryHref } from "@/lib/explore/links";
import { cardThumbnailUrl } from "@/lib/sddb/thumbnail";

const PANEL = `${glassPanel()} p-5`;
const PANEL_HEADING =
  "m-0 mb-3 text-[11px] font-medium uppercase tracking-[0.12em] text-default-400";
const KIND_DOT: Record<DatasetKind, string> = {
  single_cell: "bg-blue-500",
  single_molecule: "bg-purple-500",
  image: "bg-default-400",
};
/** Shown in the header's byline or tags, so not repeated under Details. */
const IN_HEADER = new Set(["cardUrl"]);

const fmt = (n: number) => n.toLocaleString("en-US");

/**
 * Label for the external-source button. This used to read "View on BIL"
 * unconditionally, which mislabels every non-BIL source. Keep the BIL wording
 * for BIL rows and fall back to the link's own host elsewhere.
 */
function externalLinkLabel(dataset: CatalogDatasetItem): string {
  if (dataset.bilCode) return "View on Brain Image Library";

  try {
    const host = new URL(dataset.externalLink!).hostname.replace(/^www\./, "");

    return `View on ${host}`;
  } catch {
    return "View source";
  }
}

function getEntryHref(entry: CatalogDatasetEntry): string {
  return entryHref(entry) ?? "#";
}

/**
 * Thumbnail for an entry. App datasets resolve LIVE through the thumbnail
 * proxy — `/api/datasets/{id}/thumbnail` always serves the dataset's current
 * image — so an owner changing their thumbnail is reflected here without
 * re-submitting. The entry's stored thumbnailUrl remains the source for
 * BIL/S3 entries (static images, no datasetId) and as a fallback.
 */
function entryThumbnailSrc(entry: CatalogDatasetEntry): string | null {
  if (entry.datasetId) return `/api/datasets/${entry.datasetId}/thumbnail`;

  return entry.thumbnailUrl;
}

/** What scripts/prepare.py records beside a store it wrote. */
interface StoreStats {
  cells?: number;
  genes?: number;
  molecules?: number;
  molecule_genes?: number;
  dims?: number;
  images?: string[];
  de_stats?: string[];
}

/** The `stats.json` beside a store (`<folder>/<name>.zarr`), when there is
 * one: our own pipeline writes it, other stores do not have it. */
function useStoreStats(entry: CatalogDatasetEntry | undefined) {
  const [stats, setStats] = useState<StoreStats | null>(null);
  const url =
    entry?.datasetType === "spatialdata" && entry.s3BaseUrl
      ? entry.s3BaseUrl.replace(/\/+$/, "").replace(/[^/]+$/, "stats.json")
      : null;

  useEffect(() => {
    setStats(null);
    if (!url) return;
    let live = true;

    fetch(url)
      .then((r) => (r.ok ? r.json() : null))
      .then((j) => live && setStats(j))
      .catch(() => {});

    return () => {
      live = false;
    };
  }, [url]);

  return stats;
}

function HoldsRow({
  dot,
  name,
  detail,
  value,
}: {
  dot: string;
  name: string;
  detail?: string;
  value?: string;
}) {
  return (
    <div className="flex items-center gap-3 border-t border-white/10 py-2.5 first:border-t-0">
      <span className={`h-2.5 w-2.5 shrink-0 rounded-full ${dot}`} />
      <div className="min-w-0 flex-1">
        <p className="m-0 text-sm font-medium">{name}</p>
        {detail && <p className="m-0 text-xs text-default-500">{detail}</p>}
      </div>
      {value && (
        <span className="text-sm font-medium tabular-nums">{value}</span>
      )}
    </div>
  );
}

/** What opens the viewer looks the same everywhere on the page. */
const OPEN_PILL =
  "shrink-0 rounded-full bg-primary px-4 py-1.5 text-sm font-medium text-primary-foreground";

/** One part of a dataset with several: picture, name, what it is, Open. */
function EntryRow({
  entry,
  showKind,
  onSelect,
  actions,
}: {
  entry: CatalogDatasetEntry;
  /** Say what the part is: only where a dataset's parts differ in kind. */
  showKind: boolean;
  onSelect?: (entry: CatalogDatasetEntry) => void;
  /** Controls beside the row (e.g. an owner's Remove button). */
  actions?: React.ReactNode;
}) {
  const kind = datasetKind(entry.datasetType);
  const thumbSrc = entryThumbnailSrc(entry);
  const className =
    "glass group flex w-full min-w-0 flex-1 items-center gap-4 rounded-2xl p-2 pr-4 text-left transition-colors hover:border-white/50";
  const body = (
    <>
      <div className="relative h-14 w-20 shrink-0 overflow-hidden rounded-xl bg-default-200/30">
        {thumbSrc && (
          <img
            alt=""
            className="absolute inset-0 h-full w-full object-cover"
            loading="lazy"
            src={thumbSrc}
            onError={(e) => {
              e.currentTarget.style.display = "none";
            }}
          />
        )}
      </div>
      <div className="min-w-0 flex-1">
        <p className="m-0 truncate text-sm font-semibold">{entry.label}</p>
        {showKind && (
          <p className="m-0 mt-0.5 flex items-center gap-2 text-xs text-default-500">
            <span className={`h-2 w-2 rounded-full ${KIND_DOT[kind]}`} />
            {entry.datasetType === "spatialdata"
              ? "SpatialData store"
              : KIND_LABEL[kind]}
          </p>
        )}
      </div>
      <span className={OPEN_PILL}>Open →</span>
    </>
  );

  return (
    <div className="flex items-center gap-2">
      {onSelect ? (
        <button
          className={`${className} cursor-pointer`}
          type="button"
          onClick={() => onSelect(entry)}
        >
          {body}
        </button>
      ) : (
        <a className={className} href={getEntryHref(entry)}>
          {body}
        </a>
      )}
      {actions}
    </div>
  );
}

interface Props {
  dataset: CatalogDatasetItem;
  /** When provided, entry clicks call this instead of navigating to the viewer. */
  onSelectEntry?: (entry: CatalogDatasetEntry) => void;
  /** When provided, the back button calls this instead of router.push("/explore"). */
  onBack?: () => void;
  /** Overrides the back-button label (default "← Back to Explore"). */
  backLabel?: string;
  /** Owner controls (Edit / Submit / …) rendered top-right of the header. */
  headerActions?: React.ReactNode;
  /** Per-entry overlay controls (e.g. an owner's Remove button). */
  entryActions?: (entry: CatalogDatasetEntry) => React.ReactNode;
}

export function DatasetDetailPage({
  dataset,
  onSelectEntry,
  onBack,
  backLabel = "← Back to Explore",
  headerActions,
  entryActions,
}: Props) {
  const router = useRouter();
  const [showAllGenes, setShowAllGenes] = useState(false);
  const [geneFind, setGeneFind] = useState("");
  const [partFind, setPartFind] = useState("");
  const [copied, setCopied] = useState(false);
  const partsRef = useRef<HTMLDivElement>(null);

  const metadata = (dataset.metadata ?? {}) as Record<string, unknown>;
  const genes = dataset.genes ?? [];
  const entries = dataset.entries;
  const only = entries.length === 1 ? entries[0] : undefined;
  const stats = useStoreStats(only);
  const picture =
    cardThumbnailUrl(dataset) ?? (only ? entryThumbnailSrc(only) : null);

  const byline = [
    metadata.investigator,
    metadata.institution,
    metadata.publicationYear,
  ]
    .filter(Boolean)
    .map(String);
  const tags = [
    dataset.species,
    dataset.tissue,
    metadata.sex,
    metadata.age,
    dataset.source === "sddb" && "SpatialData-DB",
    dataset.bilCode && "Brain Image Library",
  ]
    .filter(Boolean)
    .map(String);

  const kinds = (["single_cell", "single_molecule", "image"] as const)
    .map((kind) => ({
      kind,
      n: entries.filter((e) => datasetKind(e.datasetType) === kind).length,
    }))
    .filter((k) => k.n > 0);

  const needle = geneFind.trim().toLowerCase();
  const foundGenes = needle
    ? genes.filter((g) => g.toLowerCase().includes(needle))
    : genes;
  const displayGenes =
    showAllGenes || needle ? foundGenes : foundGenes.slice(0, 50);
  const parts = partFind.trim()
    ? entries.filter((e) =>
        e.label.toLowerCase().includes(partFind.trim().toLowerCase()),
      )
    : entries;
  const details = Object.entries(metadata).filter(
    ([key, value]) => value && !IN_HEADER.has(key),
  );

  const pictureOpen = (
    <span
      className={`${OPEN_PILL} absolute bottom-4 left-4 transition-transform group-hover:scale-105`}
    >
      Open in viewer →
    </span>
  );

  return (
    <div className="space-y-5">
      <div className="flex flex-wrap items-center justify-between gap-2">
        <Button
          className="text-default-500"
          size="sm"
          variant="light"
          onPress={() => (onBack ? onBack() : router.push("/explore"))}
        >
          {backLabel}
        </Button>
        <div className="flex flex-wrap items-center gap-2">
          {dataset.bilCode && (
            <button
              className="glass cursor-pointer rounded-full px-3 py-1 font-mono text-xs"
              title="Copy the Brain Image Library code"
              type="button"
              onClick={() => {
                navigator.clipboard?.writeText(dataset.bilCode!);
                setCopied(true);
                setTimeout(() => setCopied(false), 1500);
              }}
            >
              {copied ? "Copied" : dataset.bilCode}
            </button>
          )}
          {headerActions}
        </div>
      </div>

      <div className="flex flex-wrap items-start justify-between gap-x-6 gap-y-3">
        <div className="min-w-0 flex-1 basis-80">
          {dataset.platform && (
            <p className="m-0 mb-1 text-sm font-medium">
              <span className={title({ color: "violet", size: "sm" })}>
                <span className="text-sm">{dataset.platform}</span>
              </span>
            </p>
          )}
          <h1 className="m-0 text-3xl font-semibold leading-tight">
            {dataset.title}
          </h1>
          {byline.length > 0 && (
            <p className="m-0 mt-2 text-default-500">{byline.join(" · ")}</p>
          )}
          {(tags.length > 0 || dataset.license) && (
            <div className="mt-3 flex flex-wrap gap-1.5">
              {tags.map((t) => (
                <span
                  key={t}
                  className="glass rounded-full px-3 py-0.5 text-xs text-default-600"
                >
                  {t}
                </span>
              ))}
              {dataset.license && (
                <span
                  className={`glass rounded-full px-3 py-0.5 text-xs ${
                    dataset.licenseNoncommercial
                      ? "text-warning"
                      : "text-default-600"
                  }`}
                  title="Licence"
                >
                  {dataset.license}
                </span>
              )}
            </div>
          )}
        </div>
        {only ? (
          onSelectEntry ? (
            <Button
              color="primary"
              radius="full"
              size="lg"
              onPress={() => onSelectEntry(only)}
            >
              Open in viewer →
            </Button>
          ) : (
            <Button
              as="a"
              color="primary"
              href={getEntryHref(only)}
              radius="full"
              size="lg"
            >
              Open in viewer →
            </Button>
          )
        ) : (
          entries.length > 1 && (
            <Button
              color="primary"
              radius="full"
              size="lg"
              onPress={() =>
                partsRef.current?.scrollIntoView({
                  behavior: "smooth",
                  block: "start",
                })
              }
            >
              Choose one of {fmt(entries.length)} datasets ↓
            </Button>
          )
        )}
      </div>

      <div
        className={`grid grid-cols-1 gap-5 ${picture || only ? "lg:grid-cols-[1.15fr_1fr]" : ""}`}
      >
        {(picture || only) && (
          <div className="relative min-h-72 overflow-hidden rounded-3xl border border-white/10 bg-default-200/20">
            {picture && (
              <img
                alt={dataset.title}
                className="absolute inset-0 h-full w-full object-cover"
                src={picture}
                onError={(e) => {
                  e.currentTarget.style.display = "none";
                }}
              />
            )}
            {only &&
              (onSelectEntry ? (
                <button
                  aria-label="Open in viewer"
                  className="group absolute inset-0 cursor-pointer"
                  type="button"
                  onClick={() => onSelectEntry(only)}
                >
                  {pictureOpen}
                </button>
              ) : (
                <a
                  aria-label="Open in viewer"
                  className="group absolute inset-0"
                  href={getEntryHref(only)}
                >
                  {pictureOpen}
                </a>
              ))}
            {only && entryActions && (
              <div className="absolute right-3 top-3">{entryActions(only)}</div>
            )}
          </div>
        )}

        <div className={PANEL}>
          <h2 className={PANEL_HEADING}>What this dataset holds</h2>
          {stats ? (
            <>
              {!!stats.cells && (
                <HoldsRow
                  detail={[
                    stats.genes && `${fmt(stats.genes)} genes`,
                    stats.de_stats?.length &&
                      "clusters with differential expression",
                  ]
                    .filter(Boolean)
                    .join(" · ")}
                  dot={KIND_DOT.single_cell}
                  name="Cells"
                  value={fmt(stats.cells)}
                />
              )}
              {!!stats.molecules && (
                <HoldsRow
                  detail={
                    stats.molecule_genes
                      ? `${fmt(stats.molecule_genes)} genes`
                      : undefined
                  }
                  dot={KIND_DOT.single_molecule}
                  name="Molecules"
                  value={fmt(stats.molecules)}
                />
              )}
              {!!stats.images?.length && (
                <HoldsRow
                  detail={stats.images.join(", ")}
                  dot={KIND_DOT.image}
                  name={stats.images.length > 1 ? "Images" : "Image"}
                  value={fmt(stats.images.length)}
                />
              )}
              <HoldsRow
                detail={`SpatialData store, ${stats.dims === 3 ? "3D" : "2D"}, read in place from S3`}
                dot="border border-default-400"
                name="Format"
              />
            </>
          ) : (
            <>
              {(only || kinds.length > 1) &&
                kinds.map(({ kind, n }) => (
                  <HoldsRow
                    key={kind}
                    dot={KIND_DOT[kind]}
                    name={
                      only?.datasetType === "spatialdata"
                        ? "SpatialData store"
                        : KIND_LABEL[kind]
                    }
                    value={n > 1 ? `${fmt(n)} datasets` : undefined}
                  />
                ))}
              {dataset.numCells != null && (
                <HoldsRow
                  dot="border border-default-400"
                  name="Cells / molecules"
                  value={fmt(dataset.numCells)}
                />
              )}
              {dataset.numGenes != null && (
                <HoldsRow
                  dot="border border-default-400"
                  name="Genes"
                  value={fmt(dataset.numGenes)}
                />
              )}
            </>
          )}
        </div>
      </div>

      {/* The parts of a dataset with several (a project's members, a BIL
          row's sections), each opening on its own. */}
      {entries.length > 1 && (
        <div ref={partsRef} className="scroll-mt-28 space-y-2">
          <div className="flex flex-wrap items-center justify-between gap-3">
            <h2 className="m-0 text-lg font-semibold">
              {fmt(entries.length)} datasets in this project
            </h2>
            {entries.length > 8 && (
              <input
                aria-label="Find a dataset"
                className="glass w-64 rounded-full px-4 py-1.5 text-sm outline-none placeholder:text-default-400"
                placeholder="Find a dataset"
                value={partFind}
                onChange={(e) => setPartFind(e.target.value)}
              />
            )}
          </div>
          {parts.map((entry) => (
            <EntryRow
              key={entry.id}
              actions={entryActions?.(entry)}
              entry={entry}
              showKind={kinds.length > 1}
              onSelect={onSelectEntry}
            />
          ))}
        </div>
      )}

      {dataset.description && (
        <p className="m-0 max-w-4xl leading-relaxed text-default-500">
          {dataset.description}
        </p>
      )}

      {details.length > 0 && (
        <div className={PANEL}>
          <h2 className={PANEL_HEADING}>Details</h2>
          <div className="grid grid-cols-1 gap-x-8 sm:grid-cols-2 lg:grid-cols-3">
            {details.map(([key, value]) => (
              <div key={key} className="border-t border-white/10 py-2.5">
                <p className="m-0 text-xs text-default-400">
                  {METADATA_LABELS[key] || key}
                </p>
                <p className="m-0 text-sm [overflow-wrap:anywhere]">
                  {Array.isArray(value) ? value.join(", ") : String(value)}
                </p>
              </div>
            ))}
          </div>
        </div>
      )}

      {genes.length > 0 && (
        <div className={PANEL}>
          <div className="mb-3 flex flex-wrap items-center justify-between gap-3">
            <h2 className={`${PANEL_HEADING} mb-0`}>
              Genes ({fmt(genes.length)})
            </h2>
            <input
              aria-label="Find a gene"
              className="w-56 rounded-full border border-white/15 bg-black/40 px-4 py-1.5 text-sm outline-none placeholder:text-default-400 focus:border-primary"
              placeholder="Find a gene"
              value={geneFind}
              onChange={(e) => setGeneFind(e.target.value)}
            />
          </div>
          <div className="flex flex-wrap gap-1.5">
            {displayGenes.map((gene) => (
              <span
                key={gene}
                className="rounded-full bg-purple-500/15 px-2.5 py-0.5 text-xs text-purple-200"
              >
                {gene}
              </span>
            ))}
            {needle && foundGenes.length === 0 && (
              <span className="text-sm text-default-500">
                No gene here matches “{geneFind.trim()}”.
              </span>
            )}
          </div>
          {!needle && genes.length > 50 && (
            <Button
              className="mt-3"
              size="sm"
              variant="light"
              onPress={() => setShowAllGenes(!showAllGenes)}
            >
              {showAllGenes
                ? "Show less"
                : `Show all ${fmt(genes.length)} genes`}
            </Button>
          )}
        </div>
      )}

      {/* External links */}
      {(dataset.externalLink ||
        dataset.publicationLink ||
        typeof metadata.cardUrl === "string") && (
        <div className="flex flex-wrap gap-3">
          {typeof metadata.cardUrl === "string" && (
            <Button
              as="a"
              href={metadata.cardUrl}
              rel="noopener noreferrer"
              size="sm"
              target="_blank"
              variant="flat"
            >
              View on SpatialData-DB
            </Button>
          )}
          {dataset.externalLink && (
            <Button
              as="a"
              color="primary"
              href={dataset.externalLink}
              rel="noopener noreferrer"
              size="sm"
              target="_blank"
              variant="flat"
            >
              {externalLinkLabel(dataset)}
            </Button>
          )}
          {dataset.publicationLink && (
            <Button
              as="a"
              href={dataset.publicationLink}
              rel="noopener noreferrer"
              size="sm"
              target="_blank"
              variant="flat"
            >
              Publication
            </Button>
          )}
        </div>
      )}
    </div>
  );
}

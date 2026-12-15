"use client";

import type { CatalogDatasetItem } from "@/components/explore/types";

import { Button } from "@heroui/button";
import { Card, CardBody } from "@heroui/card";
import { useSession } from "next-auth/react";
import Link from "next/link";
import { memo, useState } from "react";
import clsx from "clsx";

import { title, subtitle } from "@/components/primitives";
import { FileUpload } from "@/components/file-upload";
import {
  AnnDataIcon,
  ChunkedIcon,
  CloudIcon,
  MerscopeIcon,
  XeniumIcon,
  ZarrIcon,
} from "@/components/format-icons";
import { FormatGuideButton } from "@/components/format-guide";
import LightRays from "@/components/react-bits/LightRays";
import { LoadFromS3Modal } from "@/components/load-from-s3-modal";
import { catalogPageHref } from "@/lib/explore/links";
import { cardThumbnailUrl } from "@/lib/sddb/thumbnail";

const MemoizedLightRays = memo(LightRays);

// One option in the "where does processing happen" segmented control. Kept
// large and clearly labelled (not a 12px switch) so the choice — and which
// side is active — is obvious at a glance.
function UploadModeOption({
  active,
  label,
  onClick,
}: {
  active: boolean;
  label: string;
  onClick: () => void;
}) {
  return (
    <button
      aria-checked={active}
      className={clsx(
        "px-3.5 py-1.5 rounded-full text-xs md:text-sm font-medium transition-colors duration-200 focus:outline-none focus-visible:ring-2 focus-visible:ring-primary/60 focus-visible:ring-offset-2 focus-visible:ring-offset-black cursor-pointer",
        active
          ? "bg-primary text-white shadow-[0_6px_16px_rgba(59,130,246,0.3)]"
          : "text-default-600 hover:text-foreground",
      )}
      role="radio"
      type="button"
      onClick={onClick}
    >
      {label}
    </button>
  );
}

function LoadFromS3Button({ onClick }: { onClick: () => void }) {
  return (
    <button
      className="inline-flex items-center gap-2 px-4 py-2 rounded-full text-sm border border-default-300 text-default-700 bg-default-100/40 hover:bg-default-200/60 hover:border-primary/40 focus:outline-none focus-visible:ring-2 focus-visible:ring-primary/50 transition-colors"
      type="button"
      onClick={onClick}
    >
      <CloudIcon />
      <span>Load from S3</span>
    </button>
  );
}

/** One example on the homepage: its picture, name and what it is. Opens its page. */
function ExampleCard({ dataset }: { dataset: CatalogDatasetItem }) {
  const thumbnail = cardThumbnailUrl(dataset);
  const facts = [dataset.platform, dataset.species, dataset.tissue].filter(
    Boolean,
  );

  return (
    <Card
      as={Link}
      className="border-none bg-default-100/50 hover:bg-default-200/50 transition-colors"
      href={catalogPageHref(dataset)}
      shadow="none"
    >
      <CardBody className="flex flex-col gap-0 p-0">
        <div className="relative aspect-[16/9] w-full overflow-hidden bg-gradient-to-br from-default-100 to-default-200/40">
          {thumbnail && (
            <img
              alt=""
              className="absolute inset-0 h-full w-full object-cover"
              src={thumbnail}
              onError={(e) => {
                e.currentTarget.style.display = "none";
              }}
            />
          )}
        </div>
        <div className="min-w-0 px-3 py-2.5">
          <p className="truncate text-sm font-medium">{dataset.title}</p>
          <p className="truncate text-xs text-default-500">
            {facts.join(" · ") || "\u00a0"}
          </p>
        </div>
      </CardBody>
    </Card>
  );
}

/** The homepage. `featured` comes with the page (app/page.tsx), already cached. */
export function HomeContent({ featured }: { featured: CatalogDatasetItem[] }) {
  const name = "MERFISH";
  const [isS3ModalOpen, setIsS3ModalOpen] = useState(false);
  const { data: session } = useSession();
  const [serverMode, setServerMode] = useState(false);
  // Optional per-cell label CSV (e.g. a MapMyCells result the user generated
  // themselves). Uploaded with the dataset; the chunk stage merges its columns
  // into obs, with palettes and DE stats like any other cluster column.
  const [annotationCsv, setAnnotationCsv] = useState<File | null>(null);
  const [annotationDragOver, setAnnotationDragOver] = useState(false);

  return (
    <>
      <div className="fixed inset-0 w-full h-full z-0">
        <MemoizedLightRays
          lightSpread={1.0}
          mouseInfluence={0.1}
          pulsating={false}
          rayLength={10}
          raysColor="#5EA2EF"
          raysOrigin="top-center"
          raysSpeed={1.0}
        />
      </div>
      <section className="relative flex justify-center px-4 py-4 md:px-8 lg:py-8">
        <div className="relative z-10 grid w-full max-w-7xl grid-cols-1 gap-10 lg:grid-cols-[minmax(0,1.15fr)_minmax(0,1fr)] lg:items-center xl:gap-14">
          <div className="flex flex-col gap-5">
            <div>
              <h1>
                <span
                  className={title({
                    size: "lg",
                    class: "xl:whitespace-nowrap",
                  })}
                >
                  Bring{" "}
                  <span className={title({ color: "blue", size: "lg" })}>
                    {name}
                  </span>{" "}
                  to Life
                </span>
              </h1>
              <div className={subtitle({ class: "mt-4" })}>
                Explore your{" "}
                <span className="font-bold">cells, molecules and images</span>{" "}
                in one viewer
              </div>
            </div>

            <div className="flex flex-col items-start gap-2">
              <div
                aria-label="Where to process your dataset"
                className="inline-flex items-center gap-1 rounded-full border border-default-200 bg-default-100/40 p-1"
                role="radiogroup"
              >
                <UploadModeOption
                  active={!serverMode}
                  label="Preview in browser"
                  onClick={() => setServerMode(false)}
                />
                <UploadModeOption
                  active={serverMode}
                  label="Upload & process on server"
                  onClick={() => setServerMode(true)}
                />
              </div>

              <p className="text-sm text-default-500">
                {serverMode
                  ? session?.user
                    ? "Uploads to the server; we email you a link when it's ready. Best for large datasets."
                    : "Drop a file, verify with an email code, and we'll email you a link when it's ready."
                  : "Parsed in your browser and opens instantly. Nothing leaves your computer."}
              </p>
            </div>

            {/* The two cards keep one footprint in both modes: the hidden pair
                below sets the height, and in server mode the cell type CSV
                strip takes its room from the cards instead of pushing the
                page down. */}
            <div className="relative">
              <div
                aria-hidden
                className="invisible hidden grid-cols-2 gap-4 sm:grid"
              >
                <div className="aspect-[6/5]" />
                <div className="aspect-[6/5]" />
              </div>
              <div className="flex flex-col gap-2 sm:absolute sm:inset-0">
                <div
                  className={clsx(
                    "grid min-h-0 w-full flex-1 grid-cols-1 gap-4 sm:grid-cols-2 sm:grid-rows-[minmax(0,1fr)]",
                    // the shorter server-mode cards drop their hint line
                    serverMode && "sm:[&_.drop-hint]:hidden",
                  )}
                >
                  <FileUpload
                    annotationCsv={annotationCsv}
                    description=".h5ad, .parquet or .csv"
                    icons={<AnnDataIcon className="text-primary" />}
                    anyFile
                    serverUpload={serverMode}
                    title="File"
                    type="h5ad"
                  />
                  <FileUpload
                    annotationCsv={annotationCsv}
                    description="Xenium, MERSCOPE or .zarr"
                    icons={
                      <>
                        <ZarrIcon />
                        <XeniumIcon />
                        <MerscopeIcon />
                        <ChunkedIcon className="text-primary" />
                      </>
                    }
                    serverUpload={serverMode}
                    title="Folder"
                    type="folder"
                  />
                </div>
                {serverMode ? (
                  <label
                    className={clsx(
                      "flex h-12 shrink-0 cursor-pointer items-center justify-center gap-1.5 rounded-xl border-2 border-dashed px-4 text-sm transition-colors",
                      annotationDragOver
                        ? "border-primary bg-primary/10"
                        : "border-default-300 hover:border-primary/50 hover:bg-default-100/50",
                    )}
                    htmlFor="annotation-csv"
                    title="A MapMyCells result, or any CSV with one row per cell and a label column. Adds cell type columns to the dataset."
                    onDragLeave={() => setAnnotationDragOver(false)}
                    onDragOver={(e) => {
                      e.preventDefault();
                      setAnnotationDragOver(true);
                    }}
                    onDrop={(e) => {
                      e.preventDefault();
                      setAnnotationDragOver(false);
                      setAnnotationCsv(e.dataTransfer.files?.[0] ?? null);
                    }}
                  >
                    {annotationCsv ? (
                      <>
                        <span className="truncate text-default-600">
                          {annotationCsv.name}
                        </span>
                        <button
                          className="shrink-0 underline hover:text-foreground"
                          type="button"
                          onClick={(e) => {
                            e.preventDefault();
                            setAnnotationCsv(null);
                          }}
                        >
                          Remove
                        </button>
                      </>
                    ) : (
                      <span className="truncate text-default-600">
                        <a
                          className="text-primary underline"
                          href="https://knowledge.brain-map.org/mapmycells/process"
                          rel="noreferrer"
                          target="_blank"
                          onClick={(e) => e.stopPropagation()}
                        >
                          MapMyCells
                        </a>{" "}
                        cell type CSV{" "}
                        <span className="text-default-400">
                          (optional): drop a .csv or click to browse
                        </span>
                      </span>
                    )}
                    <input
                      accept=".csv"
                      className="hidden"
                      id="annotation-csv"
                      type="file"
                      onChange={(e) =>
                        setAnnotationCsv(e.target.files?.[0] ?? null)
                      }
                    />
                  </label>
                ) : null}
              </div>
            </div>

            <div className="flex flex-wrap items-center gap-3">
              <LoadFromS3Button onClick={() => setIsS3ModalOpen(true)} />
              <FormatGuideButton group="cell" />
            </div>
          </div>

          <div className="flex flex-col gap-3">
            {featured.length > 0 && (
              <>
                <h2 className="text-lg font-semibold text-foreground">
                  Example datasets
                </h2>
                <div className="grid grid-cols-2 gap-3">
                  {featured.slice(0, 4).map((dataset) => (
                    <ExampleCard key={dataset.id} dataset={dataset} />
                  ))}
                </div>
              </>
            )}
            <Button
              as={Link}
              className="mt-1 w-full font-semibold shadow-[0_6px_24px_rgba(59,130,246,0.35)]"
              color="primary"
              endContent={<span aria-hidden>→</span>}
              href="/explore"
              radius="full"
              size="lg"
            >
              Explore all datasets
            </Button>
          </div>
        </div>
      </section>

      <LoadFromS3Modal
        isOpen={isS3ModalOpen}
        onClose={() => setIsS3ModalOpen(false)}
      />
    </>
  );
}

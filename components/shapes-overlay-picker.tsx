"use client";

import { Button } from "@heroui/button";
import { Input } from "@heroui/input";
import { Hexagon } from "lucide-react";
import { useEffect, useState } from "react";
import { toast } from "react-toastify";

/**
 * Choose the cell outlines drawn with a single cell dataset's cells: a
 * public SpatialData store (or the folder holding it) with a cell-outline
 * shapes element, by its link. Each outline goes to the cell whose centre
 * lies in it (lib/spatialdata/shapesOverlay.ts).
 */
export function ShapesOverlayPicker({
  scDatasetId,
  onChange,
}: {
  scDatasetId: string;
  /** Called once the overlay is set or removed (the viewer reopens). */
  onChange?: () => void;
}) {
  const [current, setCurrent] = useState<string | null>(null);
  const [draft, setDraft] = useState("");
  const [busy, setBusy] = useState(false);

  useEffect(() => {
    let cancelled = false;

    fetch(`/api/datasets/${scDatasetId}/overlay`)
      .then((r) => (r.ok ? r.json() : null))
      .then((d) => {
        if (!cancelled) setCurrent(d?.shapes ?? null);
      })
      .catch(() => {});

    return () => {
      cancelled = true;
    };
  }, [scDatasetId]);

  const save = async (shapes: string | null) => {
    setBusy(true);
    try {
      const res = await fetch(`/api/datasets/${scDatasetId}/overlay`, {
        method: "PATCH",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ shapes }),
      });
      const j = await res.json().catch(() => ({}));

      if (!res.ok) {
        toast.error(j.error ?? "Couldn't save the shapes overlay.");

        return;
      }
      setCurrent(j.shapes ?? null);
      setDraft("");
      toast.success(
        j.shapes ? "Cell outlines overlaid." : "Shapes overlay removed.",
      );
      onChange?.();
    } finally {
      setBusy(false);
    }
  };

  return (
    <div className="flex w-full flex-col gap-3" data-testid="shapes-overlay">
      <div>
        <h3 className="flex items-center gap-1.5 text-sm font-semibold text-foreground">
          <Hexagon aria-hidden className="h-4 w-4 text-primary" />
          Shapes overlay
        </h3>
        <p className="mt-0.5 text-xs text-default-500">
          Draw cell outlines from a public SpatialData store with these cells,
          when you zoom in. Each outline goes to the cell whose centre lies in
          it, so its coordinates must match the cells (the dataset must keep its
          original, un-normalized coordinates).
        </p>
      </div>

      {current ? (
        <div className="flex items-center justify-between gap-3 rounded-lg bg-content2 px-3 py-2">
          <div className="min-w-0">
            <span className="text-[11px] uppercase tracking-wide text-default-400">
              Currently overlaid
            </span>
            <p className="truncate text-sm font-medium text-foreground">
              {current}
            </p>
          </div>
          <Button
            aria-label="Remove shapes overlay"
            className="shrink-0"
            color="danger"
            isDisabled={busy}
            size="sm"
            variant="flat"
            onPress={() => save(null)}
          >
            Remove
          </Button>
        </div>
      ) : null}

      <form
        className="flex gap-2"
        onSubmit={(e) => {
          e.preventDefault();
          void save(draft.trim());
        }}
      >
        <Input
          aria-label="Shapes by link"
          isDisabled={busy}
          placeholder="Add by link: https://bucket.s3.region.amazonaws.com/…/store.zarr"
          size="sm"
          value={draft}
          onValueChange={setDraft}
        />
        <Button
          aria-label="Add shapes by link"
          isDisabled={busy || !draft.trim()}
          size="sm"
          type="submit"
          variant="flat"
        >
          Add
        </Button>
      </form>
    </div>
  );
}

/**
 * What a pasted link holds as cell outlines, for an overlay: one rule for
 * the server (which writes a saved dataset's overlay) and the browser. Plain
 * `fetch`, so it runs in both, the same shape as `imageSource.ts` beside it.
 */
import { CONVENTIONS } from "@/lib/spatialdata/conventions";
import { resolveZarrUrl } from "@/lib/spatialdata/resolveUrl";

export { dataUrlOf } from "./moleculeSource";

/** The store a link leads to, and its cell-outline shapes element. */
export interface ShapesTarget {
  /** The SpatialData store itself: what `mapping.json`'s `shapes` names. */
  url: string;
  /** The element under `shapes/` that holds the cells' outlines. */
  name: string;
}

/**
 * The cell outlines a link offers: a SpatialData store, or a folder holding
 * one, with a shapes element named as cell outlines are
 * (conventions.json). Null when there is none, or the URL can't be read
 * (private, blocked by CORS, a typo).
 */
export async function shapesUrlTarget(
  url: string,
): Promise<ShapesTarget | null> {
  const target = await resolveZarrUrl(url.trim().replace(/\/+$/, ""));

  if (target?.kind !== "spatialdata") return null;
  const nodes: Record<string, unknown> =
    target.root?.consolidated_metadata?.metadata ?? {};
  const names = Object.keys(nodes)
    .filter((key) => /^shapes\/[^/]+$/.test(key))
    .map((key) => key.slice("shapes/".length));
  const name = CONVENTIONS.shapes.cellOutlineElements.find((n) =>
    names.includes(n),
  );

  return name ? { url: target.url, name } : null;
}

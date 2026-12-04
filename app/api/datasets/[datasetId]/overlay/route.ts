import { NextRequest, NextResponse } from "next/server";

import { auth } from "@/lib/auth";
import { datasetKind } from "@/lib/datasets/kind";
import {
  getOverlaySmId,
  getOverlayUrl,
  getOverlayImage,
  getOverlayShapes,
  writeOverlayShapes,
  hasMolecules,
  ownedDataset,
  writeOverlay,
  writeOverlayUrl,
  writeOverlayImage,
  imageOverlayFor,
  type ImageOverlay,
  removeOverlay,
  groupInProject,
} from "@/lib/ingest/overlay";
import { imageUrlTargets } from "@/lib/overlays/imageSource";
import { shapesUrlTarget } from "@/lib/overlays/shapesSource";
import { dataUrlOf, moleculeUrlFormat } from "@/lib/overlays/moleculeSource";

// Manage the overlays on a single-cell dataset the user owns: a
// single-molecule dataset drawn over the cells, and an image drawn under them.
//   GET    → { smDatasetId | null, smUrl | null, image | null, shapes | null }
//   POST   { smDatasetId, force? } | { url, force? } → attach/replace (409 if
//          one exists and !force); a url is a public store, a folder holding
//          one, or a molecule folder, overlaid by its link alone
//   PATCH  { imageDatasetId } | { image: url | null, imageName? } → set or
//          clear the image overlay; a url may be an image, or a store (or a
//          folder holding one) whose image alone is taken — `imageName`
//          picks between several, else the first
//   PATCH  { shapes: url | null } → set or clear the shapes overlay: a public
//          SpatialData store (or a folder holding one) with cell outlines
//   DELETE → detach the molecules (leaves the project grouping and image intact)

export async function GET(
  _req: NextRequest,
  { params }: { params: Promise<{ datasetId: string }> },
) {
  const { datasetId } = await params;

  const image = await getOverlayImage(datasetId);

  return NextResponse.json({
    smDatasetId: await getOverlaySmId(datasetId),
    smUrl: await getOverlayUrl(datasetId),
    image: image?.image ?? null,
    imageDatasetId: image?.imageDatasetId ?? null,
    shapes: await getOverlayShapes(datasetId),
  });
}

export async function PATCH(
  req: NextRequest,
  { params }: { params: Promise<{ datasetId: string }> },
) {
  const session = await auth();

  if (!session?.user?.id) {
    return NextResponse.json({ error: "Not signed in" }, { status: 401 });
  }
  const isAdmin =
    session.user.role === "ADMIN" || session.user.role === "SUPER_ADMIN";
  const { datasetId } = await params;
  const body = await req.json().catch(() => ({}));

  // The shapes overlay, set or cleared on its own
  if ("shapes" in body) {
    let shapes: string | null = null;

    if (body.shapes !== null) {
      const url = dataUrlOf(
        typeof body.shapes === "string" ? body.shapes.trim() : "",
      );
      const found = url ? await shapesUrlTarget(url) : null;

      if (!found) {
        return NextResponse.json(
          {
            error:
              "No cell outlines there. Give a public SpatialData store, or a folder holding one, with a cell-outline shapes element.",
          },
          { status: 400 },
        );
      }
      shapes = found.url;
    }
    const cells = await ownedDataset(datasetId, session.user.id, isAdmin);

    if (!cells) {
      return NextResponse.json({ error: "Dataset not found" }, { status: 404 });
    }
    if (datasetKind(cells.datasetType) !== "single_cell") {
      return NextResponse.json(
        { error: "Overlays attach to single-cell datasets" },
        { status: 400 },
      );
    }
    await writeOverlayShapes(datasetId, shapes);

    return NextResponse.json({ ok: true, shapes });
  }

  let image: ImageOverlay | null = null;

  if (typeof body.imageDatasetId === "string" && body.imageDatasetId) {
    // One of the user's own image datasets
    const owned = await ownedDataset(
      body.imageDatasetId,
      session.user.id,
      isAdmin,
    );

    image = owned && (await imageOverlayFor(owned.id));
    if (!image) {
      return NextResponse.json(
        { error: "Pick an image you own" },
        { status: 400 },
      );
    }
  } else if (body.image !== null) {
    const raw = typeof body.image === "string" ? body.image.trim() : "";
    const url = dataUrlOf(raw);

    if (!url) {
      return NextResponse.json(
        {
          error:
            "Give imageDatasetId, an http(s) image URL, or image: null to remove it",
        },
        { status: 400 },
      );
    }
    // A link may name an image, or a store (or a folder holding one) that
    // has one among its other elements: only its image is overlaid. The
    // element itself is stored, so the viewer opens it as a standalone image.
    const found = await imageUrlTargets(url);

    if (found.length === 0) {
      return NextResponse.json(
        {
          error:
            "No OME-Zarr image there. Give an image, or a SpatialData store or folder holding one — and check it is public.",
        },
        { status: 400 },
      );
    }
    const chosen =
      typeof body.imageName === "string" && body.imageName
        ? found.find((f) => f.name === body.imageName)
        : found[0];

    if (!chosen) {
      return NextResponse.json(
        {
          error: `That store has no image named "${body.imageName}"`,
          images: found.map((f) => f.name),
        },
        { status: 400 },
      );
    }
    image = { image: chosen.url };
  }

  const sc = await ownedDataset(datasetId, session.user.id, isAdmin);

  if (!sc) {
    return NextResponse.json({ error: "Dataset not found" }, { status: 404 });
  }
  if (datasetKind(sc.datasetType) !== "single_cell") {
    return NextResponse.json(
      { error: "Overlays attach to single-cell datasets" },
      { status: 400 },
    );
  }
  await writeOverlayImage(datasetId, image);

  return NextResponse.json({
    ok: true,
    image: image?.image ?? null,
    imageDatasetId: image?.imageDatasetId ?? null,
  });
}

export async function POST(
  req: NextRequest,
  { params }: { params: Promise<{ datasetId: string }> },
) {
  const session = await auth();

  if (!session?.user?.id) {
    return NextResponse.json({ error: "Not signed in" }, { status: 401 });
  }
  const isAdmin =
    session.user.role === "ADMIN" || session.user.role === "SUPER_ADMIN";
  const { datasetId } = await params;
  const body = await req.json().catch(() => ({}));
  const smDatasetId =
    typeof body.smDatasetId === "string" ? body.smDatasetId : "";
  const pasted = typeof body.url === "string" ? dataUrlOf(body.url) : null;
  const force = body.force === true;

  if (!smDatasetId && !pasted) {
    return NextResponse.json(
      { error: "Give smDatasetId, or the url of public molecules" },
      { status: 400 },
    );
  }

  const sc = await ownedDataset(datasetId, session.user.id, isAdmin);

  if (!sc) {
    return NextResponse.json({ error: "Dataset not found" }, { status: 404 });
  }
  if (datasetKind(sc.datasetType) !== "single_cell") {
    return NextResponse.json(
      { error: "Overlays attach to single-cell datasets" },
      { status: 400 },
    );
  }

  // What is overlaid now, by dataset or by link: replaced only when asked
  const existing =
    (await getOverlaySmId(datasetId)) ?? (await getOverlayUrl(datasetId));

  // Public molecules by their link alone: checked where they live, the way
  // the viewer will open them, so a wrong or private link fails here
  if (pasted && !smDatasetId) {
    const linkFormat = await moleculeUrlFormat(pasted);

    if (!linkFormat) {
      return NextResponse.json(
        {
          error:
            "No molecules at that link. Give a public SpatialData store with a points element (or the folder holding it), or a merfisheyes molecule folder, that allows this site in CORS.",
        },
        { status: 400 },
      );
    }
    if (existing && existing !== pasted && !force) {
      return NextResponse.json(
        { error: "overlay_exists", smDatasetId: existing },
        { status: 409 },
      );
    }
    await writeOverlayUrl(datasetId, pasted, linkFormat);

    return NextResponse.json({ ok: true, url: pasted, linkFormat });
  }

  const sm = await ownedDataset(smDatasetId, session.user.id, isAdmin);

  if (!sm || smDatasetId === datasetId || !(await hasMolecules(sm))) {
    return NextResponse.json(
      { error: "Pick a dataset of yours with molecules" },
      { status: 400 },
    );
  }

  if (existing && existing !== smDatasetId && !force) {
    return NextResponse.json(
      { error: "overlay_exists", smDatasetId: existing },
      { status: 409 },
    );
  }

  await writeOverlay(datasetId, smDatasetId);
  const projectId = await groupInProject(
    sc.ownerId ?? session.user.id,
    sc.title ?? "Overlay",
    datasetId,
    smDatasetId,
  );

  return NextResponse.json({ ok: true, smDatasetId, projectId });
}

export async function DELETE(
  _req: NextRequest,
  { params }: { params: Promise<{ datasetId: string }> },
) {
  const session = await auth();

  if (!session?.user?.id) {
    return NextResponse.json({ error: "Not signed in" }, { status: 401 });
  }
  const isAdmin =
    session.user.role === "ADMIN" || session.user.role === "SUPER_ADMIN";
  const { datasetId } = await params;
  const sc = await ownedDataset(datasetId, session.user.id, isAdmin);

  if (!sc) {
    return NextResponse.json({ error: "Dataset not found" }, { status: 404 });
  }
  await removeOverlay(datasetId);

  return NextResponse.json({ ok: true });
}

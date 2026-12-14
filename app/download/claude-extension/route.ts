/**
 * GET /download/claude-extension[?version=x.y.z] — the Claude Desktop
 * extension: a redirect to the newest bundle (or the version asked for) in
 * the public folder lib/extension/download.ts names.
 */
import { NextResponse } from "next/server";

import {
  EXTENSION_BASE,
  latestVersion,
  mcpbUrl,
} from "@/lib/extension/download";

export async function GET(req: Request) {
  const asked = new URL(req.url).searchParams.get("version");
  let version = asked;

  if (!version) {
    try {
      const res = await fetch(`${EXTENSION_BASE}/latest.json`, {
        next: { revalidate: 60 },
      });

      version = res.ok ? latestVersion(await res.json()) : null;
    } catch {
      version = null;
    }
  }
  const url = version ? mcpbUrl(version) : null;

  if (!url)
    return new NextResponse(
      asked
        ? `No extension version "${asked}".`
        : "The extension download is unavailable just now; try again shortly.",
      { status: asked ? 400 : 503, headers: { "content-type": "text/plain" } },
    );

  return NextResponse.redirect(url, 302);
}

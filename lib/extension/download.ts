/**
 * Where the Claude Desktop extension (.mcpb) is downloaded from: the public
 * `.claude-extension/` folder beside the BIL stores and the index, one file per version
 * plus `latest.json` naming the current one. `npm run mcpb:publish` in
 * packages/merfisheyes-mcp writes both (its `MCPB_S3` default is this
 * folder's s3:// form); /download/claude-extension redirects here, so the
 * docs never name a version.
 */
export const EXTENSION_BASE =
  "https://merfisheyes-bil.s3.us-west-2.amazonaws.com/bil-psc-zarr/.claude-extension";

const SEMVER = /^\d+\.\d+\.\d+$/;

/** The address of one version's bundle, or null for something not a version. */
export function mcpbUrl(version: string, base = EXTENSION_BASE): string | null {
  return SEMVER.test(version) ? `${base}/merfisheyes-${version}.mcpb` : null;
}

/** The version `latest.json` names, or null when it names none. */
export function latestVersion(json: unknown): string | null {
  const v = (json as { version?: unknown } | null)?.version;

  return typeof v === "string" && SEMVER.test(v) ? v : null;
}

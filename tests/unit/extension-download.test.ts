import { describe, expect, it } from "vitest";

import {
  EXTENSION_BASE,
  latestVersion,
  mcpbUrl,
} from "@/lib/extension/download";

describe("extension download", () => {
  it("names one version's bundle and refuses anything else", () => {
    expect(mcpbUrl("0.5.10")).toBe(
      `${EXTENSION_BASE}/merfisheyes-0.5.10.mcpb`,
    );
    expect(mcpbUrl("../x")).toBeNull();
    expect(mcpbUrl("latest")).toBeNull();
  });

  it("reads the version latest.json names", () => {
    expect(latestVersion({ version: "0.5.10" })).toBe("0.5.10");
    expect(latestVersion({ version: "0.5" })).toBeNull();
    expect(latestVersion(null)).toBeNull();
  });
});

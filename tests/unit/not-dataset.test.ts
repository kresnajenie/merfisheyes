import { readFileSync } from "node:fs";

import { describe, expect, it } from "vitest";

import {
  REPORT_SUFFIX,
  WORK_SUFFIX,
  inNotDatasetFolder,
  isNotDatasetName,
  isNotDatasetPath,
} from "@/lib/utils/not-dataset";

describe("what is never part of a dataset", () => {
  it("is a dot-folder, __MACOSX or a raw run's work folder", () => {
    for (const n of [
      ".merfisheyes",
      ".DS_Store",
      "__MACOSX",
      "run.work",
      "run.report",
    ])
      expect(isNotDatasetName(n)).toBe(true);
    for (const n of ["run.zarr", "mapping.json", "stats.json", "workspace"])
      expect(isNotDatasetName(n)).toBe(false);
    expect(isNotDatasetPath("out/run.work/final_spots/a.npz")).toBe(true);
    expect(isNotDatasetPath("out/run.zarr/zarr.json")).toBe(false);
  });

  it("judges a file by its folders, not its own name (.zattrs is data)", () => {
    expect(inNotDatasetFolder("ad.zarr/.zattrs")).toBe(false);
    expect(inNotDatasetFolder("out/.merfisheyes/job/log.txt")).toBe(true);
    expect(inNotDatasetFolder("out/run.work/final_report.json")).toBe(true);
  });

  it("names the work folder as scripts/meyes_common.py does", () => {
    const py = readFileSync("scripts/meyes_common.py", "utf8");

    expect(py).toContain(`WORK_SUFFIX = "${WORK_SUFFIX}"`);
    expect(py).toContain(`REPORT_SUFFIX = "${REPORT_SUFFIX}"`);
  });
});

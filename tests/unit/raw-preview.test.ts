import { describe, expect, it } from "vitest";

import { previewFormat, previewReads } from "@/lib/local/raw-preview";
import { wantedFiles } from "@/lib/local/open-preview";

const listing = (name: string, paths: string[]) => ({
  name,
  files: paths.map((path, i) => ({ path, size: 1000 * (i + 1) })),
});

describe("raw data previewed in the browser", () => {
  it("recognises what drag-and-drop does, in the same order", () => {
    const named = (paths: string[]) =>
      paths.map((p) => ({ name: p.split("/").pop()!, webkitRelativePath: `r/${p}` }));

    expect(previewFormat(named(["a.h5ad"]))).toBe("h5ad");
    expect(previewFormat(named(["transcripts.parquet"]))).toBe("molecules");
    expect(previewFormat(named(["cells.csv.gz", "sample.h5ad"]))).toBe("xenium");
    expect(previewFormat(named(["cell_metadata.csv", "cell_by_gene.csv"]))).toBe("merscope");
    expect(previewFormat(named(["spatial/tissue_positions.csv", "x.json"]))).toBeNull();
  });

  it("reads a Xenium export's cells and matrix, never its transcripts or images", () => {
    const { format, files } = wantedFiles(
      listing("run", [
        "cells.csv.gz",
        "cell_feature_matrix.h5",
        "cell_feature_matrix/features.tsv.gz",
        "analysis/clustering/gene_expression_graphclust/clusters.csv",
        "analysis.tar.gz",
        "transcripts.parquet",
        "morphology_focus/ch0000_dapi.ome.tif",
        "cell_boundaries.parquet",
        "experiment.xenium",
      ]),
    );

    expect(format).toBe("xenium");
    expect(files.map((f) => f.path)).toEqual([
      "cells.csv.gz",
      "cell_feature_matrix.h5",
      "cell_feature_matrix/features.tsv.gz",
      "analysis/clustering/gene_expression_graphclust/clusters.csv",
      "analysis.tar.gz",
    ]);
  });

  it("reads a MERSCOPE region's cell tables only", () => {
    const { files } = wantedFiles(
      listing("region_0", [
        "cell_metadata.csv",
        "cell_by_gene.csv",
        "detected_transcripts.csv",
        "images/mosaic_DAPI_z3.tif",
        "cell_boundaries/feature_data_0.hdf5",
      ]),
    );

    expect(files.map((f) => f.path)).toEqual(["cell_metadata.csv", "cell_by_gene.csv"]);
  });

  it("reads one .h5ad of a folder, and a molecule table whole", () => {
    expect(
      wantedFiles(listing("d", ["notes.txt", "a.h5ad", "b.h5ad"])).files.map((f) => f.path),
    ).toEqual(["a.h5ad"]);
    expect(previewReads("molecules", "tx.parquet")).toBe(true);
  });

  it("says what to do when the browser cannot preview it", () => {
    expect(() => wantedFiles(listing("v", ["spatial/tissue_positions.csv", "y.json"]))).toThrow(
      /converted instead/,
    );
  });
});

import { readdirSync, readFileSync } from "node:fs";
import { join } from "node:path";

import { describe, expect, it } from "vitest";

import { GUIDE } from "../src/guide.ts";
import { instructions } from "../src/instructions.ts";
import { PIPELINE_MISSING, setupDescription } from "../src/local/convert.ts";
import { askBeforeConverting, outputQuestion, span } from "../src/tools/analysis.ts";

/**
 * A new session on an account with nothing else — no MERFISHEYES checkout, no
 * other Python, no memory of earlier work — has only what these texts say.
 * Tools first, never a cap: an earlier session that lacked a tool went
 * looking for the repository and its environment without a word to the
 * person; beyond the tools, the agent asks, then may use its own means.
 */
const FORBIDDEN = /checkout|repository|git clone|MERFISHEYES_SCRIPTS_DIR|MERFISHEYES_PYTHON|pip install/i;

function toolTexts(): string {
  const dir = join(import.meta.dirname, "..", "src", "tools");

  return readdirSync(dir)
    .filter((f) => f.endsWith(".ts"))
    .map((f) =>
      readFileSync(join(dir, f), "utf8")
        .replace(/\/\*[\s\S]*?\*\//g, "")
        .replace(/^\s*\/\/.*$/gm, ""),
    )
    .join("\n");
}

describe("what an agent reads keeps it inside the tools", () => {
  it("says tools first, asks beyond them, and where a raw run starts", () => {
    const text = instructions("https://www.merfisheyes.com", true);

    expect(text).toMatch(/Tools first/);
    expect(text).toMatch(/call meyes_setup_converter on their yes/);
    expect(text).toMatch(/check every tool first, then tell them and ask how they would like you to go about it; your own code and tools are welcome then/);
    expect(text).toMatch(/tell the person \(updating it is the simple path\) before working around it/);
    expect(text).not.toMatch(/Never look for/);   // no cap
    expect(text).toMatch(/meyes_raw_check first/);
    expect(GUIDE).toMatch(/## Tools first/);
  });

  it("never points the agent at a checkout, an environment variable or pip", () => {
    const manifest = JSON.parse(
      readFileSync(join(import.meta.dirname, "..", "mcpb", "manifest.json"), "utf8"),
    );
    const said = [
      ...manifest.tools.map((t: { description: string }) => t.description),
      manifest.long_description,
      setupDescription(join(import.meta.dirname, "..", "..", "..", "scripts", "requirements.txt")),
      PIPELINE_MISSING,
      GUIDE,
      instructions("https://www.merfisheyes.com", true),
      toolTexts(),
    ];

    for (const s of said) expect(s).not.toMatch(FORBIDDEN);
  });

  it("hands over the questions to ask before converting a raw run, from the run itself", () => {
    const ask = askBeforeConverting({
      run: "/data/MouseA56",
      per_set: [{ set: "1" }, { set: "2" }],
      conversion_estimate: { store_gb: 12.3, minutes: 23 },
      h5ad_files: ["A56_afterMapMyCell.h5ad"],
      mosaics: [{ folder: "GFP_subset__", sets: 2, channels: ["col0", "col1", "col2"], gb: 4.8, store_gb: 1.8, minutes: 2 }],
    }).join("\n");

    expect(ask).toMatch(/ONE message/);
    expect(ask).toMatch(/all 2 \(1, 2\)/);
    expect(ask).toMatch(/A56_afterMapMyCell\.h5ad/);
    expect(ask).toMatch(/about 12\.3 GB and roughly 20–50 min before images/);
    expect(ask).toMatch(/GFP_subset__ \(3 channels, \+1\.8 GB, under 10 min\)/);
    expect(ask).toMatch(/"unknown" \(they do not know\) or "N\/A"/);
    expect(ask).toMatch(/meyes_open_local with path="\/data\/MouseA56"/);
  });
  it("asks which version of a decoder's final spots, and keeps its cutoff unless asked", () => {
    const est = { molecules: 3.1e9, hours: 5.6, work_gb: 173, store_gb: 58, memory_gb: 120, workers: 14 };
    const check = {
      layout: "final_spots",
      run: "/media/run",
      version: "final_spots4",
      version_chosen: false,
      per_set: [
        { set: "1", fields: 156, groups: 6, molecules_estimated: 4.7e8 },
        { set: "2", fields: 230, groups: 6, molecules_estimated: 4.9e8 },
      ],
      panel: { genes: 1128, blanks: 189, groups: 6 },
      cells: { segmented: true, in_cells: 0.28, median: 5521, cutoffs: [{ cutoff: 5, cells_left_out: 0.001, molecules_left_out: 0 }] },
      outlines: { from: "FineSegmentation/{field}--P1__set{K}_fine3dsegmV2.npz", near: 0.93, fields_with_mask: 156, fields: 156 },
      questions: [
        { key: "final_spots", text: "Which version of the final spots to convert: final_spots4 (6,540 files)", options: {}, suggest: null },
        { key: "score", text: "Score cutoff: the decoder kept molecules scoring ≥ -1.50", options: [], suggest: "keep" },
      ],
      flags: ["only 28% of molecules are in a cell"],
      estimate: est,
      resources: { disk_free_gb: 900, memory_free_gb: 400 },
    };
    const ask = askBeforeConverting(check).join("\n");

    expect(ask).toMatch(/1\. Version: Which version/);
    expect(ask).toMatch(/1,128 genes|1128 genes/);
    expect(ask).toMatch(/Sizes are final_spots4's/);
    expect(ask).toMatch(/≥ -1\.50/);
    expect(ask).toMatch(/only 28%/);
    expect(ask).toMatch(/Cell outlines: from the run's own segmentation, FineSegmentation.*93%/);
    expect(ask).toMatch(/roughly 5\.5–11\.5 h with 14 workers/);
    expect(ask).toMatch(/final_spots \(the version\)/);
    // chosen already: no version question, the call names it
    const chosen = askBeforeConverting({ ...check, version_chosen: true, questions: check.questions.slice(1) }).join("\n");

    expect(chosen).not.toMatch(/Version:/);
    expect(chosen).toMatch(/final_spots \(the version: "final_spots4"\)/);
    // a store converted from them: the remaining sets, with the version it was made from
    const more = askBeforeConverting({
      ...check,
      converted: { store: "/out/run.zarr", sets: ["1"], answers: { final_spots: "/media/run/final_spots4", cluster: true } },
      new_sets: ["2"],
    }).join("\n");

    expect(more).toMatch(/holds sets 1 of \/media\/run; 1 more is there: 2/);
    expect(more).toMatch(/"final_spots":"\/media\/run\/final_spots4"/);
    // no mosaics anywhere: said, no images question
    expect(ask).toMatch(/No mosaics were found in it/);
    expect(ask).not.toMatch(/Images:/);
  });
  it("lists a final-spots run's locations and asks which of its mosaics go under the cells", () => {
    const ask = askBeforeConverting({
      layout: "final_spots",
      run: "/media/Papaya2/run",
      version: "final_spots4",
      version_chosen: true,
      per_set: [{ set: "1", fields: 156, groups: 6, molecules_estimated: 4.7e8 }],
      panel: { genes: 1128, blanks: 189, groups: 6 },
      cells: { segmented: true, in_cells: 0.28, median: 5521, cutoffs: [] },
      outlines: null,
      images: {
        locations: ["/media/Papaya2/run", "/media/Papaya1/run", "/media/bbfish124/run"],
        mosaics: [
          { folder: "P1__HTT_CAG_B_polyA", location: "/media/Papaya2/run", sets: 5, channels: ["col0"], gb: 5.6, store_gb: 2.1, minutes: 5 },
          { folder: "A1_Htt_Nup98", location: "/media/Papaya1/run", sets: 5, channels: ["col0", "col1"], gb: 11.2, store_gb: 4.3, minutes: 5 },
        ],
      },
      questions: [],
      flags: [],
      estimate: { molecules: 4.7e8, hours: 1, work_gb: 10, store_gb: 6, memory_gb: 8, workers: 8 },
      resources: {},
    }).join("\n");

    expect(ask).toMatch(/The run is in 3 locations .*\/media\/Papaya1\/run.*all are read/);
    expect(ask).toMatch(/Images: 2 round\(s\) of mosaics in the run's 3 locations — P1__HTT_CAG_B_polyA \(col0; 5 sets; \+2\.1 GB/);
    expect(ask).toMatch(/A1_Htt_Nup98 \(col0, col1/);
    expect(ask).toMatch(/mosaics \(the rounds chosen; \[\] for none\)/);
    expect(ask).not.toMatch(/no images/i);
    expect(ask).toMatch(/keep_z=true, suggested/);
    expect(ask).toMatch(/also \(only folders of the run the check did not list\), keep_z,/);
  });
  it("offers to add images to a converted store that has none, and carries keep_z", () => {
    const base = {
      layout: "final_spots",
      run: "/media/Papaya2/run",
      version: "final_spots4",
      version_chosen: true,
      versions: [],
      images: { locations: ["/media/Papaya2/run"], mosaics: [{ folder: "A1_Htt", location: "/media/Papaya2/run", sets: 5, channels: ["col0", "col1"], gb: 11, store_gb: 4.3, minutes: 15 }] },
      questions: [{ key: "mosaics", text: "Images: …", options: [], suggest: "all" }],
      estimate: { molecules: 1e9, hours: 1, work_gb: 1, store_gb: 1, memory_gb: 1, workers: 8 },
    };
    const done = askBeforeConverting({
      ...base,
      converted: { store: "/out/run/run.zarr", sets: ["1", "2"], answers: { final_spots: "/media/Papaya2/run/final_spots4", keep_z: true, work: "/out/run/run.work" }, images: [] },
      new_sets: [],
    }).join("\n");

    expect(done).toMatch(/already holds every set/);
    expect(done).toMatch(/run\.zarr has no images, and the run has mosaics: A1_Htt \(2 channels, \+4\.3 GB\)/);
    expect(done).toMatch(/"add_images":true/);
    expect(done).toMatch(/\/out\/run\/run\.work/);
    // with images already: not offered
    const has = askBeforeConverting({
      ...base,
      converted: { store: "/out/run/run.zarr", sets: ["1"], answers: { keep_z: true }, images: ["mosaics"] },
      new_sets: ["2"],
    }).join("\n");

    expect(has).not.toMatch(/add_images/);
    expect(has).toMatch(/"keep_z":true/);
  });
});

describe("the work folder", () => {
  it("is named, sized and explained before a raw run converts", () => {
    const q = outputQuestion(
      { molecules: 3e9, hours: 9, work_gb: 92, store_gb: 37, memory_gb: 20, workers: 8 },
      500,
    );

    expect(q).toMatch(/<name>\.zarr/);
    expect(q).toMatch(/<name>\.work \(about 92 GB, against about 37 GB for the store\)/);
    expect(q).toMatch(/not part of the dataset/);
    expect(q).toMatch(/offer when the conversion ends/);
    expect(q).not.toMatch(/hidden/);
  });
});

describe("time estimates", () => {
  it("are rough ranges, the high end rounded up — never a promise", () => {
    // HttHuman's images: 5,450 field-rounds at 0.7–2 s; it took 62 min, 20 were promised
    expect(span(64, 182)).toBe("roughly 1–3.5 h");
    expect(span(40, 120)).toBe("roughly 40 min–2 h");
    expect(span(12, 34)).toBe("roughly 10–40 min");
    expect(span(3, 8)).toBe("under 10 min");
    expect(span(61, 62)).toBe("roughly 1–1.5 h");
    expect(span(60, 60)).toBe("roughly 1 h or more");
  });

  it("offer images afterwards with a range, not one number divided by workers", () => {
    const text = askBeforeConverting({
      layout: "final_spots",
      run: "/media/Papaya2/run",
      converted: { store: "/out/run/run.zarr", sets: ["1"], answers: {}, images: [] },
      images: { mosaics: [{ folder: "A2", sets: 5, channels: ["a"], gb: 9, store_gb: 3, minutes: 36, minutes_low: 13 }] },
    }).join("\n");

    expect(text).toMatch(/roughly 10–40 min/);
    expect(text).not.toMatch(/with 4 workers/);
  });
});

describe("run-specific questions", () => {
  it("asks which segmentation when two fit, and what several sets are to each other", () => {
    const text = askBeforeConverting({
      layout: "final_spots",
      run: "/media/Papaya2/run",
      per_set: [
        { set: "1", fields: 156, groups: 6, molecules_estimated: 4e8 },
        { set: "2", fields: 230, groups: 6, molecules_estimated: 6e8 },
      ],
      questions: [{ key: "masks", text: "Cell outlines: more than one segmentation in the run fits the molecules — fine3dsegmV2 (91%); nuclei (84%).", options: ["fine3dsegmV2", "nuclei"], suggest: "fine3dsegmV2" }],
      cells: { segmented: true },
    }).join("\n");

    expect(text).toMatch(/more than one segmentation in the run fits/);
    expect(text).toMatch(/serial sections of one sample/);
    const one = askBeforeConverting({
      layout: "final_spots",
      run: "/r",
      per_set: [{ set: "1", fields: 156, groups: 6, molecules_estimated: 4e8 }],
      cells: { segmented: true },
    }).join("\n");

    expect(one).not.toMatch(/serial sections/);
  });
});

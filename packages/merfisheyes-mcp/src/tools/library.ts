import type { McpServer } from "@modelcontextprotocol/server";

import * as z from "zod/v4";

import { CHARACTER_LIMIT } from "../config.ts";
import { join, n, one, responseFormat, text } from "../format.ts";
import { libraryIndex } from "../library/data.ts";
import {
  type Filters,
  type Hit,
  type SearchResult,
  VALUE_COLUMNS,
  hit,
  search,
  values,
} from "../library/search.ts";

/**
 * Research the library (MCP.md pillar B): every live MERFISHEYES dataset —
 * ours and SpatialData-DB's — searched by its metadata and genes, from the
 * published index. One call answers a count, a breakdown and the first
 * rows; no sign-in, and no read of any dataset's own files.
 */

const READ = {
  readOnlyHint: true,
  destructiveHint: false,
  idempotentHint: true,
  openWorldHint: true,
};

const list = z
  .union([z.string(), z.array(z.string())])
  .transform((v) => (Array.isArray(v) ? v : [v]))
  .optional();

/** The filters, bare: meyes_index_values takes them as meyes_find_datasets
 * does without repeating their notes (a tool list is the agent's context). */
const filterBare = {
  organism: list,
  tissue: list,
  disease: list,
  technology: list,
  source: list,
  kind: list,
  metadata_from: list,
  modality: z.string().optional(),
  sex: z.enum(["male", "female"]).optional(),
  age_days_min: z.number().optional(),
  age_days_max: z.number().optional(),
  genotype: z.string().optional(),
  condition: z.string().optional(),
  treatment: z.string().optional(),
  text: z.string().optional(),
  min_cells: z.number().int().min(0).optional(),
  genes_measured: list,
  genes_expressed: z
    .array(
      z.strictObject({
        gene: z.string(),
        min_fraction: z.number().min(0).max(1).default(0.05).describe("0–1 (default 0.05)"),
      }),
    )
    .optional(),
  collapse_rereleases: z.boolean().default(true),
};

const filterNotes: Partial<Record<keyof typeof filterBare, string>> = {
  organism: 'e.g. "mouse", "human", or an NCBITaxon id',
  tissue: 'Name or UBERON id, with everything below it ("brain" finds the hippocampus); organ and system groupings work',
  disease: 'Name or MONDO id, with everything below it; a class ("cancer") or "normal"',
  technology: '"10x_xenium", "MERSCOPE", "Visium HD", "CosMx"… ("merfish" excludes Vizgen\'s MERSCOPE: ask for both when the person means either)',
  source: '"sddb", "bil", "curated", "community"',
  kind: '"single_cell" or "single_molecule"',
  metadata_from: '"store" (checked against the ontologies), "sddb" (curated), "explore" (unchecked text)',
  modality: '"RNA", "protein", "Metabolomics", "Epigenomics"',
  age_days_min: "Days (8 weeks = 56); rows with no age are left out",
  genotype: 'Words it contains, e.g. "APP"',
  text: "Words in the title, description, study, DOI, BIL code, investigator or sample",
  min_cells: "Cells (or spots, bins)",
  genes_measured: 'Symbols or Ensembl ids, all measured: ["Gad1","Slc17a7"]',
  genes_expressed:
    "Detected in at least min_fraction of cells; recorded for ~7,100 datasets (the answer says how many it could not check)",
  collapse_rereleases: "Fold re-releases of the same data into the newest",
};

const filterShape = Object.fromEntries(
  Object.entries(filterBare).map(([k, v]) => {
    const note = filterNotes[k as keyof typeof filterBare];

    return [k, note ? v.describe(note) : v];
  }),
) as typeof filterBare;

function filtersOf(a: Record<string, unknown>): Filters {
  const f = { ...a } as Filters & {
    genes_measured?: string[];
    genes_expressed?: { gene: string; min_fraction: number }[];
  };
  const genes = [
    ...(f.genes_measured ?? []).map((gene) => ({ gene, min_fraction: 0 })),
    ...(f.genes_expressed ?? []),
  ];

  delete f.genes_measured;
  delete f.genes_expressed;

  return genes.length ? { ...f, genes } : f;
}

const TRUST: Record<string, string> = {
  store: "metadata checked, in the store",
  sddb: "SpatialData-DB's curation",
  explore: "Explore's text, not checked",
};

const hitMd = (h: Hit) =>
  [
    `### ${h.title ?? h.id} (${h.id})`,
    `- ${join(h.organism, h.tissue, h.disease && h.disease !== "unknown" && h.disease, h.technology) || "—"}`,
    `- ${n(h.cells)} ${h.obs_unit ?? "cells"} · ${n(h.genes_measured)} features` +
      (h.timepoint ? ` · ${h.timepoint}` : "") +
      (h.sex ? ` · ${h.sex}` : ""),
    ...(h.genotype || h.condition || h.treatment
      ? [
          `- ${join(h.genotype && `genotype ${h.genotype}`, h.condition && `condition ${h.condition}`, h.treatment && `treatment ${h.treatment}`)}`,
        ]
      : []),
    ...(h.gene_stats?.length
      ? [
          `- ${h.gene_stats
            .map(
              (g) =>
                `${g.gene}: ${g.fraction_detected === null ? "measured" : `${(g.fraction_detected * 100).toFixed(1)} % of cells`}${g.total_counts !== null ? `, ${n(Math.round(g.total_counts))} counts` : ""}`,
            )
            .join(" · ")}`,
        ]
      : []),
    `- ${join(h.source, TRUST[h.metadata_from ?? ""] ?? h.metadata_from, h.study_id, h.doi && `doi ${h.doi}`, h.bil_code && `BIL ${h.bil_code}`)}`,
    `- View: ${h.viewer_url ?? "—"} · Page: ${h.page_url ?? "—"}`,
    ...(h.also_published_as?.length
      ? [
          `- Also published as: ${h.also_published_as.map((o) => `${o.id}${o.release ? ` (${o.release})` : ""}`).join(", ")}`,
        ]
      : []),
  ].join("\n");

function render(
  format: "markdown" | "json",
  res: SearchResult,
  offset: number,
  limit: number,
) {
  const build = (k: number) => {
    const items = res.rows.slice(offset, offset + k).map((r) => hit(r, res));
    const next = offset + items.length;
    const page = {
      release: res.release,
      total: res.total,
      notes: res.notes,
      breakdown: res.breakdown,
      count: items.length,
      offset,
      has_more: res.total > next,
      ...(res.total > next ? { next_offset: next } : {}),
      items,
    };

    if (format === "json") return { page, body: JSON.stringify(page, null, 2) };
    const lines = [
      `# ${n(res.total)} dataset${res.total === 1 ? "" : "s"}`,
      `Index ${res.release}.`,
      ...res.notes.map((x) => `- ${x}`),
    ];

    if (res.total) {
      lines.push("", "## Breakdown");
      for (const [facet, vals] of Object.entries(res.breakdown))
        lines.push(
          `- ${facet.replace(/^meyes_/, "")}: ${vals.map((v) => `${v.value} ${n(v.count)}`).join(" · ")}`,
        );
      lines.push(
        "",
        `## Datasets ${offset + 1}–${next} of ${n(res.total)}`,
        "",
        items.map(hitMd).join("\n\n"),
      );
      if (page.has_more)
        lines.push("", `More: call again with offset=${next}.`);
    }

    return { page, body: lines.join("\n") };
  };
  let k = limit;
  let r = build(k);

  while (k > 1 && r.body.length > CHARACTER_LIMIT) {
    k = Math.ceil(k / 2);
    r = build(k);
  }

  return format === "json"
    ? {
        content: [{ type: "text" as const, text: r.body }],
        structuredContent: r.page as unknown as Record<string, unknown>,
      }
    : text(r.body);
}

function failure(e: unknown) {
  return {
    ...text(e instanceof Error ? e.message : String(e)),
    isError: true,
  };
}

export function registerLibraryTools(server: McpServer) {
  server.registerTool(
    "meyes_find_datasets",
    {
      title: "Find datasets in the library",
      description: `Search every public dataset (MERFISHEYES's and SpatialData-DB's, ~12,700) by metadata and genes: how many, how they break down, and the first rows, in one call. For "how many…", "which…", "find datasets with…"; meyes_get_dataset gives one in detail.
Filters AND together; a list inside one is OR. Rarely recorded fields (age, sex, genotype, condition, treatment) leave out rows without them — the notes say how many. Each row says where its metadata comes from and has a viewer link.
Examples:
  - "mouse brain datasets measuring Gad1 and Slc17a7" -> organism="mouse", tissue="brain", genes_measured=["Gad1","Slc17a7"]
  - "adult mouse cortex expressing Rab3b in >5% of cells" -> organism="mouse", tissue="cerebral cortex", age_days_min=56, genes_expressed=[{gene:"Rab3b", min_fraction:0.05}]
Unsure of a spelling: meyes_index_values; an unknown value returns the closest ones.`,
      inputSchema: z.strictObject({
        ...filterShape,
        sort: z
          .enum(["newest", "cells", "title"])
          .default("newest")
          .describe("Order of the rows"),
        limit: z.number().int().min(1).max(50).default(10),
        offset: z.number().int().min(0).default(0),
        response_format: responseFormat,
      }),
      annotations: READ,
    },
    async (a) => {
      try {
        const { sort, limit, offset, response_format, ...rest } = a;
        const index = await libraryIndex();
        const res = await search(index, filtersOf(rest), sort);

        return render(response_format, res, offset, limit);
      } catch (e) {
        return failure(e);
      }
    },
  );

  server.registerTool(
    "meyes_index_values",
    {
      title: "List the values of a field",
      description: `The values one field takes across the library, most common first, with counts — optionally among the datasets that match filters (the same filters as meyes_find_datasets). Use it to spell a filter value, or to answer "which tissues/technologies/diseases are there for X".`,
      inputSchema: z.strictObject({
        column: z.enum(VALUE_COLUMNS).describe("The field to list"),
        containing: z
          .string()
          .optional()
          .describe("Only values containing this text, case-insensitive"),
        ...filterBare,
        limit: z.number().int().min(1).max(200).default(50),
        response_format: responseFormat,
      }),
      annotations: READ,
    },
    async (a) => {
      try {
        const { column, containing, limit, response_format, ...rest } = a;
        const index = await libraryIndex();
        const f = filtersOf(rest);
        const filtered = Object.values(f).some(
          (v) => v !== undefined && v !== true,
        );
        const res = filtered
          ? await search(index, f)
          : { rows: index.rows, total: index.rows.length, notes: [] };
        const all = values(res.rows, column, containing);
        const items = all.slice(0, limit);
        const data = {
          release: index.release,
          column,
          datasets: res.total,
          distinct: all.length,
          notes: res.notes,
          items,
        };

        return one(response_format, data, () =>
          [
            `# ${column}: ${n(all.length)} value${all.length === 1 ? "" : "s"} over ${n(res.total)} datasets`,
            ...res.notes.map((x) => `- ${x}`),
            "",
            ...items.map((v) => `- ${v.value} (${n(v.count)})`),
            ...(all.length > items.length
              ? [
                  `- … ${n(all.length - items.length)} more; raise limit or use containing`,
                ]
              : []),
          ].join("\n"),
        );
      } catch (e) {
        return failure(e);
      }
    },
  );
}

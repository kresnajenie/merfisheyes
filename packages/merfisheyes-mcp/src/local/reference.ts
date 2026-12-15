import { createWriteStream, existsSync, mkdirSync, renameSync, statSync, statfsSync } from "node:fs";
import { dirname, join, resolve } from "node:path";
import { Readable } from "node:stream";
import { pipeline } from "node:stream/promises";

/**
 * MapMyCells' reference files, as the Allen Institute publishes them (the
 * Allen Brain Cell Atlas, a public bucket), laid out as
 * scripts/map_my_cell.py's TAXONOMY_CONFIG names them: <folder>/<species>/….
 * Downloaded only when the person has none of their own and says yes to the
 * size (RAW-MERFISH 6, 2026-12-13). Sizes checked 2026-12-13 (HEAD).
 */
const ABC = "https://allen-brain-cell-atlas.s3.us-west-2.amazonaws.com";

type RefFile = { name: string; url: string; bytes: number };

export const REFERENCES: Record<"mouse" | "human", { what: string; files: RefFile[] }> = {
  mouse: {
    what: "the Allen whole mouse brain taxonomy (ABC atlas, CCN20230722)",
    files: [
      { name: "mouse/precomputed_stats_ABC_revision_230821.h5", url: `${ABC}/mapmycells/WMB-10X/20240831/precomputed_stats_ABC_revision_230821.h5`, bytes: 1_376_366_584 },
      { name: "mouse/mouse_markers_230821.json", url: `${ABC}/mapmycells/WMB-10X/20240831/mouse_markers_230821.json`, bytes: 13_510_292 },
      { name: "mouse/gene.csv", url: `${ABC}/metadata/WMB-10X/20231215/gene.csv`, bytes: 2_297_493 },
    ],
  },
  human: {
    what: "the Allen whole human brain taxonomy (Siletti et al. 2023, CCN202210140)",
    files: [
      { name: "human/precomputed_stats.siletti.training.h5", url: `${ABC}/mapmycells/WHB-10Xv3/20240831/precomputed_stats.siletti.training.h5`, bytes: 8_724_563_136 },
      { name: "human/query_markers.n10.20240221800.json", url: `${ABC}/mapmycells/WHB-10Xv3/20240831/query_markers.n10.20240221800.json`, bytes: 2_090_976 },
      { name: "human/gene.csv", url: `${ABC}/metadata/WHB-10Xv3/20240330/gene.csv`, bytes: 4_229_521 },
    ],
  },
};

export type Species = keyof typeof REFERENCES;

/** A species' download in GB, one decimal (mouse 1.4, human 8.7). */
export function referenceGb(species: Species): number {
  return Math.round(REFERENCES[species].files.reduce((t, f) => t + f.bytes, 0) / 1e8) / 10;
}

/** What the agent offers when the person has no reference of their own. */
export function referenceOffer(): string {
  return `If they have none, offer to download the Allen Institute's own reference with meyes_get_reference: mouse ${referenceGb("mouse")} GB (${REFERENCES.mouse.what}), human ${referenceGb("human")} GB (${REFERENCES.human.what}). Say the size and ask where it should go; download only on their yes.`;
}

/**
 * Download `species` into `folder` (<folder>/<species>/…): a file already
 * there at its full size is kept, a partial one (.part) is resumed, and each
 * is checked against its published size. Refuses when the disk lacks room.
 */
export async function downloadReference(
  folder: string,
  species: Species[],
  onLine: (l: string) => void = () => {},
  fetcher: typeof fetch = fetch,
): Promise<{ folder: string; species: Species[]; gb: number }> {
  const root = resolve(folder);
  const files: RefFile[] = species.flatMap((s) => REFERENCES[s].files);
  const left = files.reduce((t, f) => {
    const have = existsSync(join(root, f.name)) ? statSync(join(root, f.name)).size : 0;

    return t + (have === f.bytes ? 0 : f.bytes - (existsSync(`${join(root, f.name)}.part`) ? statSync(`${join(root, f.name)}.part`).size : 0));
  }, 0);

  mkdirSync(root, { recursive: true });
  const free = (() => {
    try {
      const s = statfsSync(root);

      return s.bavail * s.bsize;
    } catch {
      return Infinity;
    }
  })();

  if (left > free - 1e9)
    throw new Error(`${root} has ${(free / 1e9).toFixed(1)} GB free; the reference needs ${(left / 1e9).toFixed(1)} GB more (and 1 GB to spare). Ask the person for another folder.`);
  for (const f of files) {
    const target = join(root, f.name);
    const part = `${target}.part`;

    if (existsSync(target) && statSync(target).size === f.bytes) {
      onLine(`${f.name}: already there`);
      continue;
    }
    mkdirSync(dirname(target), { recursive: true });
    const from = existsSync(part) ? statSync(part).size : 0;
    const r = await fetcher(f.url, from ? { headers: { Range: `bytes=${from}-` } } : {});

    if (!r.ok || !r.body) throw new Error(`${f.url} answered HTTP ${r.status}`);
    const resumed = from > 0 && r.status === 206;
    let got = resumed ? from : 0;
    let said = 0;
    const body = Readable.fromWeb(r.body as never);

    body.on("data", (c: Buffer) => {
      got += c.length;
      const pct = Math.floor((100 * got) / f.bytes);

      if (pct >= said + 10) {
        said = pct - (pct % 10);
        onLine(`${f.name}: ${said}% of ${(f.bytes / 1e9).toFixed(1)} GB`);
      }
    });
    await pipeline(body, createWriteStream(part, { flags: resumed ? "a" : "w" }));
    const size = statSync(part).size;

    if (size !== f.bytes)
      throw new Error(`${f.name}: ${size} bytes downloaded, ${f.bytes} published — call again to resume.`);
    renameSync(part, target);
    onLine(`${f.name}: done`);
  }

  return { folder: root, species, gb: Math.round(files.reduce((t, f) => t + f.bytes, 0) / 1e8) / 10 };
}

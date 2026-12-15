/**
 * Point Explore rows at their reprocessed SpatialData store, changing nothing
 * but each row's entries.
 *
 * Background: the BIL and marmoset rows were published with one entry per
 * legacy folder (`bil-psc-data2/<code>/meyes_output`, `sm_output`, one pair
 * per section). Each was reprocessed into one store,
 * `bil-psc-zarr/<code>/<name>.zarr`. The admin import cannot make this change:
 * it rewrites the whole row from the file and reads genes from a chunked
 * folder's files, which a store does not have.
 *
 * Input is a catalog-import JSON as scripts/bil-scripts/build_bil_catalog.py
 * writes it. Only `bilCode` and the `spatialdata` entries are read from it;
 * title, metadata, publishing flags, genes and the row's thumbnail stay as
 * they are in the database. A new entry with no thumbnail of its own takes
 * the first old entry's, so the row's page keeps its picture.
 *
 *   npx tsx scripts/repoint-catalog-stores.ts <catalog.json> --env=.env --direct
 *   npx tsx scripts/repoint-catalog-stores.ts <catalog.json> --env=.env --direct --apply --backup=<out.json>
 *   npx tsx scripts/repoint-catalog-stores.ts --restore=<out.json> --env=.env --direct --apply
 *
 * Without --apply nothing is written. --apply needs --backup: the entries
 * about to be replaced are written there first, and --restore puts them back.
 * A row is skipped when it is not in this database, when it already lists
 * exactly these stores, or when a store's zarr.json does not answer.
 *
 * The env file is read literally, like scripts/snapshot-sddb-rows.ts: never
 * `source` .env.prod in a shell. Keep production backups out of the repo.
 */
import { readFileSync, writeFileSync } from "fs";

const arg = (name: string) =>
  process.argv.find((a) => a.startsWith(`--${name}=`))?.slice(name.length + 3);
const file = process.argv[2]?.startsWith("--") ? undefined : process.argv[2];
const envFile = arg("env");
const backupFile = arg("backup");
const restoreFile = arg("restore");
const apply = process.argv.includes("--apply");

if (!file && !restoreFile) {
  throw new Error(
    "usage: repoint-catalog-stores.ts <catalog.json> [--env=<file>] [--direct] [--apply --backup=<out.json>]",
  );
}
if (apply && !restoreFile && !backupFile) {
  throw new Error("--apply needs --backup=<out.json>");
}
if (envFile) {
  for (const line of readFileSync(envFile, "utf8").split("\n")) {
    const m = /^([A-Z_]+)=(.*)$/.exec(line);

    if (m) process.env[m[1]] = m[2].replace(/^"|"$/g, "");
  }
  if (process.argv.includes("--direct") && process.env.DIRECT_URL) {
    process.env.DATABASE_URL = process.env.DIRECT_URL;
  }
}

interface Entry {
  label: string;
  datasetType: string;
  s3BaseUrl: string | null;
  datasetId?: string | null;
  thumbnailUrl?: string | null;
  sortOrder?: number;
}

interface BackupRow {
  id: string;
  bilCode: string | null;
  entries: (Entry & { id: string; catalogId: string })[];
}

const clean = (url: string | null | undefined) =>
  (url ?? "").replace(/\/+$/, "");

async function storeAnswers(url: string): Promise<boolean> {
  try {
    return (await fetch(`${clean(url)}/zarr.json`, { method: "HEAD" })).ok;
  } catch {
    return false;
  }
}

async function main() {
  // The database only now: the env is loaded, so the client sees DATABASE_URL.
  const { prisma } = await import("../lib/prisma");
  const host = /@([^/:?]+)/.exec(process.env.DATABASE_URL ?? "")?.[1];
  const user = /\/\/([^:@]+)/.exec(process.env.DATABASE_URL ?? "")?.[1];

  console.log(`database: ${user}@${host}${apply ? "" : "   (dry run)"}`);

  if (restoreFile) {
    const { rows } = JSON.parse(readFileSync(restoreFile, "utf8")) as {
      rows: BackupRow[];
    };

    for (const row of rows) {
      console.log(`restore ${row.bilCode ?? row.id}: ${row.entries.length} entries`);
      if (!apply) continue;
      await prisma.$transaction([
        prisma.catalogDatasetEntry.deleteMany({ where: { catalogId: row.id } }),
        prisma.catalogDatasetEntry.createMany({ data: row.entries }),
      ]);
    }
    console.log(`${rows.length} rows ${apply ? "restored" : "would be restored"}`);
    await prisma.$disconnect();

    return;
  }

  const parsed = JSON.parse(readFileSync(file!, "utf8"));
  const items: { bilCode?: string; entries?: Entry[] }[] = Array.isArray(parsed)
    ? parsed
    : parsed.items;
  const wanted = new Map<string, Entry[]>();

  for (const item of items) {
    const stores = (item.entries ?? []).filter(
      (e) => e.datasetType === "spatialdata" && e.s3BaseUrl,
    );

    if (item.bilCode && stores.length) wanted.set(item.bilCode, stores);
  }

  const rows = await prisma.catalogDataset.findMany({
    where: { bilCode: { in: [...wanted.keys()] } },
    select: {
      id: true,
      bilCode: true,
      thumbnailUrl: true,
      entries: { orderBy: { sortOrder: "asc" } },
    },
  });
  const byCode = new Map(rows.map((r) => [r.bilCode!, r]));
  const count = { changed: 0, same: 0, absent: 0, unreachable: 0 };
  const backup: BackupRow[] = [];
  const changes: { id: string; code: string; entries: Entry[] }[] = [];

  for (const [code, stores] of wanted) {
    const row = byCode.get(code);

    if (!row) {
      count.absent++;
      console.log(`absent       ${code}: no row with this code here`);
      continue;
    }
    const before = row.entries.map((e) => clean(e.s3BaseUrl));
    const after = stores.map((e) => clean(e.s3BaseUrl));

    if (before.length === after.length && before.every((u, i) => u === after[i])) {
      count.same++;
      continue;
    }
    const down: string[] = [];

    for (const url of after) if (!(await storeAnswers(url))) down.push(url);
    if (down.length) {
      count.unreachable++;
      console.log(`unreachable  ${code}: ${down.join(", ")}`);
      continue;
    }
    const picture = row.entries[0]?.thumbnailUrl ?? row.thumbnailUrl;

    count.changed++;
    console.log(`repoint      ${code}: ${row.entries.length} → ${stores.length}  ${after.join(", ")}`);
    backup.push({ id: row.id, bilCode: row.bilCode, entries: row.entries });
    changes.push({
      id: row.id,
      code,
      entries: stores.map((e, i) => ({
        label: e.label,
        datasetType: e.datasetType,
        s3BaseUrl: clean(e.s3BaseUrl),
        thumbnailUrl: e.thumbnailUrl ?? picture,
        sortOrder: e.sortOrder ?? i,
      })),
    });
  }

  if (apply && changes.length) {
    writeFileSync(
      backupFile!,
      JSON.stringify({ at: new Date().toISOString(), database: host, rows: backup }, null, 1),
    );
    console.log(`previous entries of ${backup.length} rows → ${backupFile}`);
    for (const change of changes) {
      await prisma.$transaction([
        prisma.catalogDatasetEntry.deleteMany({ where: { catalogId: change.id } }),
        prisma.catalogDatasetEntry.createMany({
          data: change.entries.map((e) => ({ ...e, catalogId: change.id })),
        }),
      ]);
    }
  }
  console.log(
    `${wanted.size} in the file: ${count.changed} ${apply ? "repointed" : "to repoint"}, ` +
      `${count.same} already on their store, ${count.absent} not in this database, ` +
      `${count.unreachable} store not answering`,
  );
  await prisma.$disconnect();
}

main().catch((e) => {
  console.error(e);
  process.exit(1);
});

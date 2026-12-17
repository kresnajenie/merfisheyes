/**
 * Make the Explore catalog's stored spellings agree with the vocabulary
 * (docs/specs/conventions.json `catalog.vocabulary`, `catalog.titleTypos`):
 * species, tissue and platform written as one label per value ("Mice" and
 * "mouse" → "Mouse", "Spinal Cord" → "Spinal cord", "10x_xenium" → "Xenium"),
 * "Unknown" and the like cleared, and known typos fixed in our own titles.
 * Values that look like two in one field are listed for a person, not changed.
 *
 * Explore already groups these spellings when it reads (lib/catalog/
 * vocabulary.ts); this only tidies what is stored. The plan is
 * lib/catalog/spelling-fixes.ts. Dry run by default:
 *
 *   npx tsx scripts/catalog-spellings.ts --env=.env                  # list what would change
 *   npx tsx scripts/catalog-spellings.ts --env=.env --apply
 *   npx tsx scripts/catalog-spellings.ts --env=.env.prod --direct --apply
 *
 * Needs DATABASE_URL in the environment, or --env=<file> (with --direct to
 * use that file's DIRECT_URL).
 */
import { readFileSync } from "fs";

import { PrismaClient } from "@prisma/client";

import { planSpellingFixes } from "../lib/catalog/spelling-fixes";

const arg = (name: string) =>
  process.argv.find((a) => a.startsWith(`--${name}=`))?.slice(name.length + 3);
const apply = process.argv.includes("--apply");

function loadEnv(file: string, direct: boolean) {
  for (const line of readFileSync(file, "utf8").split("\n")) {
    const m = /^([A-Z_]+)=(.*)$/.exec(line);

    if (m) process.env[m[1]] = m[2].replace(/^"|"$/g, "");
  }
  if (direct && process.env.DIRECT_URL) {
    process.env.DATABASE_URL = process.env.DIRECT_URL;
  }
}

async function main() {
  const envFile = arg("env");

  if (envFile) loadEnv(envFile, process.argv.includes("--direct"));
  if (!process.env.DATABASE_URL) throw new Error("DATABASE_URL is not set");

  const prisma = new PrismaClient();

  try {
    const rows = await prisma.catalogDataset.findMany({
      select: {
        id: true,
        title: true,
        source: true,
        species: true,
        tissue: true,
        platform: true,
      },
    });
    const { changes, flags } = planSpellingFixes(rows);

    console.log(`${rows.length} catalog rows; ${changes.length} changes`);
    for (const c of changes)
      console.log(
        `  ${c.field.padEnd(8)} ${JSON.stringify(c.from)} → ${JSON.stringify(c.to)}   (${c.title.slice(0, 60)})`,
      );
    if (flags.length) {
      console.log(`${flags.length} for a person to look at:`);
      for (const f of flags)
        console.log(
          `  ${f.field.padEnd(8)} ${JSON.stringify(f.value)}: ${f.why}   (${f.title.slice(0, 60)})`,
        );
    }
    if (!apply) {
      console.log("Dry run: nothing written (--apply to write).");

      return;
    }

    const byRow = new Map<string, Record<string, string | null>>();

    for (const c of changes)
      byRow.set(c.id, { ...(byRow.get(c.id) ?? {}), [c.field]: c.to });
    for (const [id, data] of byRow)
      await prisma.catalogDataset.update({ where: { id }, data });
    console.log(`Wrote ${byRow.size} rows.`);
  } finally {
    await prisma.$disconnect();
  }
}

main().catch((e) => {
  console.error(e);
  process.exit(1);
});

// Publish the Claude Desktop extension built by `npm run mcpb` to the public
// folder merfisheyes.com/download/claude-extension redirects to
// (lib/extension/download.ts at the repo root): the versioned bundle, then
// latest.json naming it. Earlier versions stay, so a rollback is
// `--version=<older>` (which rewrites latest.json only).
//
//   npm run mcpb:publish                     # dry run: what would be written
//   npm run mcpb:publish -- --apply          # the bundle of package.json's version
//   npm run mcpb:publish -- --version=0.5.9 --apply   # point latest.json back at 0.5.9
//
// Needs the aws CLI with write access to the folder. MCPB_S3 overrides it.
import { execFileSync } from "node:child_process";
import { existsSync, mkdtempSync, readFileSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const S3 = (process.env.MCPB_S3 || "s3://merfisheyes-bil/bil-psc-zarr/.claude-extension").replace(/\/$/, "");
const pkgDir = join(dirname(fileURLToPath(import.meta.url)), "..");
const pkg = JSON.parse(readFileSync(join(pkgDir, "package.json"), "utf8"));
const apply = process.argv.includes("--apply");
const asked = process.argv.find((a) => a.startsWith("--version="))?.slice(10);
const version = asked ?? pkg.version;

if (!/^\d+\.\d+\.\d+$/.test(version)) throw new Error(`not a version: ${version}`);
const name = `merfisheyes-${version}.mcpb`;
const bundle = join(pkgDir, "build", name);
const upload = !asked; // --version only repoints latest.json at a bundle already there

if (upload && !existsSync(bundle)) throw new Error(`${bundle} not found: run npm run mcpb first`);

const latest = join(mkdtempSync(join(tmpdir(), "mcpb-")), "latest.json");

writeFileSync(latest, JSON.stringify({ version, file: name, published: new Date().toISOString() }, null, 2) + "\n");

const steps = [
  ...(upload
    ? [[
        "s3", "cp", bundle, `${S3}/${name}`,
        "--content-type", "application/octet-stream",
        "--content-disposition", `attachment; filename="${name}"`,
        "--cache-control", "public, max-age=31536000, immutable",
      ]]
    : [["s3api", "head-object", "--bucket", S3.slice(5).split("/")[0], "--key", `${S3.slice(5).split("/").slice(1).join("/")}/${name}`]]),
  [
    "s3", "cp", latest, `${S3}/latest.json`,
    "--content-type", "application/json",
    "--cache-control", "public, max-age=60",
  ],
];

for (const s of steps) {
  console.log(`${apply ? "" : "(dry run) "}aws ${s.join(" ")}`);
  if (apply) execFileSync("aws", s, { stdio: "inherit" });
}
console.log(apply ? `latest.json → ${version}` : "Dry run: nothing written (--apply to publish).");

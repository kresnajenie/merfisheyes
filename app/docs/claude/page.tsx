import type { ReactNode } from "react";
import type { Metadata } from "next";

import { SiClaude } from "react-icons/si";

import {
  Callout,
  CompareTable,
  DocHeader,
  DocSection,
  Flow,
} from "@/components/docs/doc-ui";

export const metadata: Metadata = {
  title: "MERFISHEYES in Claude — MERFISHEYES Docs",
  description:
    "Open, convert and analyze your own data in the MERFISHEYES viewer on your computer, and search the whole MERFISHEYES library, from a chat with Claude.",
};

/** Where the Desktop extension is downloaded: always its newest version
 * (app/download/claude-extension redirects to it). */
const MCPB_URL = "/download/claude-extension";

const card = "rounded-xl border border-default-200 bg-default-50/40";
const pre = `${card} overflow-x-auto p-3 text-xs`;

/** A prompt the person types, then what Claude does with it. */
function Ask({ prompt, then }: { prompt: string; then: ReactNode }) {
  return (
    <div className="flex flex-col gap-1.5">
      <div className="flex items-start justify-end gap-2">
        <p className="max-w-[85%] rounded-2xl rounded-tr-sm bg-primary/10 px-3 py-2 text-sm">
          {prompt}
        </p>
        <span className="mt-1.5 shrink-0 text-[10px] font-semibold text-default-500">
          YOU
        </span>
      </div>
      <div className="flex items-start gap-2">
        <SiClaude
          aria-hidden
          className="mt-1 h-3.5 w-3.5 shrink-0 text-[#D97757]"
        />
        <p className="text-sm text-default-600">{then}</p>
      </div>
    </div>
  );
}

/** Two cards side by side: a title, a tagline and a short list each. */
function Pair({
  items,
}: {
  items: { title: string; tag?: string; points: ReactNode[] }[];
}) {
  return (
    <div className="grid gap-3 md:grid-cols-2">
      {items.map((it) => (
        <div key={it.title} className={`${card} flex flex-col gap-2 p-4`}>
          <h3 className="font-semibold">{it.title}</h3>
          {it.tag && <p className="text-xs text-default-500">{it.tag}</p>}
          <ul className="flex list-disc flex-col gap-1 pl-4 text-sm text-default-700 [&_code]:rounded [&_code]:bg-default-100 [&_code]:px-1 [&_code]:text-xs">
            {it.points.map((p, i) => (
              <li key={i}>{p}</li>
            ))}
          </ul>
        </div>
      ))}
    </div>
  );
}

export default function ClaudePage() {
  return (
    <>
      <DocHeader
        heading="MERFISHEYES in Claude"
        lead="Your data, in the MERFISHEYES viewer, on your own computer. Nothing uploaded. And the whole MERFISHEYES library, from a chat."
      />

      <DocSection heading="Install" id="install">
        <div className="flex flex-col items-center gap-3 py-4 text-center">
          <a
            className="inline-flex items-center gap-3 rounded-2xl bg-[#D97757] px-8 py-4 text-lg font-semibold text-white shadow-lg transition hover:bg-[#c4664a]"
            href={MCPB_URL}
          >
            <SiClaude aria-hidden className="h-6 w-6" />
            Download for Claude Desktop
          </a>
          <p className="text-sm text-default-500">
            Double-click the file, then ask:{" "}
            <span className="text-default-700">
              “Open ~/data/my_sample.h5ad in MERFISHEYES.”
            </span>
          </p>
        </div>
        <div className="flex flex-col gap-2">
          <p className="text-sm text-default-600">
            <b>Prefer the terminal?</b> Add it to Claude Code, on your computer
            or a lab server:
          </p>
          <pre className={pre}>
            {
              "claude mcp add --scope user merfisheyes -- npx -y @merfisheyes/mcp@latest"
            }
          </pre>
        </div>
        <Callout kind="note">
          <b>Claude in a browser or on a phone?</b> Add the MCP connector:{" "}
          <b>Settings → Connectors → Add custom connector</b>, paste{" "}
          <code>https://www.merfisheyes.com/mcp</code> into Claude, then sign
          in. It searches the library and your account&apos;s datasets, but
          cannot see files on your computer. Keep one install per app: Claude
          Desktop&apos;s Code tab loads both the extension and{" "}
          <code>claude mcp add</code>.
        </Callout>
      </DocSection>

      <DocSection
        heading="Look at your data first, convert when you want to"
        id="view-first"
      >
        <Pair
          items={[
            {
              title: "Opens as it is, in seconds",
              tag: "Using the local MERFISHEYES viewer, without ever uploading it.",
              points: [
                <>
                  <code>.h5ad</code>, Xenium export, MERSCOPE region, molecule
                  table (parquet, CSV)
                </>,
                <>
                  SpatialData <code>.zarr</code>, MERFISHEYES folder, OME-Zarr
                  image
                </>,
                "Nothing converted, nothing installed",
              ],
            },
            {
              title: "Converted when you say so",
              points: [
                "Converting writes your cells, molecules, outlines and images into one SpatialData store, so molecules load as you zoom and the analysis tools can run.",
                "Visium and raw MERFISH runs must be converted before they show.",
                "Your files are never changed.",
              ],
            },
          ]}
        />
      </DocSection>

      <DocSection heading="Then steer it in words" id="ask">
        <div className="flex flex-col gap-5">
          <Ask
            prompt="Color by cell type and show only the excitatory neurons."
            then="Sets the view in your open tab."
          />
          <Ask
            prompt="Take a snapshot for my slides."
            then="Saves a PNG with its legend and shows it to you."
          />
          <Ask
            prompt="Find the marker genes of each cluster."
            then="Runs on your computer and adds the result to the view as a column."
          />
          <Ask
            prompt="How many mouse brain datasets measure Gad2 and Slc17a7?"
            then="A count, a breakdown and the first datasets, across every public dataset on MERFISHEYES and SpatialData-DB."
          />
        </div>
      </DocSection>

      <DocSection heading="Raw MERFISH runs" id="raw">
        <Flow
          steps={[
            { title: "Point at the run", detail: "Or any folder inside it." },
            { title: "Check", detail: "Read only." },
            {
              title: "Answer once",
              detail: "Claude asks only what the run cannot tell it.",
            },
            {
              title: "Convert",
              detail: "A detached job: keeps going if you close the chat.",
            },
            { title: "Open", detail: "The store, in the viewer." },
          ]}
        />
        <Pair
          items={[
            {
              title: "You put in",
              points: [
                "The scope's field-by-field output",
                "A decoder's final spots",
                <>
                  The lab pipeline&apos;s <code>final_spots/</code> +{" "}
                  <code>final_mats/</code>
                </>,
                "A run spread over several shares: found on all of them",
              ],
            },
            {
              title: "You get",
              points: [
                "One store: cells × genes, molecules, outlines, DAPI and mosaics",
                "Leiden clusters and marker genes; MapMyCells if asked",
                "More sets later, into the same store; images can be added later",
                "3-D on request",
              ],
            },
          ]}
        />
        <pre className={pre}>
          {`my_run/
├── my_run.zarr/      the dataset                      37 GB
├── my_run.work/      the run rebuilt, for reconverting  92 GB  ← delete when done
├── mapping.json
└── stats.json`}
        </pre>
        <p className="text-xs text-default-500">
          Sizes from one run of 2.8 billion molecules. Claude offers to delete
          the work folder at the end, and gives times as a range: plan for the
          upper end.
        </p>
      </DocSection>

      <DocSection heading="Cell types with MapMyCells" id="mapmycells">
        <CompareTable
          headers={["Reference", "Download"]}
          labelHeader="Species"
          rows={[
            ["Your lab's own", "Claude asks where it is", "—"],
            ["Mouse", "Allen whole mouse brain (ABC atlas)", "about 1.4 GB"],
            [
              "Human",
              "Allen whole human brain (Siletti et al. 2023)",
              "about 8.7 GB",
            ],
          ]}
        />
      </DocSection>

      <DocSection heading="Under the hood" id="where">
        <Flow
          steps={[
            {
              title: "Your files",
              detail: "On your disks or a mounted share.",
            },
            {
              title: "Claude + the extension",
              detail: "Read, analyze and convert, on that computer.",
            },
            {
              title: "The viewer",
              detail:
                "In your browser, served from that computer. Nothing uploaded.",
            },
          ]}
        />
        <Pair
          items={[
            {
              title: "On the lab server",
              points: [
                "Run Claude Code on the server so it can see the lab's data and has the memory a conversion needs",
                "A large raw run is tens of TB of images: convert where it is, not over the network",
              ],
            },
            {
              title: "Permissions",
              points: [
                "Be explicit: Claude won't move or delete data unless told to",
                "Your own datasets on the site need a one-time sign-in in your browser",
                "The first conversion sets up MERFISHEYES's own Python (about 1.3 GB), after you say yes",
              ],
            },
          ]}
        />
      </DocSection>
    </>
  );
}

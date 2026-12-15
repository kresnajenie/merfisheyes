import type { Metadata } from "next";

import {
  Callout,
  CompareTable,
  DocHeader,
  DocSection,
  Flow,
  Prose,
  Steps,
} from "@/components/docs/doc-ui";

export const metadata: Metadata = {
  title: "MERFISHEYES with Claude — MERFISHEYES Docs",
  description:
    "Ask Claude to search the library, open your own data in the viewer without uploading it, analyse it, and convert a raw MERFISH run, through the MERFISHEYES extension.",
};

/** Where the Desktop extension is downloaded: always its newest version
 * (app/download/claude-extension redirects to it). */
const MCPB_URL = "/download/claude-extension";

const pre =
  "overflow-x-auto rounded-xl border border-default-200 bg-default-50/40 p-3 text-xs";

export default function ClaudePage() {
  return (
    <>
      <DocHeader
        heading="MERFISHEYES with Claude"
        lead="Claude can drive MERFISHEYES for you: search the library, open your own data in the viewer without uploading it, colour and filter the view, run an analysis, and convert a raw MERFISH run into a dataset. You ask in plain words; Claude uses MERFISHEYES's own tools and asks you before anything that takes time, disk or a decision."
      />

      <DocSection heading="Three ways in" id="install">
        <CompareTable
          headers={["What it can do", "Install"]}
          labelHeader="Way"
          rows={[
            [
              "Claude Desktop extension",
              "Everything: the library, your own data on this computer, analysis, raw conversions.",
              <>
                Download{" "}
                <a className="text-primary" href={MCPB_URL}>
                  merfisheyes.mcpb
                </a>{" "}
                (about 9 MB) and double-click it, or drag it into{" "}
                <b>Settings → Extensions</b>.
              </>,
            ],
            [
              "Claude Code (and other MCP apps)",
              "Everything, on the machine Claude Code runs on.",
              <>
                <code>
                  claude mcp add --scope user merfisheyes -- npx -y
                  @merfisheyes/mcp@latest
                </code>{" "}
                (needs Node.js 20.3 or newer)
              </>,
            ],
            [
              "The site's connector",
              "The library, your account's datasets and projects, viewer links. It cannot see files on your computer.",
              <>
                Add <code>https://www.merfisheyes.com/mcp</code> as a custom
                connector (claude.ai or Desktop: <b>Settings → Connectors</b>)
              </>,
            ],
          ]}
        />
        <Callout>
          <b>Sign in once for your own datasets.</b> Public datasets need no
          account. To read your datasets and projects, Claude asks you to sign
          in: a MERFISHEYES page opens in your browser and you approve the
          access it asks for. In Claude Code, type <code>/mcp</code> to see the
          connection.
        </Callout>
        <Callout kind="note">
          <b>Install it once.</b> Claude Desktop&apos;s Code tab loads both the
          extension and anything added with <code>claude mcp add</code>. If you
          have two copies, the newer one answers and the older one tells Claude
          to use it; remove the older one when Claude mentions it. Claude also
          tells you, once per chat, when a newer version is out. An{" "}
          <code>@latest</code> install updates itself when the app restarts; the
          Desktop extension updates when you open the newer file.
        </Callout>
      </DocSection>

      <DocSection heading="Seeing your data first" id="view-first">
        <Prose>
          <p>
            Ask Claude to show you a file or folder and it opens in the viewer
            as it is, the way a file dropped on the site does. A SpatialData{" "}
            <code>.zarr</code> store, a MERFISHEYES folder or an OME-Zarr image
            is read piece by piece. An <code>.h5ad</code>, a Xenium export, a
            MERSCOPE region or a molecule table (parquet or CSV) is read whole
            by your browser: a sanity check of your data in seconds, with no
            setup and nothing converted.
          </p>
          <p>
            Converting into a SpatialData store is a separate step that Claude
            asks you about first. It is what gives molecules streamed by view,
            images and cell outlines, the analysis tools (marker genes,
            neighbourhoods, reclustering, MapMyCells) and a dataset ready to
            save. Visium outputs and raw MERFISH runs need it to be shown at
            all. Your files are never changed.
          </p>
        </Prose>
      </DocSection>

      <DocSection heading="Where the work happens" id="where">
        <Prose>
          <p>
            Viewing, analysing and converting your data happen on the computer
            the extension runs on, reading the files from its disks. Nothing is
            uploaded: the viewer gets your data from your own computer, and only
            while Claude is open.
          </p>
          <p>
            So the data has to be readable from that computer, and that computer
            needs the disk and memory the job takes. <b>Claude Desktop</b> works
            with the disks of the computer it is running on: your laptop, or a
            lab workstation you sit at, including any network drive it has
            mounted. <b>Claude Code</b> can also run on a remote machine:
            connect to the lab server (for example over SSH), start Claude Code
            there, and it works with the server&apos;s disks directly.
          </p>
        </Prose>
        <Callout>
          <b>For a large raw run, work where the run is.</b> A run of several
          sets is tens of terabytes of images and hundreds of gigabytes of
          decoded spots. Reading that over a network from a laptop is slow and
          the laptop rarely has the disk. Run Claude Code on the server that
          holds or mounts the run, and convert there.
        </Callout>
      </DocSection>

      <DocSection heading="What to ask" id="ask">
        <CompareTable
          headers={["For example", "What Claude does"]}
          labelHeader="Task"
          rows={[
            [
              "Search the library",
              "“How many mouse brain datasets measure Gad1 and Slc17a7?”",
              "Answers with a count, a breakdown and the datasets, from every public dataset on MERFISHEYES and SpatialData-DB.",
            ],
            [
              "Open your own data",
              "“Show me ~/data/sample.zarr in MERFISHEYES.”",
              "Opens it in the viewer, served from your computer, as it is: a quick look before you commit to anything. Nothing is converted unless you ask.",
            ],
            [
              "Drive the view",
              "“Colour by cell type, hide Low quality, then take a snapshot.”",
              "Sets the view and shows you a picture with its legend.",
            ],
            [
              "Analyse",
              "“Find the marker genes of each cluster” · “What are the neighbourhoods?”",
              "Runs the analysis on your computer and adds the result to the view as a column.",
            ],
            [
              "Convert a raw MERFISH run",
              "“Check the run in /data/runs/my_run and tell me what to decide.”",
              "Reads the run, asks the questions only you can answer, then converts it.",
            ],
          ]}
        />
      </DocSection>

      <DocSection heading="Converting a raw MERFISH run" id="raw">
        <Flow
          steps={[
            {
              title: "Check",
              detail:
                "Claude reads the run without changing it: sets, genes, the score, where the images are, how long and how much disk.",
            },
            {
              title: "Your answers",
              detail:
                "Which sets, which version, the cutoff, cell types, images, 3-D, the output folder, what the run does not record.",
            },
            {
              title: "Convert",
              detail:
                "A job on your computer: closing the chat does not stop it, and a new chat finds it again.",
            },
            {
              title: "Open",
              detail:
                "A link to the viewer; the store is checked before you get it.",
            },
          ]}
        />
        <Prose>
          <p>
            It reads the lab pipeline&apos;s output (<code>final_spots/</code> +{" "}
            <code>final_mats/</code>), a scope&apos;s own field-by-field output,
            or a decoder&apos;s final spots. You can point at the run or any
            folder inside it. A run kept on several shares is found on all of
            them. Claude asks only what the run cannot tell it, and only when it
            matters. For example: which segmentation draws the outlines when two
            fit, and whether several sets are serial sections of one sample.
          </p>
        </Prose>
        <Callout kind="note">
          <b>Times are rough ranges.</b> A conversion&apos;s time depends on the
          size of the run and how busy the computer is, so Claude gives a range
          (&ldquo;roughly 1–3 h&rdquo;): plan for the upper end.
        </Callout>
      </DocSection>

      <DocSection heading="What the output folder holds" id="output">
        <pre className={pre}>
          {`my_run/                       the output folder you chose
├── my_run.zarr/              the dataset: cells, molecules, outlines, images
├── mapping.json              how the parts fit together
├── stats.json                what is in it
├── my_run.work/              the work folder (not part of the dataset)
└── .merfisheyes/             bookkeeping: the job's log, the store while it is written`}
        </pre>
        <Steps
          steps={[
            {
              title: "The work folder, and why it is larger than the dataset",
              children: (
                <>
                  <p>
                    <code>my_run.work/</code> holds the run rebuilt set by set.
                    Converting again (more sets, other answers, or adding the
                    images afterwards) reads it instead of the run. Re-reading
                    the run is the slowest step: hours of reading over the
                    network.
                  </p>
                  <p>
                    It is larger than the dataset. It keeps every molecule
                    (blank codewords too) with its score, uncompressed so parts
                    can be read in place. The dataset keeps only what the viewer
                    shows, compressed. One run of 2.8 billion molecules made a
                    37 GB dataset beside a 92 GB work folder.
                  </p>
                </>
              ),
            },
            {
              title: "Delete it when you are done",
              children: (
                <p>
                  When a conversion ends, Claude asks whether you are still
                  reprocessing the run. If not, it deletes the work folder for
                  you; the dataset is unchanged. Opening or uploading the output
                  folder skips the work folder, so you can keep it until you are
                  sure.
                </p>
              ),
            },
          ]}
        />
      </DocSection>

      <DocSection heading="Cell types with MapMyCells" id="mapmycells">
        <Prose>
          <p>
            Claude can label cells with MapMyCells against a taxonomy reference.
            It first asks where your reference files are; most labs keep their
            own. If you have none, it offers to download the Allen
            Institute&apos;s own reference, and tells you the size before it
            starts:
          </p>
        </Prose>
        <CompareTable
          headers={["Taxonomy", "Download"]}
          labelHeader="Species"
          rows={[
            ["Mouse", "Allen whole mouse brain (ABC atlas)", "about 1.4 GB"],
            [
              "Human",
              "Allen whole human brain (Siletti et al. 2023)",
              "about 8.7 GB",
            ],
          ]}
        />
        <Prose>
          <p>
            The first time, MERFISHEYES also sets up its own Python for
            converting (about 1.3 GB) and for MapMyCells (about 900 MB), in its
            own folder and only after you say yes. Nothing is installed
            system-wide.
          </p>
        </Prose>
      </DocSection>
    </>
  );
}

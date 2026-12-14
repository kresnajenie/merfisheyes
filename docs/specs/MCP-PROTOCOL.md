# MCP protocol — what an agent may see and do, and how it asks

**Status: draft 0.1 (2026-11-06).** The contract between three parties:
the MCP server an agent runs (`merfisheyes-mcp`, local, stdio), the
MERFISHEYES API it calls (`/api/agent/v1`, OAuth), and the browser tab it
drives (the bridge). The plan that builds it is
[docs/plans/MCP.md](../plans/MCP.md); the principle behind every choice
here is its §1 — *the browser does the work, the agent directs it*.

Three things here are public contracts the moment a client depends on
them, and change only under §8: the **tool catalogue** (§3), the **agent
API** (§4) and the **bridge messages** (§7).

## 1. Who the caller is

Every agent request resolves to one **caller** (`lib/agent/caller.ts`):

| Field | Meaning |
|---|---|
| `userId`, `role` | The person, as the site knows them. `null` for an anonymous caller. |
| `via` | `oauth` (a bearer token from §6) or `session` (the site's own cookie — the browser tab). |
| `scopes` | What the grant allows (§6.3). A session caller holds every scope. |
| `projects` | `"all"`, or the project ids the person chose at consent. A session caller holds `"all"`. |

An anonymous caller holds `catalog:read` only.

## 2. What a caller may see

The site has two visibility rules, and the agent uses each without a copy:

1. **Catalog rows** (Explore): `lib/explore/visibility.ts`. A row is
   visible when it is published, not internal (internal: admins only, and
   only when they ask for it), and curated or an *approved* community
   submission; a list additionally needs one entry that can be opened.
   Explore's list, featured row, filters, detail route, detail pages and
   `/api/catalog/facets` all use it.
2. **Datasets** (`Dataset` rows): the site has **no visibility flag** —
   any dataset is readable by id, and the id is the only protection. The
   agent does not inherit that. A dataset is visible to a caller when:
   - an entry of a catalog row visible under rule 1 names it (by
     `datasetId`, or by `s3BaseUrl` for curated rows), **or**
   - the caller owns it (`ownerId`), or it is `adminOwned` and the caller is
     an admin — **and**, when the grant is limited to projects, it is a
     member of one of them.

   `lib/agent/visibility.ts` is that rule; nothing else decides it.
3. **Projects**: the caller's own (`ownerId`), intersected with the grant's
   projects. The site lets any admin open any project; an agent does not
   get that power.

Something not visible is answered exactly as something that does not
exist (404), so ids cannot be probed.

## 3. Tool catalogue

Names carry the `meyes_` prefix (short for MERFISHEYES; the server's display name stays "MERFISHEYES"). Every list takes `limit` (default
20, max 100) and `offset` and returns `total`, `count`, `offset`,
`has_more`, `next_offset`. Every tool takes `response_format`
(`markdown` default, `json`). A result stays under 25,000 characters by
returning fewer items, never by cutting text.

**Tier** is §4 of the plan: 1 view, 2 built-in analysis, 3 agent
compute. **Via**: `api` — the MCP process calls §4; `tab` — a command
over the bridge (§7). **Ann.**: `R` read-only, `W` writes, `D`
destructive (needs `confirm: true`), `I` idempotent.

### 3.1 Catalog and account (step 2, read)

| Tool | Scope | Via | Ann. | Does |
|---|---|---|---|---|
| `meyes_search_datasets` | `catalog:read` | api | R I | Explore search: text, species, tissue, platform, genes (substring) or genes_exact, dataset type, category (all, featured, bil, sddb, community). Cards, no gene lists. Where the site's index search is on (`EXPLORE_SEARCH=index`, METADATA.md M16) it also takes Explore's sidebar filters — `organism`, `within_tissue` (with everything inside), `technology`, `disease`, `sex`, `age_min_days`/`age_max_days`, `with_gene` (`Gad2` measured, `Gad2:5` in ≥ 5 % of cells), `metadata_from`, each repeatable — answered by the published index, and returns `notes` on what they left out. |
| `meyes_list_facets` | `catalog:read` | api | R I | The species, tissue and platform values in use — call before filtering so the spelling matches. |
| `meyes_get_dataset` | `catalog:read` | api | R I | One catalog row or app dataset: metadata, entries (each with its viewer URL), and for a store with sidecar files the merged `catalog.json` + `stats.json` + `qc.json` (cells, genes, molecules, sections, DE columns, QC, taxonomy levels). |
| `meyes_list_genes` | `catalog:read` | api | R I | A dataset's genes, filtered by a substring, paged. |
| `meyes_whoami` | — | api | R I | The person, the scopes and the projects the token carries. |
| `meyes_list_my_datasets` | `projects:read` | api | R I | The caller's datasets (in scope), with status. |
| `meyes_get_processing_status` | `projects:read` | api | R I | Status and progress of a dataset being processed. |
| `meyes_list_projects` | `projects:read` | api | R I | The caller's projects in scope, with member datasets. |
| `meyes_get_project` | `projects:read` | api | R I | One project with its datasets. |
| `meyes_sign_in` | — | local | W I | Starts the browser sign-in (§6.4): opens the page in a tab where it can and waits up to two minutes (`MERFISHEYES_SIGN_IN_WAIT_MS`) for the answer on the package's loopback listener, then says who is signed in; with no browser, or past the wait, it returns the link. `scopes` asks for more (step-up). |
| `meyes_sign_out` | — | local | W I | Revokes the grant's tokens and forgets them. |
| `meyes_open_view` | `catalog:read` (`projects:read` for the person's own) | local | R I | A link to one of a dataset's viewer links with genes, a cell-type column and chosen types, 2D/3D, dot size and opacity already set, through the link's `v=` state (`lib/utils/url-visualization-state.ts`) — no bridge. `compare` puts a second dataset (or part) in the right panel of a split screen (`split`/`splitS3Url`, `splitType`, `sync`, `rv=`; `lib/hooks/useSplitUrlParams.ts`), cells and molecule viewers only. Gene names are corrected to the dataset's spelling first (the viewer applies only an exact match); one gene or two (co-expression) in a cells viewer, up to ten coloured genes in a molecule viewer. Returns the link; opens one browser tab only with `open=true`, which the agent passes only when the person asks. Only links on the site the package talks to. |
| `meyes_open_local` | — | local | R I | A folder on the person's computer in the viewer (pillar D1): the package serves it on `127.0.0.1` — under a random token, inside the folder only, GET/HEAD and byte ranges, CORS for the package's site only, the Host checked — and returns `/open?url=` on the site, which picks the viewer (`lib/viewer/viewer-for-url.ts`). Raw data (an `.h5ad`, a Xenium export, a MERSCOPE region, a molecule table) is not converted: it is served with a listing of its files (`.merfisheyes-preview.json`, the only files then readable) and linked with `preview=1`, and the page reads what drag-and-drop would (`lib/local/raw-preview.ts`, `open-preview.ts`). `convert=true` converts it into a store instead, only when the person asks (implied by a raw run's answers, `output` or `mapmycells`); anything the preview cannot read answers that it needs converting. A local address is never sent to the site (`lib/utils/local-url.ts`: no `by-url` lookup, no claim banner, stripped from analytics). Also `merfisheyes-mcp view <folder>`. |
| `meyes_set_metadata` | — | local | W I | Reads, or records, what only the person knows about a store MERFISHEYES's pipeline prepared on their computer (the store with `stats.json` beside it): title, organism, tissue, age, sex, genotype, condition, licence, DOI, description — §3.6. Writes only the store's root metadata attributes, through `scripts/metadata/build_metadata.py`; refuses anyone else's store. `meyes_open_local` takes the same fields as `metadata` for a conversion. |

### 3.2 Account writes (step 7)

Each is the site's own route logic, moved into `lib/` and called with the
caller (plan §5) — the route and the tool are one implementation.

| Tool | Scope | Ann. | Site action it is |
|---|---|---|---|
| `meyes_create_project` | `projects:write` | W | `POST /api/projects`. A project created under a project-limited grant joins the grant. |
| `meyes_update_project` | `projects:write` | W I | `PATCH /api/projects/[id]` |
| `meyes_add_dataset_to_project` | `projects:write` | W I | `POST /api/projects/[id]/datasets` |
| `meyes_remove_dataset_from_project` | `projects:write` | W I | `DELETE /api/projects/[id]/datasets/[datasetId]` (reversible) |
| `meyes_delete_project` | `projects:write` | D | `DELETE /api/projects/[id]` — datasets are kept |
| `meyes_update_dataset` | `datasets:write` | W I | `PATCH /api/ingest/mine/[id]`: title, description, species, tissue, platform, tags, links, metadata, viewer defaults |
| `meyes_set_image_overlay` | `datasets:write` | W I | `PATCH /api/datasets/[id]/overlay` |
| `meyes_attach_molecules` | `datasets:write` | W | `POST /api/datasets/[id]/overlay` (groups both in a project) |
| `meyes_detach_molecules` | `datasets:write` | D | `DELETE /api/datasets/[id]/overlay` |
| `meyes_register_url` | `datasets:write` | W | `POST /api/datasets/register-s3` — add a public store to the account |
| `meyes_submit_to_explore` | `datasets:write` | W | `POST /api/community/submit` (dataset or project; goes to review) |
| `meyes_withdraw_submission` | `datasets:write` | D | `DELETE /api/community/submit` |
| `meyes_delete_dataset` | `datasets:write` | D | `DELETE /api/ingest/[id]` — permanent; refused while on Explore |
| `meyes_set_thumbnail` | `datasets:write` | W I | `POST /api/datasets/[id]/thumbnail`, the bytes captured by the tab |

**Excluded**, with the reason:

| Site action | Why not a tool |
|---|---|
| everything under `/api/admin` | Admin surfaces; an agent acts as a person, never as staff. |
| `/api/auth/*` | The session issuer. |
| upload plumbing: `*/initiate*`, `*/complete`, `files/*`, `upload-policy`, `upload-progress`, `check-duplicate`, `ingest/[id]/abort` | Moves bytes. Pinned as plan P1 (agent upload). |
| `datasets/[id]/object`, `/list`, `single-molecule/[id]/gene/*` | Byte access; the tab reads data, the agent does not. |
| `datasets/[id]/view` | Analytics; an agent would inflate view counts. |
| `ingest/[id]/callback`, `send-email*`, `uploads/failed` | Worker and mail plumbing. |

### 3.3 Viewer (step 5, tier 1, via tab, scope `viewer:control`)

| Tool | Ann. | Does |
|---|---|---|
| `meyes_viewer_status` | R | Connected tab(s), what each panel shows, the current view state. |
| `meyes_open_dataset` | W I | Open a dataset (left or right panel; right opens split screen). |
| `meyes_set_view` | W I | One partial update of the view: colour by gene / column, second gene (co-expression), shown categories, colormap, scales, point size, 2D/3D, rotation, flips; molecule genes and colours. Mirrors `CellVizUrlState` / `SMVizUrlState`. |
| `meyes_set_camera` | W I | Fit, or frame a box in microns. |
| `meyes_select` | W | Select cells by a polygon or box in microns, or by category; returns a selection id. |
| `meyes_get_view_link` | R I | The shareable URL of what is on screen. |
| `meyes_screenshot` | R | A small image of the scene (longest side ≤ 768 px). |

### 3.4 Built-in analysis (step 6, tier 2, via tab, `viewer:control`)

Every result is a bounded table, and each can also be drawn in the Agent
panel (`show: true`).

| Tool | Does |
|---|---|
| `meyes_list_columns` | obs columns: type, number of categories, whether DE stats exist for it. |
| `meyes_get_markers` | Top genes of one or more groups of a column, from the precomputed DE stats (mean, % expressing, fold change). |
| `meyes_gene_by_group` | Mean and % expressing of ≤ 20 genes across the groups of a column. |
| `meyes_group_composition` | Counts and fractions of a column's groups — overall, within a selection, or split by another column (e.g. per section). |
| `meyes_gene_distribution` | Summary and histogram of one gene, overall or per group. |
| `meyes_coexpression` | Two genes: correlation and the fraction of cells expressing each and both. |
| `meyes_summarize_selection` | Cells, composition and top genes of a selection. |

A DE column listed in `stats.json` `de_stats` is not necessarily a cell
type: the marmoset Xenium stores carry DE stats for QC columns
(`segmentation_method`, `nucleus_count`, …). `meyes_list_columns`
reports every column with its kind; the tool descriptions tell the agent
to group by annotation columns.

### 3.5 Agent compute (step 7, tier 3)

| Tool | Scope | Does |
|---|---|---|
| `meyes_export_table` | `export` | Writes a table the tab assembles (cells × chosen genes and columns, or a group summary) to a file on the person's disk, capped (default 200,000 rows); returns the path, columns and row count — never the rows. |
| `meyes_show_plot` | `viewer:control` | Draws in the Agent panel: a built-in plot by name with its parameters, or a Vega-Lite spec whose data is inline (≤ 5,000 values) or a reference to an exported table. |
| `meyes_show_table` | `viewer:control` | Shows ≤ 500 rows in the Agent panel. |

### 3.6 Local tools: tools first, and what a person gives

**Tools first, never a cap.** The local package carries its own pipeline
and, after a one-time setup the person agrees to, its own Python. For
checking, converting, viewing and analysing, the agent uses the tools rather
than assembling the same itself (another copy of the code or another Python
on the computer may be a different version); a conversion validates its own
store. A step that needs the Python first answers that setup is needed; the
agent asks, and calls `meyes_setup_converter` on a yes. When the person asks
for something no tool does, the agent checks every tool, tells them and asks
how they would like it done — then its own code and tools are welcome
(results into the view with `meyes_view_add_column`). A tool missing from
the list may mean an older extension: the agent tells the person before
working around it. The goal stays a pipeline whose tools cover the work.

**The newest copy answers** (0.5.10, `src/copies.ts`). One app can load
two copies. For example, a Desktop Code tab loads the `.mcpb` and an npx
entry; both offer the same tools under two server names. Each copy records
`{pid, version, app}` in `<cache>/servers/<pid>.json`. `app` is the nearest
ancestor process named `claude`, `claude-desktop` or `Claude`. A copy that
finds a newer one alive under the same app answers every tool by naming
it, and does nothing else. The agent calls the newer copy's tool and tells
the person the older one can be removed. Copies under different apps never
defer. Without `ps` (Windows) no copy defers. Each copy also asks npm for
the newest release once a day (`<cache>/latest.json`; offline, nothing;
`MERFISHEYES_UPDATE_CHECK=0`, never). An out-of-date copy adds one line to
the first answer of the session saying how to update. npx entries name
`@latest`.

**A reference for MapMyCells** (0.5.10). The agent first asks where the
person's reference files are; most labs keep their own. If they have none,
it offers the Allen Institute's own, from the Allen Brain Cell Atlas
bucket: mouse 1.4 GB (ABC atlas, CCN20230722) or human 8.7 GB (Siletti,
CCN202210140). It says the size and asks where the files should go.
`meyes_get_reference` downloads them on a yes, as a job, into
`<folder>/<species>/` as `map_my_cell.TAXONOMY_CONFIG` names them. A file
already there at its published size is kept and a `.part` is resumed. The
disk's free space is checked first. The Allen mouse `gene.csv`
(`metadata/WMB-10X/20231215`, 32,285 genes) is a superset of the
21,205-gene file in the lab's `/data/allen-brain-cell-atlas`. MapMyCells
reads only `gene_identifier` and `gene_symbol`.
The server instructions, `meyes_guide` and the error texts say this;
`test/agent-text.test.ts` keeps every agent-facing text free of pointers to
checkouts, environment variables and `pip`. A raw run's check
answers with the questions to ask before converting, built from the run
(sets, the `.h5ad` files beside it, disk and time, mosaic folders,
metadata; for a run saved field by field also a set decoded twice, the score
and cell cutoffs with their tables, cell types, images and memory), so a
session with no guide has them ready.

**Long steps outlive the session (2026-12-04).** A conversion, a raw check
and the analysis steps run apart from the package's server
(`scripts/meyes_job.py`, started in its own session; a conversion at low
priority with half the idle cores, 1–16): its output goes to a job folder
(`log.txt`) and its state to `status.json` (`running | done | failed |
stopped`; a runner whose process is gone was stopped by a restart). Each job
has a record, `jobs/<id>/job.json`, beside the cache. So closing the app, the
session or the server stops nothing, and a later session — Claude Desktop or
Claude Code — finds the job: `meyes_job` without an id lists the jobs on this
computer; `meyes_job(id)` follows one, finishes a conversion that ended while
no one watched (the move into place, the link), or resumes one a restart
stopped (a raw run keeps its work: the run rebuilt per set, in
`<output>/<name>.work`); `meyes_job(id, stop=true)` stops one. The
same `meyes_open_local` call does the same. The agent says how long a
conversion takes (the raw check estimates hours, disk and memory against what
the computer has free), then monitors; a client that can wait in the
background reports each set as it finishes. A computer with a scheduler
(SLURM) is not used yet: the job folder is the same either way.

**A job says where it stands, and when it ends (2026-12-05).** A
field-by-field conversion logs a `progress:` line after each set — sets done
and the time left, from this machine's own speed so far — which `meyes_job`
and the list hand back. A job that ran over two minutes notifies the person
when it ends: a desktop notification where there is one (notify-send,
osascript, a Windows balloon) and a POST to `MERFISHEYES_NOTIFY` when it is
set (Slack and Discord webhooks take the JSON, ntfy.sh plain text). A job is
stopped by a `stop` file in its folder (every platform; on POSIX a SIGTERM
too), which stops the step and the processes it started. A finished
conversion reports its kept work folder and size; `meyes_job tidy=<store>`
deletes it on the person's yes — only a folder this pipeline built
(`fields_report.json`, `final_spots/`), never one inside the run. A run's
conversions are remembered beside its listing (`<run cache>/<sha>.history.json`):
checking the same run again suggests the answers given then.

**A long job never stops to ask, and keeps to one folder (2026-12-07).**
Every question is asked before a conversion starts. Sam's PVT3_7 (0.5.0)
stopped three times and sat dead until someone answered: one decoded file
without `scoreA` (set 7 field 210) and two sets whose overlaps lined up 62 %
of neighbour pairs against a 75 % bar. Now:

- A field whose decoded file is not a readable zip holding `X3d`, `icodesN`
  and `scoreA` is found before the set is placed (each zip's directory, one
  small read per file). That field is skipped: a hole one field wide. A field
  that fails while it is built is skipped the same way; a mask that cannot
  be read keeps the field's molecules without cells.
- A set that cannot be placed, holds no readable field or keeps no molecule is
  left out. The other sets go on, and the store holds the sets that built.
- A full disk or no memory still stops the job: every later set would fail the
  same way.
- The conversion record (`meyes_conversion.left_out`, `fields_skipped`) and the
  tool's answer say what was left out and why.
- The same call into the same output tries only those sets and reuses the
  rest. A set whose skipped fields have new files (decoded again) is rebuilt.
- `strict` stops at the first problem instead.

An output folder holds the dataset (the store, `mapping.json`,
`stats.json`). A raw run's output also holds its work folder,
`<name>.work`, in sight beside the store. That folder is the run rebuilt
per set, so converting again does not read the run again. It is not part
of the dataset ([store-layout.md](store-layout.md) §"Beside the store").
Before converting, the agent tells the person what it is and how large it
will be. When the conversion ends, it offers to delete it
(`meyes_job(tidy=…)`). Bookkeeping goes in one hidden `.merfisheyes/`
folder. Nothing else is written beside the output:

- `partial/`: the store while it is written, moved up when it validates;
- `job/`: status and log, with the logs of earlier runs in `earlier.txt`;
- `analysis/`: the workspace — labels, figures, MapMyCells' answers;
- `source.json`.

Before 0.5.10 the work folder was `.merfisheyes/work`. An output converted
then keeps it there: the store's record names it, and every step reads it
from the record.

A store opened from anywhere else keeps its workspace in the cache, so
nothing is written beside someone else's data. The site's dropped-folder
reader skips dot-folders and `*.work`. MapMyCells deletes its query copies once it has
answered (Sam: 8 GB), and takes a reference folder holding the files
directly (linked into the workspace). Figures go into the person's folders
only where they asked.

**Raw runs: from any folder, and the rest later.** A raw check takes the run,
any folder inside a run saved field by field (people name their decode
folder), or a store converted from one. A converted store records the run and
every answer (`meyes_conversion`, [metadata.md](metadata.md) §4): the check of
a store says which sets remain, the answers it was made with, and asks only
the new questions; converting again into the same folder rebuilds one store
with all the sets, reusing the sets already built.

**Cell types into the person's own store.** `meyes_mapmycells` writes its
labels (names as labels with DE stats for those of ≤ 500 values,
probabilities as numbers) into the store itself when MERFISHEYES prepared it
on this computer (the `meyes_set_metadata` rule: `stats.json` beside it) and
records the reference in `meyes_conversion`, so a rebuild with more sets types
the cells again. Anyone else's store is left alone: the labels stay in the
workspace and the view, and `meyes_save_analysis` writes a copy.

**Metadata a person gives.**

What a store records about itself comes from the data — technology,
sections, counts, pixel size, taxonomy levels (`build_metadata.py`
`from_store`, [metadata.md](metadata.md)). What only a person knows is
asked, by this protocol (`src/local/metadata.ts` `ASK_PROTOCOL`; the
tools' descriptions and `meyes_guide` say the same):

1. **When**: before a conversion, in the same message as its other
   questions (`meyes_raw_check` and `meyes_open_local` say so); else when a
   conversion's answer, or `meyes_set_metadata` without fields, lists
   fields *not asked yet*. A reused conversion does not ask again.
2. **How**: once, in one message, one line per field not asked yet. Every
   line offers three answers: a value, **`unknown`** (the person does not
   know) or **`N/A`** (does not apply, or they do not want it stored).
3. **Guesses**: a guess the agent can support (a folder name, MapMyCells'
   taxonomy) goes on its line, marked as a guess, and is recorded only
   when the person confirms it.
4. **Recorded**: every answer — values under their index columns
   (provenance source `input`); `unknown` and `N/A` in
   `meyes_provenance.not_given` (`"unknown"` | `"n/a"`), never as values,
   so no one asks again. A DOI that is N/A is `publication_verify_status`
   `no_associated_publication`. An empty answer takes one back (asked
   again). Earlier answers are kept on every write.
5. **Never**: a value the person did not give or confirm; a question asked
   twice; a write into a store the pipeline did not prepare.

## 4. The agent API (`/api/agent/v1`)

What the MCP process calls. Versioned in the path (§8), JSON only,
stateless, every response bounded. Authentication is a bearer token
(§6); without one the caller is anonymous.

| Method and path | Tool |
|---|---|
| `GET /catalog/search` | `meyes_search_datasets` |
| `GET /catalog/facets` | `meyes_list_facets` |
| `GET /catalog/{id}` | `meyes_get_dataset` (catalog row) |
| `GET /catalog/{id}/genes` | `meyes_list_genes` |
| `GET /datasets/{id}` | `meyes_get_dataset` (app dataset) |
| `GET /datasets/{id}/genes` | `meyes_list_genes` |
| `GET /me` | `meyes_whoami` |
| `GET /me/datasets` | `meyes_list_my_datasets` |
| `GET /me/datasets/{id}/status` | `meyes_get_processing_status` |
| `GET /projects`, `GET /projects/{id}` | `meyes_list_projects`, `meyes_get_project` |

Errors are `{ "error": code, "message": text }` with the HTTP status of
§6.5. `message` says how to recover.

**Sidecar files.** For an entry whose `s3BaseUrl` is a store
(`…/<name>.zarr`), the folder holding it is read for `catalog.json`,
`stats.json` and `qc.json` ([schemas/](schemas/)); a folder URL is read
as is. Only HTTPS URLs on S3 hosts are fetched (no server-side request to
an arbitrary host); each file is ≤ 256 KB, fetched with a 5 s timeout and
cached for an hour. A missing or invalid file is reported as absent —
legacy and non-BIL folders have none.

## 5. Not in this version

Agent upload (plan P1). Admin actions. Any byte transfer through the agent.

## 6. Authorization: OAuth 2.1

MERFISHEYES is its own authorization server, following the MCP
authorization specification (draft revision read 2026-11-06:
`modelcontextprotocol.io/specification/draft/basic/authorization`). The
site's sign-in (NextAuth: Google, email code) stays the login; the
authorization server adds consent, grants and tokens.

### 6.1 Endpoints and discovery

| Endpoint | Path |
|---|---|
| Issuer | the site origin (`NEXT_PUBLIC_APP_URL`), no path |
| AS metadata (RFC 8414) | `/.well-known/oauth-authorization-server` |
| Protected resource metadata (RFC 9728) | `/.well-known/oauth-protected-resource` (the agent API), `/.well-known/oauth-protected-resource/api/agent/v1`, `/.well-known/oauth-protected-resource/mcp`; any other path is 404 (`lib/oauth/protected-resource.ts`) |
| Authorization | `/oauth/authorize` (a page: sign-in, then consent) |
| Token | `/api/oauth/token` |
| Revocation (RFC 7009) | `/api/oauth/revoke` |
| Dynamic registration (RFC 7591, deprecated in MCP, kept for older clients) | `/api/oauth/register` |

AS metadata advertises: `response_types_supported: ["code"]`,
`grant_types_supported: ["authorization_code", "refresh_token"]`,
`code_challenge_methods_supported: ["S256"]`,
`token_endpoint_auth_methods_supported: ["none"]`,
`client_id_metadata_document_supported: true`,
`authorization_response_iss_parameter_supported: true`,
`scopes_supported`, `registration_endpoint`, `revocation_endpoint`.

### 6.2 Clients

All clients are public (no secret). In the order the spec gives:

1. **Client ID Metadata Documents.** A `client_id` that is an HTTPS URL
   with a path is fetched (§4's limits; no redirects; private and
   loopback addresses refused), and must be JSON whose `client_id` equals
   the URL exactly and that lists `client_name` and `redirect_uris`.
   Cached by HTTP headers, at most a day.
2. **Dynamic registration**: `redirect_uris` (required), `client_name`;
   returns a `client_id`.

Our own package, `merfisheyes-mcp`, identifies by the site's document
`<issuer>/oauth/merfisheyes-mcp.json` (`app/oauth/merfisheyes-mcp.json`;
loopback redirect, any port), so its consent page names the site as
publisher. Against an `http://` issuer (a local server), which cannot be
fetched as a document, it registers (2.).

Redirect URIs are HTTPS or loopback (`http://127.0.0.1`, `http://[::1]`,
`http://localhost`). Matching is exact, except that a loopback URI may use
any port (RFC 8252 §7.3).

### 6.3 Scopes

| Scope | Grants |
|---|---|
| `catalog:read` | Public catalog. Held by everyone; never needs consent. |
| `projects:read` | The person's projects and datasets in the grant's reach. |
| `projects:write` | Create, edit, delete projects; change membership. |
| `datasets:write` | Edit, overlay, register, submit, withdraw, delete the person's datasets. |
| `viewer:control` | Drive a paired tab. |
| `export` | Write tables to the person's disk. |

`scopes_supported` in the resource metadata is the minimal set
(`catalog:read projects:read`); a tool that needs more answers 403 with
the scope to ask for (§6.5) and the client steps up.

### 6.4 Grants and tokens

- **Consent** shows the client's name, its `client_id` host and the
  redirect host, warns when the redirect is loopback only ("an app on your
  computer"), lists the scopes in words, and asks for the reach: **all my
  projects** or **these projects** (a picker). Both are stored on the grant.
- One **grant** per (person, client): scopes, reach, resource. Consenting
  again updates it.
- **Authorization code**: single use, 5 minutes, bound to the client,
  redirect URI, PKCE challenge (`S256` only) and `resource`. The redirect
  carries `code`, `state` and `iss`.
- **Access token**: opaque, 1 hour, stored as a SHA-256 hash, bound to one
  `resource` (RFC 8707). The API accepts only tokens whose resource is one
  of its own (`/api/agent/v1`, later `/api/mcp`).
- **Refresh token**: opaque, 30 days, rotated on every use. Presenting a
  used refresh token revokes the whole grant (theft detection).
- **Revocation**: the person revokes a connected agent in `/account`; that
  revokes the grant and every token issued under it.

### 6.5 Errors at the API

| Case | Answer |
|---|---|
| No token, or invalid / expired / revoked / wrong-resource token | 401, `WWW-Authenticate: Bearer resource_metadata="…", scope="…"` |
| Valid token, scope missing | 403, `WWW-Authenticate: Bearer error="insufficient_scope", scope="<all scopes this call needs>", resource_metadata="…"` |
| Not visible (§2) | 404 |
| Over a rate limit | 429, `Retry-After: <seconds>`, `{ "error": "rate_limited", "message": … }` |

**Rate limits** (`lib/rate-limit.ts`, counted in Postgres since serverless
instances share nothing; fixed windows): without a token 60 calls a minute
per address; with one 300 a minute per grant and 10,000 a day per person;
`GET /catalog/{id}`, `GET /datasets/{id}` and `GET /me/datasets/{id}/status`
(they read S3 or ask AWS Batch) 30 a minute per caller. On the
authorization server: registration 10 an hour per address, the token
endpoint 30 a minute per client and address, consent decisions 20 an hour
per person.

## 6.6 The remote MCP server (`/mcp`, plan pillar E)

`POST|GET|DELETE /mcp`: MCP over Streamable HTTP, stateless (a fresh
server per request, `createMcpHandler`; `lib/mcp/server.ts`). Two
protected resources now: the agent API (`<issuer>/api/agent/v1`) and the
connector (`<issuer>/mcp`); a token is for exactly one (RFC 8707), so a
`/mcp` token is refused by the agent API and the other way round.

- **Sign-in is required.** A request without `Authorization` is answered
  401 with `WWW-Authenticate: Bearer resource_metadata="<issuer>/.well-known/oauth-protected-resource/mcp", scope="catalog:read projects:read"`
  — how a connector discovers the authorization server and signs the
  person in (the same consent page). The site's session cookie is never
  accepted at `/mcp`.
- **Tools:** the package's own definitions (one implementation, D23):
  catalog, account reads and `meyes_open_view` (no `open` option); not
  `meyes_sign_in` / `meyes_sign_out` / `meyes_open_local`, which need the
  person's computer. Instructions: the package's text for a connector
  (`packages/merfisheyes-mcp/src/instructions.ts`).
- **Data:** the tools call the agent API's route handlers in process
  (`lib/agent/in-process.ts`) as the caller `/mcp` verified, handed over
  through a `WeakMap` keyed by the request object (`trustCaller`) that only
  server code can fill — the same visibility, scopes, rate limits and
  answers as over HTTP; failures become tool errors with the connector's
  advice (reconnect, not `meyes_sign_in`).
- **Version:** `serverInfo.version` is the package's `VERSION`
  (`src/config.ts`), the same number as the npm package.
- **Usage log:** each tool call writes one row to `agent_tool_calls`
  (`lib/mcp/usage.ts`): the tool's name, the user, the grant and the
  client's name (for a signed-in caller), its duration in milliseconds,
  `ok` or `error`, and the version. **Never the arguments or an error's
  text**, because either can hold what someone asked. The row is written
  after the answer is sent (`after`). A failed write is only logged to the
  console, so it never changes or delays an answer.

## 7. The bridge (step 5)

The MCP process listens on `127.0.0.1` (a WebSocket, random port); the tab
connects after the person clicks *Connect agent* and types the 6-digit
code the process printed. Every message is JSON with a `type`.

| Message | From | Fields |
|---|---|---|
| `hello` | tab | `protocol` (`"1.0"`), `app` (site version), `commands` (names it implements, with versions), `panels` (what each shows), `pairing` (the code) |
| `welcome` | process | `protocol`, `session` (id) — or `refuse` with a reason |
| `command` | process | `id`, `name`, `args` |
| `result` | tab | `id`, `ok`, `data` or `error: { code, message }` |
| `event` | tab | `name` (`view_changed`, `selection`, `panel_closed`, `disconnecting`), `data` |
| `ping` / `pong` | either | — |

The process checks the WebSocket `Origin` is the site, refuses a second
tab unless the person allows it, and drops the connection on a wrong
code. The tab shows an "agent connected" indicator with a disconnect
button for as long as the connection is open. JSON Schemas for these
messages are added in step 5 (`schemas/bridge.schema.json`).

## 8. Stability

- **Tools and the agent API**: within a major version, changes are
  additive only — new tools, new optional arguments, new response fields.
  A tool or field to be removed is marked deprecated in its description
  for one minor release first. A breaking change is a new path
  (`/api/agent/v2`) served beside the old.
- **Bridge**: `protocol` is `major.minor`. The tab and the process refuse
  a different major; within a major each side uses only the commands the
  other listed in `hello`.
- **Data the tools read**: `stats.json`, `qc.json`, `catalog.json` follow
  their schemas; `scripts/validate_sidecars.py` is the gate for changing
  what writes them. DE stats and expression are read through the viewer's
  own readers (`ChunkedDataAdapter`, `SpatialDataTableAdapter`,
  `lib/utils/de-stats.ts`), so a format change is made once.

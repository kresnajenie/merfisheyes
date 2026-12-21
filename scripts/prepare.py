#!/usr/bin/env python3
"""Prepare spatial data for MERFISHEYES: whatever you have becomes one SpatialData store.

  python scripts/prepare.py INPUT OUT [--name NAME] [--no-images] [--keep-z]
                            [--cluster] [--labels CSV]...
                            [--molecule-columns GENE,X,Y[,Z] | gene=G,x=X,y=Y[,z=Z][,cell=C]] [--workers N]
                            [--sets 1,2,9] [--labels-from H5AD] [--mosaics A,B] [--resume]

Run it on your own machine to prepare data before you drop or upload it. The
server's worker is moving to this same script (docs/plans/ONE-PIPELINE.md,
step 2); once it has, "Upload & process on server" and a local run give the
same store. Install what it needs once:

  python3.12 -m venv .venv && source .venv/bin/activate
  pip install -r scripts/requirements.txt

INPUT is recognised by what is in it, never by its name:

  an AnnData table     a .h5ad file, or an AnnData Zarr folder (v2 or v3)
  a Xenium export      the folder holding experiment.xenium
  a MERSCOPE region    the folder holding cell_by_gene.csv and cell_metadata.csv
  a Visium output      Space Ranger's outs/ (spatial/ and a feature matrix)
  a raw MERFISH run    the lab pipeline's final_spots/ + final_mats/ .npz
                       (docs/specs/raw-merfish-profile.md); --sets picks
                       sets, --labels-from adds an .h5ad's labels by cell name,
                       --mosaics picks which folders of mosaics go under the cells (default: all;
                       --no-images: none)
  molecules only       a .parquet / .csv with a gene column and x, y (, z)
                       columns: Xenium's and MERSCOPE's names, or your own
                       (Gene, X, Y, Z... in any case; else --molecule-columns)
  a folder of parts    a table, a molecule table and an OME-Zarr image side
                       by side (what scripts/prepare_folder.py takes)

OUT is written and nothing in INPUT is changed. OUT holds exactly:

  NAME.zarr/      the SpatialData store: tables/table (X, with a CSC copy in
                  layers/X_csc unless X is CSC; obsm/spatial; control probes
                  left out), points/molecules (tiled, when there are molecules;
                  flat on the cells' plane unless --keep-z keeps their z),
                  shapes/cell_boundaries (when the input has polygons),
                  images/... (when the input has an image; --no-images skips it);
                  the DEG panel's stats for every categorical column in the
                  table's varm / uns (scripts/de_stats.py); the dataset's
                  metadata in its root attributes (docs/specs/metadata.md §4,
                  scripts/metadata/build_metadata.py; --metadata adds what only
                  a person knows), not yet validated
  mapping.json    {"cells": "NAME.zarr"}
  stats.json      what was written: cells, genes, molecules, the input kind, and
                  the pipeline's version and packages

Drag OUT onto the homepage to look at it, then Upload & Save to keep it.

Exit codes: 0 written and validated; 2 INPUT not recognised; 3 INPUT
incomplete or unusable (the message names what is missing); 4 the store was
written but scripts/validate_store.py failed it.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import meyes_common  # noqa: E402
import prepare_folder  # noqa: E402

PACKAGES = ["anndata", "numpy", "pandas", "pyarrow", "scipy", "spatialdata", "spatialdata-io", "zarr"]


class Unrecognised(Exception):
    """INPUT is none of the kinds this script knows."""


# ── what INPUT is ────────────────────────────────────────────────────────

def recognise(path: Path, molecule_columns: str | None = None) -> str:
    """`h5ad`, `table` (AnnData Zarr), `xenium`, `merscope`, `visium`,
    `merfish_run` (the baseline shape), `merfish_final` (a decoder's final spots, field by
    field and group: raw_merfish_final), `merfish_fields` (a run saved field by field, or a
    folder inside one), `transcripts` or `folder`."""
    if path.is_file():
        kind = prepare_folder.kind_of(path, molecule_columns)
        if kind == "h5ad":
            return "h5ad"
        if kind == "transcripts":
            return "transcripts"
        raise Unrecognised(
            f"{path.name}: neither an .h5ad nor a molecule table (a .parquet / .csv "
            "with a gene column and x, y columns; name them with --molecule-columns)"
        )
    if not path.is_dir():
        raise Unrecognised(f"{path}: no such file or folder")
    if (path / "experiment.xenium").exists():
        return "xenium"
    if (path / "cell_by_gene.csv").exists() and (path / "cell_metadata.csv").exists():
        return "merscope"
    import raw_merfish_final

    if raw_merfish_final.looks_like(path):
        # before the baseline: a folder of a decoder's final spots may be named final_spots too
        return "merfish_final"
    if (path / "final_spots").is_dir():
        # before the folder of parts: a run folder often holds .h5ad files too
        import raw_merfish

        try:
            raw_merfish.detect(path)
        except raw_merfish.NotARun as e:
            raise Unrecognised(str(e))
        return "merfish_run"
    import raw_merfish_fields

    if raw_merfish_fields._looks_like_root(path):
        return "merfish_fields"
    if (path / "spatial").is_dir() and (
        any(path.glob("*feature_bc_matrix*")) or (path / "binned_outputs").is_dir()
    ):
        return "visium"
    kind = prepare_folder.kind_of(path, molecule_columns)
    if kind in ("table3", "table2"):
        return "table"
    parts = prepare_folder.find_parts(path, molecule_columns)
    if kind == "store" or any(parts.values()):
        return "folder"
    try:   # a folder inside a field-by-field run (its decode folder, a set's folder): the run
        raw_merfish_fields.find_root(path)
        return "merfish_fields"
    except raw_merfish_fields.NotFields:
        pass
    raise Unrecognised(
        f"{path}: not an AnnData table, a Xenium export, a MERSCOPE region, a "
        "Visium output, a molecule table nor a folder holding any of them"
    )


# ── writing OUT ──────────────────────────────────────────────────────────

def stage(source: Path, folder: Path) -> Path:
    """`source` inside `folder` for prepare_folder, which works in a folder
    of parts: read-only parts are linked; a Zarr table or store, which it
    edits or moves, is copied, so INPUT is never changed."""
    target = folder / source.name
    edited = source.is_dir() and prepare_folder.kind_of(source) in ("store", "table3")
    if edited:
        shutil.copytree(source, target)
    else:
        target.symlink_to(source.resolve(), target_is_directory=source.is_dir())
    return target


def write_transcripts(source: Path, out: Path, name: str, columns: str | None, log, keep_z: bool = False) -> None:
    """Molecules only: a store holding the tiled points element."""
    import transcripts_to_points

    store = out / f"{name}.zarr"
    transcripts_to_points.convert(source, store, columns=columns, keep_z=keep_z, log=log)
    (out / "mapping.json").write_text(json.dumps({"cells": store.name}, indent=2) + "\n")


def mapped_store(out: Path) -> Path | None:
    """The store mapping.json names, when it does."""
    mapping = prepare_folder.read_json(out / "mapping.json") or {}
    cells = mapping.get("cells")
    return out / cells if cells else None


def pipeline_version() -> str:
    """The pipeline's version: MERFISHEYES_PIPELINE_VERSION (the worker image
    sets it), else the git commit of these scripts."""
    if os.environ.get("MERFISHEYES_PIPELINE_VERSION"):
        return os.environ["MERFISHEYES_PIPELINE_VERSION"]
    try:
        return subprocess.run(
            ["git", "-C", str(HERE), "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True, check=True,
        ).stdout.strip()
    except Exception:  # noqa: BLE001 — not a checkout
        return "unknown"


def package_versions() -> dict[str, str]:
    from importlib.metadata import PackageNotFoundError, version

    found = {}
    for name in PACKAGES:
        try:
            found[name] = version(name)
        except PackageNotFoundError:
            pass
    return found


def store_stats(store: Path) -> dict:
    """What the store holds: cells and genes of its table, molecules and
    genes of its points element, its images."""
    import zarr

    root = zarr.open_group(store, mode="r")
    stats: dict = {"cells": 0, "genes": 0, "molecules": 0, "molecule_genes": 0, "dims": 2, "images": []}
    if "tables" in root:
        table = root["tables"][prepare_folder.default_table_name(store)]
        x = table["X"]
        shape = x.attrs.get("shape") or list(x.shape)
        stats["cells"], stats["genes"] = int(shape[0]), int(shape[1])
        spatial = table["obsm"]["spatial"]
        stats["dims"] = 3 if (spatial.shape[1] if hasattr(spatial, "shape") else 2) >= 3 else 2
        uns = table["uns"] if "uns" in table else {}
        stats["de_stats"] = sorted(uns["merfisheyes_de"]) if "merfisheyes_de" in uns else []
    if "points" in root:
        import points_zarr

        for name in root["points"]:
            attrs = root["points"][name].attrs
            if not attrs.get("points:version"):
                continue
            stats["molecules"] += int(attrs.get("points:n_points") or 0)
            # The genes: the categories of the element's feature column
            frame = root["points"][name]["0"]["feature_major"]
            feature = points_zarr._col(frame, attrs["spatialdata_attrs"]["feature_key"])
            stats["molecule_genes"] = max(stats["molecule_genes"], int(feature["enum_values"].shape[0]))
            # 3-D when the cells or the molecules are (--keep-z: 3-D molecules over flat cells)
            stats["dims"] = max(stats["dims"], len(attrs.get("axes") or ["x", "y"]))
    if "images" in root:
        stats["images"] = sorted(root["images"])
    return stats


def prepare(
    source: Path,
    out: Path,
    *,
    name: str | None = None,
    images: bool = True,
    cluster: bool = False,
    labels: Path | list[Path] | None = None,
    molecule_columns: str | None = None,
    workers: int = 4,
    keep_z: bool = False,
    metadata: dict | None = None,
    sets: list[str] | None = None,
    labels_from: Path | None = None,
    mosaics: list[str] | None = None,
    min_molecules: int = 0,
    mapmycells: Path | None = None,
    species: str = "mouse",
    fields: dict | None = None,
    resume: bool = False,
    log=print,
) -> int:
    source = Path(source).resolve()
    out = Path(out).resolve()
    if isinstance(sets, str):
        sets = [x.strip() for x in sets.split(",") if x.strip()]
    try:
        kind = recognise(source, molecule_columns)
    except Unrecognised as e:
        log(f"error: {e}")
        return 2
    if mapmycells:
        # asked now, not three hours in (RAW-MERFISH 4e)
        import map_my_cell

        why = map_my_cell.check_reference(mapmycells, species)
        if why:
            log(f"error: MapMyCells: {why}")
            return 2
    notes: dict = {}      # what a run left for later (MapMyCells that failed at the end): in the record
    if out.exists() and any(not meyes_common.not_dataset(p.name) for p in out.iterdir()) and not (resume and kind in RAW_KINDS):
        if not resume:
            log(f"error: {out} is not empty; give a new folder")
            return 2
        shutil.rmtree(out)      # only a raw run resumes; anything else starts again
    out.mkdir(parents=True, exist_ok=True)
    root = None
    if kind == "merfish_fields":
        import raw_merfish_fields

        root, pointed = raw_merfish_fields.find_root(source)
        if pointed:
            log(f"{source} is inside the run {root}: the run is converted")
    name = name or (root or source).stem.removesuffix("_outs")
    conversion = None
    log(f"{source.name}: {kind} → {out}/{name}.zarr")

    label_csv = [Path(c).resolve() for c in ([labels] if isinstance(labels, (str, Path)) else labels or [])]
    # "auto": a raw run works its workers out again at each stage (meyes_common.idle_workers);
    # everything else once, here
    asked_workers = workers
    if kind not in RAW_KINDS:
        workers = meyes_common.resolve_workers(workers)
    try:
        if kind == "xenium":
            import prepare_xenium

            report = prepare_xenium.prepare_xenium(
                source, out, name=name, images=images, workers=workers, cluster=cluster,
                label_csv=label_csv, keep_z=keep_z, log=log,
            )
        elif kind == "merscope":
            import prepare_merscope

            report = prepare_merscope.prepare_merscope(
                source, out, name=name, workers=workers, cluster=cluster, label_csv=label_csv,
                keep_z=keep_z, log=log,
            )
        elif kind == "visium":
            import prepare_visium

            report = prepare_visium.prepare_visium(
                source, out, name=name, cluster=cluster, images=images, label_csv=label_csv, log=log,
            )
        elif kind == "merfish_run":
            import prepare_merfish_run
            import raw_merfish

            report = prepare_merfish_run.prepare_merfish_run(
                source, out, name=name, sets=sets, labels_from=labels_from, keep_z=keep_z,
                workers=asked_workers, cluster=cluster, label_csv=label_csv, resume=resume, images=images,
                mosaics=mosaics, min_molecules=min_molecules, mapmycells=mapmycells, species=species,
                notes=notes, image_roots=run_locations(source, source, (fields or {}).get("also"), log) if images else None,
                log=log,
            )
            conversion = {"layout": "baseline", "run": str(source),
                          "sets": [str(x) for x in sets] if sets else [x.id for x in raw_merfish.detect(source).sets],
                          "mosaics": mosaics, "labels_from": str(labels_from) if labels_from else None}
        elif kind == "merfish_fields":
            report, conversion = prepare_fields(
                source, root, out, name=name, sets=sets, fields=fields or {}, keep_z=keep_z, workers=asked_workers,
                cluster=cluster, label_csv=label_csv, resume=resume, images=images, min_molecules=min_molecules,
                mapmycells=mapmycells, species=species, notes=notes, log=log)
            if report is None:
                return 3
        elif kind == "merfish_final":
            report, conversion = prepare_final(
                source, out, name=name, sets=sets, fields=fields or {}, keep_z=keep_z, workers=asked_workers,
                cluster=cluster, label_csv=label_csv, resume=resume, min_molecules=min_molecules,
                mapmycells=mapmycells, species=species, images=images, mosaics=mosaics, notes=notes, log=log)
            if report is None:
                return 3
        elif kind == "transcripts":
            write_transcripts(source, out, name, molecule_columns, log, keep_z=keep_z)
            import validate_store

            report = validate_store.validate(out / f"{name}.zarr", out / "mapping.json")
            for level, where, msg in report.lines:
                log(f"{level:4} {where}: {msg}")
        else:
            # A table or a folder of parts, staged in OUT and prepared there
            parts = [source] if kind in ("h5ad", "table") else [
                p for p in sorted(source.iterdir()) if not meyes_common.not_dataset(p.name)
            ]
            for part in parts:
                stage(part, out)
            report = prepare_folder.prepare(
                out, name=name, cluster=cluster, molecule_columns=molecule_columns,
                workers=workers, images=images, labels=label_csv, keep_z=keep_z, log=log,
            )
            # What OUT was made from stays in INPUT; a store that was there
            # already is OUT's store (the one mapping.json names)
            kept = mapped_store(out)
            for staged in [out / p.name for p in parts] + [out / "sources"]:
                if staged == kept:
                    continue
                if staged.is_symlink() or staged.is_file():
                    staged.unlink()
                elif staged.is_dir():
                    shutil.rmtree(staged)
    except SystemExit as e:
        log(f"error: {e}")
        return 3

    store = mapped_store(out) or out / f"{name}.zarr"
    if not store.exists():
        # Nothing became a store: a merfisheyes molecule folder or an image
        # with no table to go into is not read on its own yet. Exiting 0 here
        # left an OUT whose mapping.json named nothing, which the server took
        # for a finished dataset.
        log(
            f"error: no store was written ({store.name} is missing): a merfisheyes "
            "molecule folder or an image is only read beside a table for now"
        )
        return 3
    if conversion is not None:
        # what this store was converted from, with every answer: "the remaining sets" is then
        # asked of the store alone, and converted with the same answers (raw_merfish_fields.check)
        import raw_merfish_fields

        raw_merfish_fields.record_conversion(store, {
            **conversion, "min_molecules": min_molecules, "cluster": cluster, "keep_z": keep_z,
            "mapmycells": {"reference": str(mapmycells), "species": species} if mapmycells else None,
            **({"not_done": notes} if notes else {}),
            "pipeline": pipeline_version(), "converted_at": time.strftime("%Y-%m-%dT%H:%M:%S%z")})
    stats = {
        "input": kind,
        "store": store.name,
        **(store_stats(store) if store.exists() else {}),
        "pipeline": pipeline_version(),
        "packages": package_versions(),
    }
    (out / "stats.json").write_text(json.dumps(stats, indent=2) + "\n")
    log(f"stats.json: {json.dumps({k: v for k, v in stats.items() if k != 'packages'})}")
    write_metadata(out, metadata, log)
    if kind in RAW_KINDS:
        write_report(out, log)
    return 4 if report.failed else 0


def write_report(out: Path, log) -> None:
    """A raw run's conversion report (raw_merfish_report): how it went and how well its parts
    line up, beside the store. A failure is logged and does not change the exit code."""
    try:
        import raw_merfish_report

        raw_merfish_report.write(out, log=log)
    except Exception as e:  # noqa: BLE001
        log(f"warning: conversion report not written: {type(e).__name__}: {e}")


MANAGED = ".merfisheyes"     # inside an output folder: the job and the store while it is written (the extension) — not the dataset


def work_folder(fields: dict, out: Path, name: str) -> Path:
    """A raw run's work folder: `fields["work"]` ({name} → the store's name), else OUT/NAME.work —
    beside the store, in sight, so the person sees what it is and can delete it when done."""
    asked = fields.get("work")
    return Path(str(asked).replace("{name}", name) if asked else out / f"{name}{meyes_common.WORK_SUFFIX}").expanduser().resolve()


RAW_KINDS = ("merfish_run", "merfish_fields", "merfish_final")   # converted through a work folder; resumable


def run_locations(root: Path, own: Path, also, log) -> list[Path] | None:
    """Where a run's mosaics are looked for: `own` (the folder the converter reads), then the
    run's other locations (raw_merfish.locations: the same folder on the shares beside `root`,
    and `also`). None when it has no other: `own` alone, as before."""
    import raw_merfish

    silent: list[str] = []
    where = raw_merfish.locations(root, also or (), silent=silent)[1:]
    if silent:
        log(f"{len(silent)} share(s) beside {Path(root).parent} did not answer: {', '.join(silent[:6])}")
    if not where:
        return None
    log(f"the run's other locations, searched for mosaics too: {', '.join(map(str, where))}")
    return [Path(own), *where]


def prepare_final(source: Path, out: Path, *, name: str, sets, fields: dict, keep_z: bool, workers,
                  cluster: bool, label_csv, resume: bool, min_molecules: int, mapmycells, species: str,
                  log, images: bool = True, mosaics: list[str] | None = None, notes: dict | None = None):
    """A decoder's final spots (raw_merfish_final): one version of them chosen (`fields["final_spots"]`,
    else the only one), its baseline shape built in a work folder (OUT/NAME.work unless
    `fields["work"]` says; kept, so converting again reuses the sets built), then converted like
    any run: the cells' outlines from the run's segmentation, and its mosaics (`mosaics` by name;
    None: all) looked for in every location of the run (rm.locations: the same folder on the
    shares beside it, and `fields["also"]`) and placed under the cells.
    Returns (report, conversion), or (None, None) when a question is unanswered."""
    import prepare_merfish_run
    import raw_merfish_final as rmf

    try:
        folder, _found, ask = rmf.pick(source, fields.get("final_spots"))
    except rmf.NotFinal as e:
        log(f"error: {e}")
        return None, None
    if ask:
        log(f"error: unanswered: {ask}")
        return None, None
    work = work_folder(fields, out, name)
    log(f"{folder}: the final spots → the baseline shape in {work}")
    try:
        built = rmf.build(folder, work, sets=sets, workers=meyes_common.resolve_workers(workers),
                          strict=bool(fields.get("strict")), cut=fields.get("score"), log=log)
    except rmf.NotFinal as e:
        log(f"error: {e}")
        return None, None
    chosen = [s for s in built["sets"] if not sets or s in [str(int(x)) for x in sets]]
    if not chosen:
        log(f"error: no set could be built: {'; '.join(built['left_out'].values())}")
        return None, None
    for k, why in built["left_out"].items():
        log(f"left out: set {k} — {why}")
    extra = work / rmf.EXTRA_CSV
    # the cells' outlines: the run's own segmentation, the one the molecules were counted in (read only)
    masks = rmf.cell_masks(folder, work, chosen, log, fields.get("masks")) if fields.get("masks") != "none" else {}
    # its mosaics: in the run's folder (the version's parent when the version was pointed at) and
    # its other locations — never in the work folder
    top = folder.parent if Path(source).resolve() == folder else Path(source).resolve()
    where = [top, *(run_locations(top, top, fields.get("also"), log) or [])[1:]] if images else None
    report = prepare_merfish_run.prepare_merfish_run(
        work, out, name=name, sets=chosen, keep_z=keep_z, workers=workers, cap=8, cluster=cluster,
        label_csv=[extra, *(label_csv or [])] if extra.exists() else label_csv, resume=resume, outlines=bool(masks),
        images=images, mosaics=mosaics, min_molecules=min_molecules, mapmycells=mapmycells, species=species,
        run_folder=source, scratch=work, notes=notes, cell_masks=masks or None, image_roots=where, log=log)
    return report, {"layout": "final_spots", "run": str(source), "final_spots": str(folder),
                    "sets": chosen, "score": fields.get("score"), "left_out": built["left_out"], "work": str(work),
                    "masks": sorted({(json.loads((work / "final_report.json").read_text())["sets"][k].get("masks") or {}).get("kind")
                                     for k in chosen} - {None}) or "none",
                    "images": (mosaics or "all") if images else "none",
                    "locations": [str(p) for p in where] if where else [str(source)]}


def prepare_fields(source: Path, root: Path, out: Path, *, name: str, sets, fields: dict, keep_z: bool,
                   workers: int, cluster: bool, label_csv, resume: bool, images: bool, min_molecules: int,
                   mapmycells, species: str, log, notes: dict | None = None):
    """A run saved field by field: its baseline shape built in a work folder (OUT/NAME.work
    unless `fields["work"]` says; kept, so a later conversion with more sets builds only those),
    then converted like any run. Never stops to ask once started: a field that cannot be read is
    skipped and a set that cannot be placed is left out (`fields["strict"]`: stop instead); the
    store holds the sets that built, and the conversion record says what was left out, so
    converting into the same output again tries only those.
    Returns (report, conversion), or (None, None) when a question is unanswered or no set built."""
    import prepare_merfish_run
    import raw_merfish_fields as rf

    work = work_folder(fields, out, name)
    run = rf.detect_cached(root, work, fields.get("library"), fields.get("decoded") or None, fields.get("masks"),
                           None if Path(source).resolve() == root else Path(source), log=log)
    ids = [s.id for s in run.sets]
    chosen = rf._sets_spec(sets, ids) if sets else ids
    wanted = rf._sets_spec(sets, [str(i) for i in range(1, 10_000)]) if sets else []
    unknown = [x for x in wanted if x not in ids]
    if unknown:
        log(f"error: no decoded set {', '.join(unknown)} in {root} (sets: {', '.join(ids)})")
        return None, None
    open_q = [q for q in run.questions if not q["key"].startswith("decoded:") or q["key"].split(":", 1)[1] in chosen]
    if fields.get("score") is None:
        open_q.append(rf.question("score", "the decoder's score cutoff (scoreA): the check suggests one"))
    if open_q:
        for q in open_q:
            log(f"error: unanswered: {q['text']}")
        return None, None
    colours = fields.get("images", [-1]) if images else None
    log(f"{root.name}: sets {', '.join(chosen)} → the baseline shape in {work}")
    try:
        built = rf.build(run, work, sets=chosen, cut=float(fields["score"]), workers=meyes_common.resolve_workers(workers),
                         colours=colours or None,
                         strict=bool(fields.get("strict")), log=log)
    except (rf.LeftOut, rf.NotFields) as e:      # strict: the first problem stops it, said as an error
        log(f"error: {e} (strict: stopped here; the sets built before it are kept in {work})")
        return None, None
    left_out = {k: v for k, v in built.get("left_out", {}).items() if k in chosen}
    skipped = {k: sorted(v.get("fields_skipped") or {}, key=int) for k, v in built["sets"].items()
               if k in chosen and v.get("fields_skipped")}
    settled = {k: f"placed with the run's orientation ({v['orientation']}), which lined up {v['pairs_lined_up']:.0%} of"
                  f" its {v['pairs']} neighbour pairs here (other sets: all) — check its seams in the viewer"
               for k, v in built["sets"].items() if k in chosen and v.get("settled_by_run")}
    asked = chosen
    chosen = [s for s in chosen if s in built["sets"]]
    for k, why in left_out.items():
        log(f"left out: {why}")
    for k, why in settled.items():
        log(f"flagged: set {k} {why}")
    for k, fovs in skipped.items():
        log(f"skipped: set {k} field{'s' if len(fovs) > 1 else ''} {', '.join(fovs)} (their decoded files cannot be read)")
    if not chosen:
        log(f"error: none of sets {', '.join(asked)} could be built: {'; '.join(left_out.values())}")
        return None, None
    if left_out:
        log(f"the store holds sets {', '.join(chosen)}; sets {', '.join(left_out)} were left out. Converting into"
            " the same output again, with the same answers, tries only those (the rest are reused) and writes the store again")
    # the build takes up to 16 workers (meyes_common.MAX_WORKERS); writing the store holds
    # one set's molecules per worker (a few GB each), so it keeps to 8 — the memory measured
    report = prepare_merfish_run.prepare_merfish_run(
        work, out, name=name, sets=chosen, keep_z=keep_z, workers=workers, cap=8, cluster=cluster, label_csv=label_csv,
        resume=resume, images=bool(colours), min_molecules=min_molecules, mapmycells=mapmycells, species=species,
        run_folder=root, scratch=work, notes=notes, log=log,
        image_roots=run_locations(root, work, fields.get("also"), log) if colours else None)
    analysis = Path(rf.walk_cached(root, work, fields.get("library"))["analysis"])

    def rel(p):
        try:
            return str(Path(p).relative_to(analysis))
        except ValueError:
            return str(p)
    chosen_sets = [s for s in run.sets if s.id in asked]     # a left-out set's answers too: tried again with them
    masks = next((rel(s.mask_dir) for s in chosen_sets if s.mask_dir), "none")
    return report, {"layout": "fields", "run": str(root), "library": run.library, "sets": chosen,
                    "left_out": left_out, "fields_skipped": skipped, "flagged": settled,
                    "score": float(fields["score"]), "decoded": {s.id: rel(s.decode_dir) for s in chosen_sets},
                    "masks": masks, "images": colours, "work": str(work)}


def write_metadata(out: Path, metadata: dict | None, log) -> None:
    """The store's metadata into its root attributes (docs/specs/metadata.md §4), from
    stats.json, any catalog.json beside it and METADATA. Not validated here (that is the
    Lamin side's bionty check); a failure is logged and does not change the exit code."""
    sys.path.insert(0, str(HERE / "metadata"))
    try:
        import build_metadata

        store, blocks = build_metadata.build(out, metadata)
        build_metadata.write(store, blocks)
        m = blocks["meyes_metadata"]
        log(f"metadata: {m.get('organism') or 'organism unknown'} / {m.get('tissue')} / "
            f"{m.get('technology') or 'technology unknown'}, {m.get('meyes_matrix_hash', '')[:20]}…")
    except Exception as e:  # noqa: BLE001
        log(f"warning: metadata not written: {type(e).__name__}: {e}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        epilog="Exit codes: 0 done; 2 INPUT not recognised; 3 INPUT incomplete; 4 the store failed validation.",
    )
    ap.add_argument("input", type=Path, help="what you have: a file or a folder (see above)")
    ap.add_argument("out", type=Path, help="a new folder to write; it is what you drop or upload")
    ap.add_argument("--name", help="the store's name (default: INPUT's)")
    ap.add_argument("--no-images", action="store_true", help="leave an image that INPUT has out of the store")
    ap.add_argument("--keep-z", action="store_true", help="keep the molecules' z (3-D); by default they are flat")
    ap.add_argument("--cluster", action="store_true", help="Leiden clusters + DEGs when the table has no cell types (labels given here do not count)")
    ap.add_argument("--labels", type=Path, action="append",
                    help="per-cell labels to add to the table (a MapMyCells CSV, an artifact mask); "
                         "repeat for several, merged in the order given")
    ap.add_argument("--molecule-columns", help="a molecule table's columns as GENE,X,Y[,Z] when they are not recognised, or gene=G,x=X,y=Y[,z=Z][,cell=C] to also split assigned and unassigned molecules by C")
    ap.add_argument("--workers", type=meyes_common.workers_arg, default="auto",
                    help="a number, or auto (default): half the idle cores, 4–16, worked out at each stage")
    ap.add_argument("--sets", help="a raw MERFISH run: only these sets, e.g. 1,2,9")
    ap.add_argument("--mosaics", help="a raw MERFISH run: only these folders of mosaics (e.g. H0_final,Cre_mk)")
    ap.add_argument("--min-molecules", type=int, default=0,
                    help="a raw MERFISH run: leave out cells with fewer molecules (the check shows where the knee is)")
    ap.add_argument("--mapmycells", type=Path, help="a raw MERFISH run: type the cells with MapMyCells against this reference folder")
    ap.add_argument("--labels-from", type=Path,
                    help="a raw MERFISH run: an .h5ad of the same run whose labels and embeddings join by cell name")
    ap.add_argument("--species", default="mouse", help="with --mapmycells: the reference's species (mouse, human)")
    ap.add_argument("--score", type=float,
                    help="a run saved field by field: keep the decoder's candidates with scoreA ≥ this (the check suggests one);"
                         " final spots: a stricter cutoff than the decoder's own (default: none)")
    ap.add_argument("--decoded", action="append", default=[],
                    help="a run saved field by field: SET=FOLDER (relative to analysis/) where a set was decoded twice")
    ap.add_argument("--final-spots", help="a decoder's final spots: which version (a folder's name or path),"
                    " when the run holds several")
    ap.add_argument("--also", type=Path, action="append", default=[],
                    help="a raw MERFISH run spread over several folders: another of its folders (repeat); the same"
                         " folder on the shares beside INPUT's is found without it")
    ap.add_argument("--masks", help="a raw run's cell outlines: a field run's masks folder (relative to analysis/), a final-spots"
                    " run's segmentation by name, or none")
    ap.add_argument("--library", help="a run saved field by field: the library, when it has several")
    ap.add_argument("--raw-images", default="-1",
                    help="a run saved field by field: colours of the raw stacks to image (-1: the last, DAPI; none)")
    ap.add_argument("--work", type=Path,
                    help="a raw run: where its work folder (the run rebuilt per set) is built and kept; {name} is the store's name (default: OUT/{name}.work)")
    ap.add_argument("--strict", action="store_true",
                    help="a run saved field by field: stop at the first field or set that cannot be read or placed"
                         " (by default it is skipped, the rest converted, and the end says what was left out)")
    ap.add_argument("--resume", action="store_true",
                    help="a raw MERFISH run: keep what an interrupted conversion into OUT already wrote")
    ap.add_argument("--metadata", type=Path,
                    help="JSON of what only a person knows (organism, tissue, title, …) as index column "
                         "names (docs/specs/metadata.md §3); written into the store's attributes")
    args = ap.parse_args(argv)
    metadata = None
    if args.metadata:
        try:
            metadata = json.loads(args.metadata.read_text())
        except (OSError, ValueError) as e:
            print(f"error: --metadata {args.metadata}: {e}")
            return 2
    return prepare(
        args.input,
        args.out,
        name=args.name,
        images=not args.no_images,
        cluster=args.cluster,
        labels=args.labels,
        molecule_columns=args.molecule_columns,
        workers=args.workers,
        keep_z=args.keep_z,
        metadata=metadata,
        sets=args.sets,
        mosaics=args.mosaics.split(",") if args.mosaics else None,
        min_molecules=args.min_molecules,
        mapmycells=args.mapmycells,
        labels_from=args.labels_from.resolve() if args.labels_from else None,
        species=args.species,
        fields={"final_spots": args.final_spots, "score": args.score, "decoded": dict(d.split("=", 1) for d in args.decoded) or None,
                "masks": args.masks, "library": args.library, "also": [str(p) for p in args.also], "work": args.work, "strict": args.strict,
                "images": None if args.raw_images.lower() == "none" else [int(c) for c in args.raw_images.split(",")]},
        resume=args.resume,
    )


if __name__ == "__main__":
    sys.exit(main())

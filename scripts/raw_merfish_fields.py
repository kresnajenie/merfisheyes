#!/usr/bin/env python3
"""A raw MERFISH run saved field by field (RAW-MERFISH step 5, the first layout beyond the
baseline): brought into the baseline shape (docs/specs/raw-merfish-profile.md) from the raw
output alone, so the one converter (prepare_merfish_run.py) does the rest.

The layout (Sam's PVT3_7, the storm-control scopes):

  image/<library>/H<round>/H<round>_<library>_set<K>/Conv_zscan<K>_<NNN>.xml
      per field: stage_position (µm), camera flips, z_offsets (start:stop:step:colours),
      the objectives' µm per pixel
  analysis/**/decode*_set<K>[suffix]/decodedNew_Conv_zscan<K>_<NNN>.npz
      the decoder's candidates: X3d (z plane, x px, y px — x is image axis 1), icodesN
      (into gns_names: genes and blank codewords), scoreA, dist_best
  analysis/**/<masks>/Conv_zscan<K>_<NNN>--*--*segm.npz
      label masks (z, x, y), downsampled, `shape` the full field — when present

What is done here, and why (each checked on PVT3_7 set 1):

- **Candidates → molecules.** Keep scoreA ≥ the person's cutoff; the decoder lists most
  molecules several times (same gene within 0.25 µm in 3-D: 1.71 M candidates → 285 k
  molecules at −0.5): those are merged, the best score kept.
- **Orientation and pixel size, from the overlaps.** Neighbouring fields image the same
  ~20 µm strip; placed right, the same molecules land together. Each dihedral orientation of
  the field's content × each pixel size the xml lists is scored by the sharpness of the
  displacement peak between neighbours' same-gene molecules (set 1: "swap + flip y" with
  0.108 µm, peaks 26–97× the background; every other orientation at chance on a pair).
- **Camera rotation and scale, from the same peaks.** The peak sits at (C⁻¹ − I)·Δstage for
  a camera rotated and scaled by C against the stage (set 1: ~0.5°, ~1 %): fitted per set,
  the frame is turned by it so fields stay axis-aligned and µm stay true.
- **Overlaps.** A molecule is kept only in the field whose centre is nearest (the
  baseline's rule); cells are left to the converter, which applies the same rule.
- **Cells.** A mask label is a cell, `<field>--<label>`, at its voxels' centroid; a molecule
  counts for the label it lies in or within 2.5 µm of (Jess's Step5 rule), so the cell ×
  gene counts are made here — the lab's own cell-by-gene files are not read.

Writes WORK/final_spots/spots_final_set<K>.npz (members stored), WORK/final_mats/<field>--mat.npz,
WORK/Segmentation2d/<field>--<round>_set<K>--segm.npz (masks turned to the frame) and
WORK/fields_report.json. Pickles are never opened.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
import time
import zipfile
import errno
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

ASSIGN_UM = 2.5         # a molecule counts for a cell within this of its voxels (Step5)
MERGE_UM = 0.25         # same-gene candidates closer than this are one molecule
SEARCH_UM = 25.0        # largest stage error looked for between neighbours
PAIRS = 16              # neighbour pairs used to fit orientation and camera
SHARP = 3.0             # a displacement peak this many times the next tallest: the pair lines up
MAX_WORKERS = 16        # half the idle cores, at most this: Sam's set 4 built in 520 s with 8 and 378 s
                        # with 16 (load 35–46, 64 cores; 0.9 GB either way) — 2026-12-05
PLACE_CUT = -0.5        # placement reads molecules at least this sure, whatever the cutoff kept:
                        # bright ones line the overlaps up, and a loose cutoff (−1.0 on Sam's run)
                        # makes the overlap search many times slower for nothing
# Names differ from lab to lab and person to person: files are recognised by kind and by a
# field key (the set's number and the field's) found anywhere in the name, never by an exact name.
FIELD_KEYS = [
    re.compile(r"(?:zscan|scan)[_-]?(?P<set>\d+)[_-]+(?P<fov>\d{1,4})(?!\d)", re.I),               # Conv_zscan1_100
    re.compile(r"set[_-]?(?P<set>\d+)\D{0,12}?(?:fov|field|pos|f)[_-]?(?P<fov>\d{1,4})(?!\d)", re.I),  # set1_fov012
    re.compile(r"(?:fov|field|pos)[_-]?(?P<fov>\d{1,4})\D{0,12}?set[_-]?(?P<set>\d+)(?!\d)", re.I),    # fov012_set1
]
ROUND_DIR = re.compile(r"^(?:h|hyb|hybe|round|r)[_-]?(?P<round>\d+)$", re.I)
# a round, its library and its set in one folder name, at the run's top (Mahsa: H1_MER_set1)
ROUND_LIB_SET = re.compile(r"^(?:h|hyb|hybe|round|r)[_-]?(?P<round>\d+)_(?P<lib>[A-Za-z0-9]+)_set[_-]?(?P<set>\d+)$", re.I)
SET_DIR = re.compile(r"set[_-]?(?P<set>\d+)(?!\d)", re.I)
MASK_WORDS = ("segm", "mask", "label")
NOT_DECODED = ("drift", "quiet", "score", "psf", "flat")


def field_key(name: str) -> tuple[str, str] | None:
    """(set, field) of a file name — numbers as written, without leading zeros on the set."""
    for pat in FIELD_KEYS:
        if m := pat.search(name):
            return str(int(m["set"])), m["fov"]
    return None


def is_decoded(name: str, folder: str = "") -> bool:
    low = name.lower()
    return (low.endswith(".npz") and ("decod" in low or "decod" in folder.lower())
            and not any(w in low for w in NOT_DECODED + MASK_WORDS))


def is_mask(name: str, folder: str = "") -> bool:
    """A label mask: its name says so, or its folder does (Mahsa: segmentation/Conv_zscan1_000--H1_MER.npz)."""
    low = name.lower()
    return low.endswith(".npz") and (any(w in low for w in MASK_WORDS) or any(w in folder.lower() for w in MASK_WORDS))


def is_xml(name: str) -> bool:
    return name.lower().endswith(".xml")


DECODED_MEMBERS = {"X3d", "icodesN", "scoreA"}     # a decoder's candidates (ioMicro / mermake)
MASK_MEMBERS = ({"segm"}, {"masks"}, {"labels"}, {"mask"})


def holds(path: Path, wanted) -> bool:
    """A file's members, read from the zip's directory alone (no array is read, no pickle opened):
    names alone mislead — Mahsa's decoded_BsV2/ holds barcode fits, not molecules."""
    try:
        with np.load(path, allow_pickle=False) as z:
            have = set(z.files)
    except Exception:  # noqa: BLE001 — not an npz we can read
        return False
    return any(w <= have for w in wanted) if isinstance(wanted, tuple) else wanted <= have


def _first(folder: Path, test, sid: str) -> Path | None:
    for p in os.listdir(folder):
        if test(p) and (k := field_key(p)) and k[0] == sid:
            return folder / p
    return None


def _index(folder: Path, kind, sid: str) -> dict[str, str]:
    """A folder's files of one kind for one set: field → file name."""
    out = {}
    for p in os.listdir(folder):
        ok = kind(p, folder.name) if kind in (is_decoded, is_mask) else kind(p)
        if ok and (k := field_key(p)) and k[0] == sid:
            out.setdefault(k[1], p)
    return out


class NotFields(Exception):
    """Not a field-by-field raw run, or a choice only the person can make."""


class LeftOut(Exception):
    """A set this conversion cannot place or read: left out, and the other sets go on (a long
    conversion never stops to ask; the end says what was left out, and converting the same
    output again tries only those sets). With strict, the conversion stops instead."""


def fatal(e: BaseException) -> bool:
    """Errors that are this computer's, not the data's: a full disk or no memory stops the
    conversion whatever strict says (every later set would fail the same way)."""
    return isinstance(e, (MemoryError, KeyboardInterrupt)) or (
        isinstance(e, OSError) and e.errno in (errno.ENOSPC, errno.EDQUOT, errno.EROFS))


IMAGE_DIRS = ("image", "images", "raw", "data")
ANALYSIS_DIRS = ("analysis", "analyses", "processed", "output")
UP = 6                  # how far above the folder the person named a run's root is looked for


def _looks_like_root(d: Path) -> bool:
    """A run's top, from its folder names alone (nothing inside is read)."""
    top = _dirs(d)
    names = {p.name.lower() for p in top}
    if names & set(IMAGE_DIRS) and names & set(ANALYSIS_DIRS):
        image = next(p for p in top if p.name.lower() in IMAGE_DIRS)
        return any(ROUND_DIR.match(r.name) for lib in _dirs(image) for r in _dirs(lib))
    return any(ROUND_LIB_SET.match(p.name) for p in top)


def find_root(path: Path) -> tuple[Path, Path | None]:
    """The run that `path` is, or is inside (a decode folder, a set's folder, analysis/): people
    point at the folder they work in, not at the run's top. Returns (root, the folder named when
    it is inside the run). Raises NotFields when neither it nor a folder above it is a run."""
    path = Path(path).expanduser().resolve()
    for i, d in enumerate([path, *path.parents][:UP + 1]):
        if d.is_dir() and _looks_like_root(d):
            return d, (path if i else None)
    raise NotFields(f"{path} is not a field-by-field raw run, nor inside one: no folder up to {UP} levels above it"
                    " holds image/ + analysis/ (image/<library>/H<round>/…) or H<round>_<library>_set<K>/ folders")


OLD = re.compile(r"(^x{2,}|old|bak|backup|tmp|temp|test|trash|unused)", re.I)
NEW = re.compile(r"(new|final|redo|rerun|fixed|v\d+$)", re.I)


NUCLEAR = re.compile(r"nucle", re.I)     # nuclear, nuclei, nucleus: masks of nuclei, not whole cells


def _suggest(options: dict[str, int], pointed: str | None, masks: bool = False) -> str:
    """Which of several decodes (or mask folders) to suggest: the one the person named, then
    not marked old, then marked new or final, then one inside the folder they named, then
    the most fields. A folder holding every set's decodes says nothing about one set: Sam's
    `decode_BRBB_PVT3_7/…_set11` (Sept.) sits in the folder named, `…_set11new` (Nov., the
    redo) beside it. Masks: whole cells before nuclei — a molecule outside the nucleus is still
    the cell's (Sam's run has SegmentationCellpose4 and WeiSegm/NuclearSegmV2_fitfovSpark)."""
    def rank(k: str):
        named = bool(pointed) and k == pointed.rstrip("/")
        inside = bool(pointed) and k.startswith(pointed.rstrip("/") + "/")
        cells = not (masks and NUCLEAR.search(k))
        return (named, not OLD.search(Path(k).name), cells, bool(NEW.search(Path(k).name)), inside, options[k], k)
    return max(options, key=rank)


def question(key: str, text: str, options: dict[str, int] | list[str] | None = None,
             suggest: str | None = None) -> dict:
    """A choice only the person can make, with what to choose from and a suggestion."""
    return {"key": key, "text": text, "options": options or [], "suggest": suggest}


# ── finding the layout ──────────────────────────────────────────────────

@dataclass
class FieldSet:
    id: str
    xml_dir: Path                     # the earliest round holding this set's fields
    decode_dirs: dict[str, int]       # candidate folders → decoded fields in each
    mask_dirs: dict[str, int]         # candidate folders → masks for this set
    decode_dir: Path | None = None    # chosen
    mask_dir: Path | None = None
    positions: int = 0                # fields with an xml: what a complete decode covers
    broken: dict = field(default_factory=dict)   # field → why its decoded file cannot be read: skipped
    _files: dict = field(default_factory=dict, repr=False)

    def _of(self, kind: str) -> dict[str, str]:
        if kind not in self._files:
            folder = {"decoded": self.decode_dir, "xml": self.xml_dir, "mask": self.mask_dir}[kind]
            test = {"decoded": is_decoded, "xml": is_xml, "mask": is_mask}[kind]
            self._files[kind] = _index(folder, test, self.id) if folder else {}
        return self._files[kind]

    def fields(self) -> list[str]:
        """Fields with both a decoded file and an xml, in field order (not those found broken)."""
        return sorted(set(self._of("decoded")) & set(self._of("xml")) - set(self.broken), key=int)

    def find_broken(self, fovs: list[str] | None = None) -> dict[str, str]:
        """Fields whose decoded file is not a readable zip holding the candidates (X3d, icodesN,
        scoreA) — Sam's set 7 field 210 holds no scoreA — read from each zip's directory alone,
        a few at a time (one small read a file). Recorded in `broken`, and left out of fields()."""
        fovs = fovs if fovs is not None else self.fields()

        def why(f):
            try:
                with np.load(self.decoded(f), allow_pickle=False) as z:
                    missing = DECODED_MEMBERS - set(z.files)
                return f"no {', '.join(sorted(missing))} in the file" if missing else None
            except Exception as e:  # noqa: BLE001 — truncated, not a zip, unreadable
                if fatal(e):
                    raise
                return f"unreadable ({type(e).__name__}: {e})"
        with ThreadPoolExecutor(16) as ex:
            for f, w in zip(fovs, ex.map(why, fovs)):
                if w:
                    self.broken[f] = w
        return {f: self.broken[f] for f in fovs if f in self.broken}

    def decoded(self, fov: str) -> Path:
        return self.decode_dir / self._of("decoded")[fov]

    def xml(self, fov: str) -> Path:
        return self.xml_dir / self._of("xml")[fov]

    def mask(self, fov: str) -> Path | None:
        name = self._of("mask").get(fov)
        return self.mask_dir / name if name else None

    def name(self, fov: str) -> str:
        """The field's name, as its xml is named (Conv_zscan1_100)."""
        return Path(self._of("xml")[fov]).stem


@dataclass
class FieldsRun:
    root: Path
    library: str
    sets: list[FieldSet]
    questions: list[dict] = field(default_factory=list)   # question(): key, text, options, suggest


def _dirs(p: Path) -> list[Path]:
    try:
        return sorted(d for d in p.iterdir() if d.is_dir() and not d.name.startswith("."))
    except OSError:
        return []


def walk(root: Path, library: str | None = None, log=None) -> dict:
    """What the run holds, from its folders: libraries, per set the folder of its positions
    (xml) and how many, and every folder of decoded fields and of masks with how many fields
    of each set it holds. Slow on a network share (PVT3_7: 20 min), so walk_cached keeps it;
    the choices among what was found are decide()'s, made again with each answer."""
    root = Path(root)
    top = _dirs(root)
    image = next((d for d in top if d.name.lower() in IMAGE_DIRS), None)
    analysis = next((d for d in top if d.name.lower() in ANALYSIS_DIRS), None)
    flat = {d: ROUND_LIB_SET.match(d.name) for d in top if ROUND_LIB_SET.match(d.name)}
    if image and analysis:      # image/<library>/H<round>/…_set<K>/ (Sam)
        libs = [d.name for d in _dirs(image) if any(ROUND_DIR.match(r.name) for r in _dirs(d))]
    elif flat:                  # <round>_<library>_set<K>/ at the top, the rest beside them (Mahsa)
        analysis, image = root, None
        libs = sorted({m["lib"] for m in flat.values()})
    else:
        raise NotFields(f"{root} has neither image/ + analysis/ folders nor H<round>_<library>_set<K>/ folders:"
                        " not a field-by-field raw run")
    if not libs:
        raise NotFields(f"{image} holds no library with round folders (H1/, hyb1/, round_1/ …)")
    if library is not None and library not in libs:
        raise NotFields(f"no library {library!r} in {image or root} (it has {', '.join(libs)})")
    lib = library or libs[0]

    # positions: per set, the earliest round that holds its xml files
    xml_dirs: dict[str, str] = {}
    positions: dict[str, int] = {}
    if image is not None:
        rounds = sorted((d for d in _dirs(image / lib) if ROUND_DIR.match(d.name)),
                        key=lambda d: int(ROUND_DIR.match(d.name)["round"]))
        candidates = [d for r in rounds for d in _dirs(r)]
    else:
        candidates = sorted((d for d, m in flat.items() if m["lib"] == lib), key=lambda d: int(flat[d]["round"]))
    for d in candidates:
        m = SET_DIR.search(d.name)
        if m and "mosaic" not in d.name.lower():
            sid = str(int(m["set"]))
            if sid not in xml_dirs:
                n = sum(1 for p in os.listdir(d) if is_xml(p) and (k := field_key(p)) and k[0] == sid)
                if n:
                    xml_dirs[sid], positions[sid] = str(d), n

    # decoded fields and masks: folders up to three levels into analysis/, counted per set by
    # the field keys of what they hold (a folder of tens of thousands of results is not walked into)
    cands: dict[str, dict[str, int]] = {}
    mask_cands: dict[str, dict[str, int]] = {}
    stack = [(analysis, 0)]
    t0 = last = time.time()
    seen = 0
    if log:
        log(f"{len(xml_dirs)} sets imaged ({sum(positions.values()):,} fields; {time.time() - t0:.0f} s); now the"
            f" folders of {analysis.name}/ for decoded fields and masks")
    while stack:
        d, depth = stack.pop()
        if depth > 3 or d.name.lower() in ("env", "notebooks", "scripts", "__pycache__") or d.suffix == ".zarr" \
                or (d != analysis and (ROUND_LIB_SET.match(d.name) or SET_DIR.search(d.name) and image is None
                                       and any(is_xml(p) for p in os.listdir(d)[:50]))):
            continue          # raw image folders: thousands of stacks, nothing decoded
        t1 = time.time()
        names = os.listdir(d)
        seen += 1
        now = time.time()
        if log and (now - t1 > 20 or now - last > 60):     # a share answers a large folder slowly: say so
            last = now
            log(f"listing: {seen} folders of {analysis.name}/ so far, {len(stack)} waiting; {d.relative_to(analysis.parent)}"
                f" ({len(names):,} entries, {now - t1:.0f} s); {(now - t0) / 60:.0f} min in")
        dec, msk = {}, {}
        for p in names:
            k = field_key(p)
            if not k or k[0] not in xml_dirs:
                continue
            if is_decoded(p, d.name):
                dec[k[0]] = dec.get(k[0], 0) + 1
            elif is_mask(p, d.name):
                msk[k[0]] = msk.get(k[0], 0) + 1
        rel = str(d.relative_to(analysis))
        for sid, n in dec.items():
            cands.setdefault(sid, {})[rel] = n
        for sid, n in msk.items():
            mask_cands.setdefault(sid, {})[rel] = n
        if not dec and not msk and len(names) < 2000:
            stack += [(d / p, depth + 1) for p in names if (d / p).is_dir()]

    # what each candidate folder holds, from one file's members: a name is only a hint
    for sid, by in cands.items():
        for rel in list(by):
            f = _first(analysis / rel, lambda p, r=rel: is_decoded(p, Path(r).name), sid)
            if f is None or not holds(f, DECODED_MEMBERS):
                del by[rel]
    for sid, by in mask_cands.items():
        for rel in list(by):
            f = _first(analysis / rel, lambda p, r=rel: is_mask(p, Path(r).name), sid)
            if f is None or not holds(f, MASK_MEMBERS):
                del by[rel]
    return {"version": INVENTORY_VERSION, "root": str(root), "analysis": str(analysis), "libs": libs,
            "library": lib, "xml_dirs": xml_dirs, "positions": positions, "decoded": cands, "masks": mask_cands}


def decide(inv: dict, library: str | None = None, decoded: dict[str, str] | None = None,
           masks: str | None = None, pointed: Path | None = None) -> FieldsRun:
    """The run's sets with, per set, the decode and masks used. A choice the folders do not
    settle (two decodes of a set, two libraries, two mask folders) is a question with a
    suggestion, unless answered (decoded: set → folder; masks: a folder, or "none"; relative
    to analysis/ or absolute). `pointed`: the folder inside the run the person named — its
    decodes are the ones suggested."""
    analysis = Path(inv["analysis"])
    questions = []
    if library is None and len(inv["libs"]) > 1:
        questions.append(question("library", f"Which library: {', '.join(inv['libs'])}?", inv["libs"], inv["library"]))

    def under(name: str) -> Path:
        return Path(name) if Path(name).is_absolute() else analysis / name

    hint = None
    if pointed is not None:
        try:
            hint = str(Path(pointed).resolve().relative_to(analysis.resolve()))
        except ValueError:
            hint = None
    lib = library or inv["library"]
    others = [l for l in inv["libs"] if l.lower() != lib.lower()]

    def of_library(dirs: dict[str, int]) -> dict[str, int]:
        """Decodes of this library only: a folder naming another library and not this one is
        that library's (Sam's PVT3_7 holds BRBB and Thalamost decodes of the same sets — two
        gene panels; offering both mixed them in one store)."""
        def other(k: str) -> bool:
            low = k.lower()
            return lib.lower() not in low and any(o.lower() in low for o in others)
        return {k: n for k, n in dirs.items() if not other(k)}

    sets = []
    mask_q: dict[str, tuple] = {}       # one question per choice of mask folders, naming its sets
    for sid in sorted(inv["xml_dirs"], key=int):
        fs = FieldSet(sid, Path(inv["xml_dirs"][sid]), of_library(inv["decoded"].get(sid, {})),
                      inv["masks"].get(sid, {}), positions=inv["positions"].get(sid, 0))
        if decoded and sid in decoded:
            fs.decode_dir = under(decoded[sid])
        elif fs.decode_dirs:
            full = max(fs.decode_dirs.values())
            # a few fields decoded again elsewhere are fragments (tests, reruns of one field);
            # a second decode of most of the set is a choice: an old run kept, or a redo
            alts = {k: n for k, n in fs.decode_dirs.items() if n > 1 and n >= 0.5 * full} or dict(fs.decode_dirs)
            pick = _suggest(alts, hint)
            if len(alts) > 1:
                questions.append(question(
                    f"decoded:{sid}", f"Set {sid} was decoded more than once — "
                    + "; ".join(f"{k} ({n} of {fs.positions} fields)" for k, n in sorted(alts.items()))
                    + f": which is final? (suggested: {pick})", alts, pick))
            fs.decode_dir = analysis / pick
        if masks:
            fs.mask_dir = None if masks.lower() == "none" else (
                under(masks) if fs.mask_dirs.get(masks) or Path(masks).is_absolute() else None)
        elif fs.mask_dirs:
            full = max(fs.mask_dirs.values())
            alts = {k: n for k, n in fs.mask_dirs.items() if n >= 0.9 * full}
            pick = _suggest(alts, hint, masks=True)
            if len(alts) > 1:
                mask_q.setdefault(json.dumps([sorted(alts), pick]), (alts, pick, []))[2].append(sid)
            fs.mask_dir = analysis / pick
        if fs.decode_dir is not None:
            sets.append(fs)
    if not sets:
        raise NotFields(f"{analysis} holds no decoded field files (…decod…<set>_<field>.npz) for {inv['library']}")
    for alts, pick, sids in mask_q.values():
        questions.append(question("masks", f"Masks for set{'s' if len(sids) > 1 else ''} {', '.join(sids)} are in"
                                  f" {', '.join(sorted(alts))}: which? (suggested: {pick})", alts, pick))
    return FieldsRun(Path(inv["root"]), inv["library"], sets, questions)


def detect(root: Path, library: str | None = None, decoded: dict[str, str] | None = None,
           masks: str | None = None, pointed: Path | None = None) -> FieldsRun:
    return decide(walk(root, library), library, decoded, masks, pointed)


INVENTORY_VERSION = 2


def _shared(root: Path) -> Path | None:
    """One listing per run for every check and conversion on this computer
    (MERFISHEYES_RUN_CACHE, set by the extension): checking from the decode folder and
    converting from the run do not walk a network share twice."""
    base = os.environ.get("MERFISHEYES_RUN_CACHE")
    if not base:
        return None
    import hashlib

    return Path(base) / f"{hashlib.sha256(str(root).encode()).hexdigest()[:12]}.json"


def walk_cached(root: Path, work: Path, library: str | None = None, fresh: bool = False, log=None) -> dict:
    """walk(), remembered for this run and library — in WORK/inventory.json and the shared
    cache — so a check, the answers and a resumed or extended build decide without walking
    the share again. `fresh`: walk again (sets decoded since). The listing says when it was made."""
    cache = Path(work) / "inventory.json"
    root = Path(root).resolve()
    shared = _shared(root)
    for c_file in ([] if fresh else [cache, shared]):
        if c_file is None or not c_file.exists():
            continue
        c = json.loads(c_file.read_text())
        if c.get("version") == INVENTORY_VERSION and c["root"] == str(root) and library in (None, c["library"]):
            if c_file != cache:
                cache.parent.mkdir(parents=True, exist_ok=True)
                cache.write_text(json.dumps(c, indent=1))
            return c
        if "version" not in c and c.get("key", {}).get("root") == str(root) and library in (None, c["library"]):
            # the first layout of this file (one set list, the choices made): its walk kept
            inv = {"version": INVENTORY_VERSION, "root": c["root"], "libs": [c["library"]], "library": c["library"],
                   "xml_dirs": {s["id"]: s["xml_dir"] for s in c["sets"]},
                   "decoded": {s["id"]: s["decode_dirs"] for s in c["sets"]},
                   "masks": {s["id"]: s["mask_dirs"] for s in c["sets"]},
                   "walked_at": time.strftime("%Y-%m-%d %H:%M", time.localtime(c_file.stat().st_mtime))}
            top = _dirs(root)
            inv["analysis"] = str(next((d for d in top if d.name.lower() in ANALYSIS_DIRS), root))
            inv["positions"] = {sid: sum(1 for p in os.listdir(d) if is_xml(p) and (k := field_key(p)) and k[0] == sid)
                                for sid, d in inv["xml_dirs"].items()}
            _keep(inv, cache, shared)
            return inv
    if log:
        log(f"listing {root} for the first time on this computer: on a network share this can take 10–40 minutes"
            " (Sam's PVT3_7 on /audit: 35 min) — it is remembered, so later checks and conversions of this run skip it")
    inv = walk(root, library, log=log)
    inv["walked_at"] = time.strftime("%Y-%m-%d %H:%M")
    _keep(inv, cache, shared)
    return inv


def _keep(inv: dict, *files) -> None:
    for f in files:
        if f is not None:
            f.parent.mkdir(parents=True, exist_ok=True)
            tmp = f.with_suffix(".tmp")
            tmp.write_text(json.dumps(inv, indent=1))
            tmp.replace(f)


def detect_cached(root: Path, work: Path, library=None, decoded=None, masks=None, pointed=None, log=None) -> FieldsRun:
    return decide(walk_cached(root, work, library, log=log), library, decoded, masks, pointed)


# ── one field's xml and molecules ───────────────────────────────────────

def read_xml(path: Path) -> dict:
    t = path.read_text(encoding="latin-1")
    stage = np.array(re.search(r"<stage_position[^>]*>([^<]*)<", t).group(1).split(","), float)
    z = re.search(r"<z_offsets[^>]*>([^<]*)<", t)
    zs = [float(v) for v in z.group(1).split(":")] if z else []
    objectives = {float(m.group(2)) for m in re.finditer(r"<obj\d+[^>]*>([^,<]*),([0-9.]+),", t)}
    px = int(re.search(r"<x_pixels[^>]*>(\d+)<", t).group(1))
    frames = re.search(r"<number_frames[^>]*>(\d+)<", t)
    cam = t.split("<camera1", 1)[1].split("</camera1>", 1)[0] if "<camera1" in t else t
    flag = lambda k: (m := re.search(rf"<{k}[^>]*>([^<]*)<", cam)) is not None and m.group(1).strip().lower() == "true"
    colours = int(zs[3]) if len(zs) >= 4 else None
    return {"stage": stage, "z_step": abs(zs[2]) if len(zs) >= 3 else None, "colours": colours,
            "planes": int(frames.group(1)) // colours if frames and colours else None,
            "um_per_px": sorted(objectives), "pixels": px,
            "flips": {"horizontal": flag("flip_horizontal"), "vertical": flag("flip_vertical"), "transpose": flag("transpose")}}


def predicted(info: dict) -> str | None:
    """The orientation the camera's flags predict (storm-control scopes): a swap, then the flips
    the flags turn on. Found from the overlaps on two scopes — Sam's (flip_horizontal) swap+flipY,
    Mahsa's (flip_vertical) swap+flipX — both of which undo to a plain swap. transpose has not
    been seen: None (every orientation is tried)."""
    f = info.get("flips") or {}
    if f.get("transpose"):
        return None
    return {(False, False): "swap", (True, False): "swap+flipY", (False, True): "swap+flipX",
            (True, True): "swap+rot180"}[(bool(f.get("horizontal")), bool(f.get("vertical")))]


def molecules(path: Path, cut: float, z_step: float, px: float):
    """A field's decoded candidates → molecules: score ≥ cut, same-gene repeats within
    MERGE_UM merged (the best kept). Returns X (z plane, x px, y px), gene index, score."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree

    with np.load(path, allow_pickle=False) as d:
        s = d["scoreA"]
        k = s >= cut
        x, s, c = d["X3d"][k].astype(np.float32), s[k].astype(np.float32), d["icodesN"][k].astype(np.int32)
    if not len(x):
        return x, c, s, 0
    u = np.c_[x[:, 0] * z_step, x[:, 1:3] * px]
    p = cKDTree(u).query_pairs(MERGE_UM, output_type="ndarray")
    p = p[c[p[:, 0]] == c[p[:, 1]]]
    n, lab = connected_components(coo_matrix((np.ones(len(p), np.int8), (p[:, 0], p[:, 1])),
                                             shape=(len(u), len(u))), directed=False)
    order = np.argsort(-s, kind="stable")
    _, first = np.unique(lab[order], return_index=True)
    keep = np.sort(order[first])
    return x[keep], c[keep], s[keep], int(k.sum())


# ── the eight orientations of a field's content ─────────────────────────

ORIENT = ["id", "flipX", "flipY", "rot180", "swap", "swap+flipX", "swap+flipY", "swap+rot180"]


def orient_points(p: np.ndarray, name: str, w: float) -> np.ndarray:
    """(x, y) px within a field of w px, turned: a swap first, then the flips."""
    q = p[:, ::-1].copy() if name.startswith("swap") else p.copy()
    rest = name.removeprefix("swap").lstrip("+") or "id"
    if rest in ("flipX", "rot180"):
        q[:, 0] = w - 1 - q[:, 0]
    if rest in ("flipY", "rot180"):
        q[:, 1] = w - 1 - q[:, 1]
    return q


def orient_mask(a: np.ndarray, name: str) -> np.ndarray:
    """A (z, x, y) mask turned the same way."""
    b = a.transpose(0, 2, 1) if name.startswith("swap") else a
    rest = name.removeprefix("swap").lstrip("+") or "id"
    if rest in ("flipX", "rot180"):
        b = b[:, ::-1, :]
    if rest in ("flipY", "rot180"):
        b = b[:, :, ::-1]
    return np.ascontiguousarray(b)


# ── fitting a set's frame from its overlaps ─────────────────────────────

def _peak(p0, g0, p1, g1):
    """The displacement peak between two fields' same-gene molecules (µm, sub-bin) and its
    sharpness: the peak over the tallest bin more than 2 µm from it (chance coincidences make
    peaks of their own — a ratio over the median bin, mostly empty, calls them sharp)."""
    if not len(p0) or not len(p1):
        return 0.0, None
    lo, hi = p1.min(0) - SEARCH_UM, p1.max(0) + SEARCH_UM
    near = (p0 > lo).all(1) & (p0 < hi).all(1)
    p0, g0 = p0[near], g0[near]
    dv = []
    for gene in np.intersect1d(np.unique(g0), np.unique(g1)):
        a, b = p0[g0 == gene], p1[g1 == gene]
        if len(a) * len(b) > 4_000_000:
            continue
        d = (b[None] - a[:, None]).reshape(-1, 2)
        dv.append(d[(np.abs(d) < SEARCH_UM).all(1)])
    if not dv:
        return 0.0, None
    dv = np.concatenate(dv)
    h, ex, ey = np.histogram2d(dv[:, 0], dv[:, 1], bins=100, range=[[-SEARCH_UM, SEARCH_UM]] * 2)
    i, j = np.unravel_index(h.argmax(), h.shape)
    centre = np.array([ex[i] + ex[i + 1], ey[j] + ey[j + 1]]) / 2
    bx, by = np.meshgrid((ex[:-1] + ex[1:]) / 2, (ey[:-1] + ey[1:]) / 2, indexing="ij")
    elsewhere = h[np.hypot(bx - centre[0], by - centre[1]) > 2.0]
    close = dv[np.hypot(*(dv - centre).T) < 1.0]
    return float(h.max() / max(elsewhere.max() if elsewhere.size else 0, 1.0)), close.mean(0) if len(close) else centre


def fit_frame(fs: FieldSet, xml: dict[str, dict], cut: float, log=print, known: tuple | None = None,
              trusted: bool = False, n_pairs: int = PAIRS) -> dict:
    """Orientation, pixel size and the camera's rotation and scale for one set, from the
    overlaps of up to n_pairs neighbouring fields chosen where the tissue is (largest decoded
    files). `known` (pixel size, orientation), from another set of the run on the same scope,
    is only confirmed — every orientation is tried only when it does not line up.

    Not settled on PAIRS pairs, twice as many are tried. Still not settled, a `trusted` known
    orientation (other sets of this run lined it up) is taken when it leads clearly — at least
    half the pairs, and twice as many as the next — and the frame says so (`settled_by_run`):
    Sam's sets 10 and 19 lined up 62 % of pairs with the run's orientation and 31 % with the
    next; the other pairs, 60–235 k molecules a field, had no peak standing out of the chance
    matches. Anything less raises NotFields (the set is left out)."""
    cut = max(cut, PLACE_CUT)
    fovs = fs.fields()
    stage = np.array([xml[f]["stage"] for f in fovs])
    step = np.median(np.abs(np.diff(np.unique(np.round(stage[:, 0], 0))))) or 1.0
    size = {f: fs.decoded(f).stat().st_size for f in fovs}
    idx = {f: i for i, f in enumerate(fovs)}
    pairs = []
    for f in sorted(fovs, key=lambda f: -size[f]):
        for g in fovs:
            d = stage[idx[g]] - stage[idx[f]]
            if g != f and abs(np.abs(d).max() - step) < 0.2 * step and np.abs(d).min() < 0.2 * step:
                if (g, f) not in pairs and (f, g) not in pairs:
                    pairs.append((f, g))
        if len(pairs) >= n_pairs:
            break
    pairs = pairs[:n_pairs]
    info = xml[fovs[0]]
    w = info["pixels"]
    # pixel sizes the xml lists that tile: neighbours overlapping by 2–40 % of a field (a
    # listed objective that would overlap more is not the one used: PVT3_7 lists 40× at 0.16
    # µm/px though its fields are 0.108 µm/px); none: a 7 % overlap, the camera fit corrects it
    cands = [u for u in info["um_per_px"] if step * 1.02 <= u * w <= step / 0.6] or [step / w * 1.07]
    mol = {}
    for f in sorted({f for p in pairs for f in p}):
        x, c, _, _ = molecules(fs.decoded(f), cut, info["z_step"] or 1.0,
                               min(cands))
        mol[f] = (x[:, 1:3], c)
    if not pairs or not any(len(m[0]) for m in mol.values()):
        raise LeftOut(f"set {fs.id}: {'no two fields neighbour each other' if not pairs else f'no molecule scores ≥ {cut} in the fields placed by'}: nothing to place its fields by")

    def score(px, o):
        res = []
        for a, b in pairs:
            pa = orient_points(mol[a][0], o, w) * px - stage[idx[a]]
            pb = orient_points(mol[b][0], o, w) * px - stage[idx[b]]
            res.append(_peak(pa, mol[a][1], pb, mol[b][1]))
        return res

    if known:
        res = score(*known)
        lined = np.mean([r[0] >= SHARP for r in res])
        if lined >= 0.75:
            log(f"set {fs.id}: {len(pairs)} neighbour pairs; {known[1]} at {known[0]} µm/px (the run's, or the camera flags') lines up"
                f" {lined:.0%} of them")
            return _camera(fs, known, res, pairs, stage, idx, info, w, lined, None, log)
        log(f"set {fs.id}: the run's orientation lines up only {lined:.0%} of its pairs: trying them all")
    scores = {(px, o): score(px, o) for px in cands for o in ORIENT}
    # the right orientation lines up EVERY pair; a wrong one can still line up the pairs along
    # one axis ("swap" against "swap+flipY"), so pairs that line up count first, sharpness after
    agree = {k: np.mean([r[0] >= SHARP for r in v]) for k, v in scores.items()}
    rank = sorted(scores, key=lambda k: (-agree[k], -np.median([r[0] for r in scores[k]])))
    best, second = rank[0], rank[1]
    sharp = np.median([r[0] for r in scores[best]])
    px, o = best
    log(f"set {fs.id}: {len(pairs)} neighbour pairs; orientation {o} at {px} µm/px lines up {agree[best]:.0%}"
        f" of them (peaks {sharp:.0f}× the background); next, {second[1]} at {second[0]}: {agree[second]:.0%}")
    if agree[best] < 0.75 or agree[second] > 0.8 * agree[best]:
        if n_pairs == PAIRS and len(pairs) == PAIRS:
            log(f"set {fs.id}: not settled on {PAIRS} pairs: trying {2 * PAIRS}")
            return fit_frame(fs, xml, cut, log, known=known, trusted=trusted, n_pairs=2 * PAIRS)
        if trusted and known and tuple(best) == tuple(known) and agree[best] >= 0.5 \
                and agree[second] <= 0.5 * agree[best]:
            log(f"set {fs.id}: placed with the run's orientation {o}, which other sets lined up: here it lines up"
                f" {agree[best]:.0%} of {len(pairs)} pairs, the next ({second[1]}) {agree[second]:.0%} — check its seams")
            frame = _camera(fs, best, scores[best], pairs, stage, idx, info, w, agree[best],
                            [second[1], second[0], float(agree[second])], log)
            return {**frame, "settled_by_run": True}
        raise NotFields(f"set {fs.id}: the overlaps do not settle the fields' orientation ({o} lines up"
                        f" {agree[best]:.0%} of neighbour pairs, {second[1]} {agree[second]:.0%}) — is the tissue sparse"
                        " here, or are the stage positions wrong?")
    return _camera(fs, best, scores[best], pairs, stage, idx, info, w, agree[best],
                   [second[1], second[0], float(agree[second])], log)


def _camera(fs, best, res, pairs, stage, idx, info, w, lined, next_best, log) -> dict:
    """The camera's rotation and scale from the lined-up pairs' peaks: shift = M Δstage,
    M = C⁻¹ − I."""
    px, o = best
    sharp = float(np.median([r[0] for r in res]))
    good = [(stage[idx[b]] - stage[idx[a]], r[1]) for (a, b), r in zip(pairs, res) if r[0] >= SHARP]
    D = np.array([g[0] for g in good])
    S = np.array([g[1] for g in good])
    M = np.linalg.lstsq(D, S, rcond=None)[0].T
    C = np.linalg.inv(np.eye(2) + M)
    scale = float(np.sqrt(abs(np.linalg.det(C))))
    angle = float(np.arctan2(C[1, 0] - C[0, 1], C[0, 0] + C[1, 1]))
    resid = S - D @ M.T
    log(f"set {fs.id}: camera turned {np.degrees(angle):.3f}°, scale {scale:.4f}"
        f" ({px * scale:.5f} µm/px); stage error left after the fit {np.median(np.hypot(*resid.T)):.2f} µm"
        f" (median), {np.hypot(*resid.T).max():.2f} µm at most")
    return {"orientation": o, "um_per_px": px, "scale": scale, "angle_rad": angle, "pixels": w,
            "pairs_lined_up": float(lined),
            "z_step": info["z_step"], "planes": info["planes"], "pairs": len(pairs), "trusted_pairs": len(good), "peak": sharp,
            "next_best": next_best,
            "stage_error_um": [round(float(np.median(np.hypot(*resid.T))), 2), round(float(np.hypot(*resid.T).max()), 2)]}


def from_flags(xml: dict, fovs: list[str]) -> tuple | None:
    """The camera flags' guess of (µm per pixel, orientation), for the overlaps to confirm:
    the pixel size the stage step allows among the objectives listed (fields overlap by up to
    40 %) — when several do, the one overlapping least (PVT3_7 lists 0.108 and 0.16 µm/px, and
    its fields are 0.108): a guess the overlaps confirm, or every pair is tried."""
    o = predicted(xml[fovs[0]])
    if not o:
        return None
    step = np.median(np.abs(np.diff(np.unique(np.round(np.array([xml[f]["stage"][0] for f in fovs]), 0))))) or 1.0
    fits = [u for u in xml[fovs[0]]["um_per_px"] if step * 1.02 <= u * frame_w(xml, fovs) <= step / 0.6]
    return (min(fits), o) if fits else None


def frame_w(xml: dict, fovs: list[str]) -> int:
    return xml[fovs[0]]["pixels"]


def place(frame: dict, stage: np.ndarray) -> tuple[np.ndarray, float]:
    """Each field's corner in the set's frame (px of the fitted size) and that size: the frame
    is the stage's turned by the camera's angle, so the fields stay axis-aligned (the
    baseline's corner rule holds) and µm stay true."""
    a = -frame["angle_rad"]
    r = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    px = frame["um_per_px"] * frame["scale"]
    corner = (-stage) @ r.T / px
    return corner - corner.min(0), px


# ── one field, end to end ───────────────────────────────────────────────

def _cell_proximity(segm: np.ndarray, voxel_um: np.ndarray, plane_um: np.ndarray):
    """The masks' surface voxels in µm (z from each mask plane's own depth) and their labels."""
    from scipy.spatial import cKDTree

    pad = np.pad(segm > 0, 1, constant_values=False)
    inner = (pad[2:, 1:-1, 1:-1] & pad[:-2, 1:-1, 1:-1] & pad[1:-1, 2:, 1:-1] & pad[1:-1, :-2, 1:-1]
             & pad[1:-1, 1:-1, 2:] & pad[1:-1, 1:-1, :-2])
    surface = np.argwhere((segm > 0) & ~inner)
    if not len(surface):
        return None, None
    um = np.c_[plane_um[surface[:, 0]], surface[:, 1] * voxel_um[1], surface[:, 2] * voxel_um[2]]
    return cKDTree(um), segm[tuple(surface.T)]


def do_field(task: dict) -> dict:
    """Molecules of one field (in the set's frame, kept where this field's centre is nearest),
    its cells and counts from its mask (mats + the mask turned to the frame)."""
    from scipy import ndimage
    from scipy.spatial import cKDTree

    fs_id, fov, fr = task["set"], task["fov"], task["frame"]
    w, o, px = fr["pixels"], fr["orientation"], task["px"]
    x, c, s, n_cand = molecules(Path(task["decoded"]), task["cut"], fr["z_step"], px)
    xy = orient_points(x[:, 1:3], o, w) + task["corner"]
    own = cKDTree(task["centres"]).query(xy, p=np.inf)[1] == task["index"]
    np.save(task["out_spots"], np.c_[x[own, 0], xy[own], s[own], np.full(own.sum(), task["index"], np.float32)]
            .astype(np.float32))
    np.save(task["out_codes"], c[own].astype(np.uint16))
    rep = {"fov": fov, "candidates": n_cand, "molecules": len(x), "kept": int(own.sum()), "cells": 0}
    if task.get("mask"):
        with np.load(task["mask"], allow_pickle=False) as z:
            segm, shape = z["segm"], np.asarray(z["shape"], float)
            zplanes = np.asarray(z["zplanes"], float) if "zplanes" in z.files else None
        resc = shape / np.array(segm.shape)
        turned = orient_mask(segm, o)
        np.savez_compressed(task["out_mask"], segm=turned, shape=shape.astype(np.int64))
        voxel_um = np.array([resc[0] * fr["z_step"], resc[1] * px, resc[2] * px])
        # counts: every molecule of this field (before the overlap rule — the baseline's mats
        # are not de-duplicated), in the field's own orientation, as the mask was saved
        if zplanes is not None and len(zplanes) == segm.shape[0]:
            # the mask's planes are listed (Mahsa: 11 of 50): a molecule's plane → the nearest listed one
            zi = np.abs(x[:, 0][:, None] - zplanes[None, :]).argmin(1)
            resc[0] = float(np.median(np.diff(zplanes))) if len(zplanes) > 1 else resc[0]
        else:
            zi = np.round(x[:, 0] / resc[0]).astype(int)
        v = np.c_[zi, np.round(x[:, 1] / resc[1]), np.round(x[:, 2] / resc[2])].astype(int)
        v = np.clip(v, 0, np.array(segm.shape) - 1)
        lab = segm[tuple(v.T)].astype(np.int64)
        planes = zplanes if zplanes is not None and len(zplanes) == segm.shape[0] else np.arange(segm.shape[0]) * resc[0]
        plane_um = planes * fr["z_step"]
        tree, surf_lab = _cell_proximity(segm, voxel_um, plane_um)
        miss = np.flatnonzero(lab == 0)
        if tree is not None and len(miss):
            um = np.c_[x[miss, 0] * fr["z_step"], x[miss, 1] * px, x[miss, 2] * px]
            d, i = tree.query(um, distance_upper_bound=ASSIGN_UM, workers=1)
            hit = np.isfinite(d)
            lab[miss[hit]] = surf_lab[i[hit]]
        labels = np.unique(segm)
        labels = labels[labels > 0]
        if len(labels):
            rows = {l: k for k, l in enumerate(labels)}
            counts = np.zeros((len(labels), task["panel"]), np.uint32)
            inside = lab > 0
            # (an empty field — no molecule in any cell — gives empty indices, which must still be integers)
            np.add.at(counts, (np.array([rows[l] for l in lab[inside]], dtype=np.int64), c[inside]), 1)
            com = np.array(ndimage.center_of_mass(np.ones_like(segm), segm, labels))   # voxel z, x, y
            local = np.c_[com[:, 1] * resc[1], com[:, 2] * resc[2]]
            xy_c = (orient_points(local, o, w) + task["corner"]) * px
            xum = np.c_[np.interp(com[:, 0], np.arange(len(plane_um)), plane_um), xy_c]
            np.savez(task["out_mat"], Mcells=np.array([f"{task['name']}--{l}" for l in labels]),
                     Mgenes=np.array(task["genes"]), Mcounts=counts, Xum=xum.astype(np.float64))
            rep.update(cells=len(labels), in_cells=float(inside.mean()) if len(lab) else 0.0)
    return rep


def safe_field(task: dict) -> dict:
    """do_field, a field that fails being skipped rather than the set: a mask that cannot be read
    leaves the field's molecules without cells; anything else leaves the field out (reported).
    A full disk or no memory is raised: it is this computer's, not the field's."""
    try:
        return do_field(task)
    except Exception as e:  # noqa: BLE001
        if fatal(e):
            raise
        why = f"{type(e).__name__}: {e}"
    if task.get("mask"):
        try:
            return {**do_field({**task, "mask": None}), "mask_skipped": why}
        except Exception as e:  # noqa: BLE001
            if fatal(e):
                raise
            why = f"{type(e).__name__}: {e}"
    for k in ("out_spots", "out_codes", "out_mat"):
        Path(task[k]).unlink(missing_ok=True)
    return {"fov": task["fov"], "skipped": why, "candidates": 0, "molecules": 0, "kept": 0, "cells": 0}


def _write_member(z: zipfile.ZipFile, name: str, arrays, dtype, cols: int | None, n: int):
    """Stream arrays into one stored .npy member (no copy of the whole in memory)."""
    shape = (n, cols) if cols else (n,)
    with z.open(f"{name}.npy", "w", force_zip64=True) as fh:
        np.lib.format.write_array_header_2_0(fh, {"descr": np.lib.format.dtype_to_descr(np.dtype(dtype)),
                                                   "fortran_order": False, "shape": shape})
        for a in arrays:
            fh.write(np.ascontiguousarray(a, dtype=dtype).tobytes())


# ── how many molecules a cell holds: the cutoff the person chooses ──────

FRAGMENT_MODE = 10      # fragments hold a few molecules (Sam: ~3); a "low population" above this is cells


def knee(counts: np.ndarray) -> int | None:
    """The suggested cutoff: mask labels hold two populations, near-empty fragments and real
    cells (Sam PVT3_7 sets 1–2: modes at ~3 and ~190 molecules). Two Gaussians on log(n + 1):
    the cutoff is where a label becomes more likely a cell than a fragment (sets 1–2: 27 —
    40 % of labels, 1.4 % of molecules in cells). One population (no fragments; Jess's runs):
    None — nothing to suggest. (A valley in the histogram, or the rank curve's knee, missed:
    the empty labels' spike made both pick 1–2 molecules, or a point inside the cells.)"""
    from sklearn.mixture import GaussianMixture

    lg = np.log10(np.asarray(counts, float) + 1)[:, None]
    if len(lg) < 50:
        return None
    sub = lg[np.random.default_rng(0).choice(len(lg), min(len(lg), 200_000), replace=False)]
    one = GaussianMixture(1, random_state=0).fit(sub)
    two = GaussianMixture(2, random_state=0).fit(sub)
    m, sd = two.means_.ravel(), np.sqrt(two.covariances_.ravel())
    lo, hi = np.argsort(m)
    if not ((m[hi] - m[lo]) > 1.5 * (sd[lo] + sd[hi]) / 2 and two.bic(sub) < one.bic(sub) - 1000):
        return None
    if 10 ** m[lo] - 1 > FRAGMENT_MODE:
        # the low component is the cells' own left tail, not fragments (Mahsa's ABI run: one broad
        # population, the split fell at 70 and would cut real small cells): nothing to suggest
        return None
    grid = np.linspace(m[lo], m[hi], 2000)[:, None]
    return int(round(10 ** grid[np.argmax(two.predict_proba(grid)[:, hi] >= 0.5), 0] - 1))


def survey(fs: FieldSet, xml: dict, frame: dict, work: Path, cut: float, fields: int = 30, workers: int = 8,
           log=print) -> dict:
    """Molecules per cell on a sample of fields (where the tissue is: the largest decoded
    files), counted exactly as the build counts them: the distribution, the suggested cutoff
    and what each cutoff would leave out — to ask the person before converting."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fovs = fs.fields()
    if fs.mask_dir is None:
        return {"cells": 0, "note": "no masks: no cells to count"}
    stage = np.array([xml[f]["stage"] for f in fovs])
    corner, px = place(frame, stage)
    w = frame["pixels"]
    with np.load(fs.decoded(fovs[0]), allow_pickle=False) as d:
        genes = [str(g) for g in d["gns_names"]]
    blank = np.array([g.lower().startswith("blank") for g in genes])
    pick = sorted((f for f in fovs if fs.mask(f)), key=lambda f: -fs.decoded(f).stat().st_size)[:fields]
    tmp = work / ".survey" / f"set{fs.id}"
    tmp.mkdir(parents=True, exist_ok=True)
    idx = {f: i for i, f in enumerate(fovs)}
    tasks = [{"set": fs.id, "fov": f, "index": idx[f], "frame": frame, "px": px, "cut": cut, "name": fs.name(f),
              "decoded": str(fs.decoded(f)), "corner": corner[idx[f]], "centres": corner + (w - 1) / 2,
              "panel": len(genes), "genes": genes, "mask": str(fs.mask(f)),
              "out_spots": str(tmp / f"{f}.xf.npy"), "out_codes": str(tmp / f"{f}.code.npy"),
              "out_mask": str(tmp / f"{f}.mask.npz"), "out_mat": str(tmp / f"{f}.mat.npz")} for f in pick]
    with ProcessPoolExecutor(max(1, workers)) as pool:
        reps = list(pool.map(do_field, tasks))
    counts = np.concatenate([np.load(t["out_mat"])["Mcounts"][:, ~blank].sum(1) for t in tasks
                             if Path(t["out_mat"]).exists()]).astype(float)
    shutil.rmtree(tmp, ignore_errors=True)
    k = knee(counts)
    rows = []
    for c in sorted({5, 10, 20, 50} | ({k} if k else set())):
        under = counts < c
        rows.append({"cutoff": int(c), "cells_left_out": float(under.mean()),
                     "molecules_left_out": float(counts[under].sum() / max(counts.sum(), 1))})
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    ax[0].hist(np.log10(counts + 1), bins=80, color="#4a7fb5")
    if k:
        ax[0].axvline(np.log10(k + 1), color="r", ls="--", label=f"suggested cutoff: {k} molecules")
    ax[0].set_xlabel("molecules per cell, log10(n + 1)"); ax[0].set_ylabel("cells")
    if k:
        ax[0].legend()
    ax[0].set_title(f"set {fs.id}: {len(counts):,} cells in {len(tasks)} sampled fields")
    srt = np.sort(counts)[::-1]
    ax[1].loglog(np.arange(1, len(srt) + 1), srt + 1, color="#4a7fb5")
    if k:
        ax[1].axhline(k + 1, color="r", ls="--")
    ax[1].set_xlabel("cell rank"); ax[1].set_ylabel("molecules + 1"); ax[1].set_title("rank: where fragments start")
    fig.tight_layout()
    plot = work / f"cells_per_molecules_set{fs.id}.png"
    fig.savefig(plot, dpi=80)
    plt.close(fig)
    cand = sum(r["candidates"] for r in reps)
    out = {"cells": int(len(counts)), "fields": len(tasks), "median": float(np.median(counts)),
           "suggested_cutoff": k, "cutoffs": rows, "plot": str(plot),
           # what becomes of the candidates on these fields: the estimate of the whole run rests on them
           "candidates": int(cand), "merged": sum(r["molecules"] for r in reps) / max(cand, 1),
           "kept": sum(r["kept"] for r in reps) / max(cand, 1)}
    log(f"set {fs.id}: {len(counts):,} cells in {len(tasks)} fields; median {np.median(counts):.0f} molecules;"
        f" suggested cutoff {k if k else 'none (one population)'} (" + "; ".join(f"<{r['cutoff']}: {r['cells_left_out']:.0%} of cells,"
                                               f" {r['molecules_left_out']:.1%} of molecules" for r in rows) + ")")
    return out


# ── the check: what the run holds, what to ask, what converting it costs ─

SCORE_CUTS = (-1.5, -1.0, -0.75, -0.5, -0.25, 0.0)
BLANKS_OK = 0.05        # the loosest cutoff whose kept candidates are at most this share blanks is suggested
# Measured on Sam's PVT3_7 (docs/plans/RAW-MERFISH.md 4b), scaled by workers and molecules: the
# estimate before a long conversion, so the person hears the hours, the disk and the memory first.
RATES = {
    "build_s_per_mcand": 1.0,       # placing and counting, per million candidates over the cutoff, 8 workers (Sam sets 3–4: 0.9)
    "image_s_per_field": 0.28,      # an image from a field's raw stack, 8 workers
    "convert_s_per_mmol": 5.0,      # the store from the baseline (cells, outlines, molecules, images, clusters; Sam sets 1–4: 4.9)
    "work_bytes_per_mol": 60,       # the baseline written beside the store (spots, mats, masks, mosaics)
    "store_bytes_per_mol": 20,      # the store
    "ram_gb_base": 4.0,             # the conversion's memory: a floor plus a share per molecule
    "ram_bytes_per_mol": 40,         # Sam sets 1–4: 12.3 GB peak for 220.7 M molecules
}


def score_sample(fs: FieldSet, fields: int = 12, work: Path | None = None, cut: float | None = None) -> dict:
    """The decoder's scores on the set's largest fields (where the tissue is): how many
    candidates and how many blank codewords each cutoff keeps — the score question — and the
    candidates per byte of decoded file, to estimate the whole run from file sizes."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fovs = fs.fields()
    sizes = {f: fs.decoded(f).stat().st_size for f in fovs}
    pick = sorted(fovs, key=lambda f: -sizes[f])[:fields]
    scores, blanks = [], []
    for f in pick:
        with np.load(fs.decoded(f), allow_pickle=False) as d:
            names = np.array([str(g).lower().startswith("blank") for g in d["gns_names"]])
            sc = np.asarray(d["scoreA"], np.float32).ravel()
            codes = np.asarray(d["icodesN"]).ravel().astype(np.int64)
        scores.append(sc)
        blanks.append(names[np.clip(codes, 0, len(names) - 1)])
    sc, bl = np.concatenate(scores), np.concatenate(blanks)
    fin = np.isfinite(sc)
    sc, bl = sc[fin], bl[fin]
    rows = []
    for c in SCORE_CUTS:
        keep = sc >= c
        rows.append({"cutoff": c, "candidates_kept": float(keep.mean()),
                     "blank_share_of_kept": float(bl[keep].mean()) if keep.any() else 0.0})
    ok = [r for r in rows if r["blank_share_of_kept"] <= BLANKS_OK and r["candidates_kept"] > 0]
    suggest = ok[0]["cutoff"] if ok else rows[-1]["cutoff"]
    use = suggest if cut is None else cut
    out = {"set": fs.id, "fields": len(pick), "candidates": int(len(sc)), "blank_share": float(bl.mean()),
           "cutoffs": rows, "suggested": suggest, "cut": use, "over_cut": float((sc >= use).mean()),
           "blank_share_over_cut": float(bl[sc >= use].mean()) if (sc >= use).any() else 0.0,
           "candidates_per_byte": len(sc) / max(sum(sizes[f] for f in pick), 1)}
    if work is not None:
        fig, ax = plt.subplots(figsize=(7, 4))
        lo, hi = np.percentile(sc, [0.5, 99.5])
        bins = np.linspace(lo, hi, 120)
        ax.hist(sc[~bl], bins=bins, color="#4a7fb5", alpha=0.8, label="genes")
        ax.hist(sc[bl], bins=bins, color="#d0533f", alpha=0.8, label="blank codewords")
        ax.axvline(use, color="k", ls="--", label=f"{'suggested ' if cut is None else ''}cutoff {use}")
        ax.set_yscale("log"); ax.set_xlabel("scoreA"); ax.set_ylabel("candidates")
        ax.set_title(f"set {fs.id}: decoder scores, {len(pick)} fields"); ax.legend()
        fig.tight_layout()
        plot = Path(work) / f"scores_set{fs.id}.png"
        fig.savefig(plot, dpi=80)
        plt.close(fig)
        out["plot"] = str(plot)
    return out


def resources(where: Path) -> dict:
    """This computer, now: cores, load, memory and the free disk where the output goes."""
    where = Path(where)
    while not where.exists() and where != where.parent:
        where = where.parent
    total = avail = None
    try:
        meminfo = dict(l.split(":", 1) for l in Path("/proc/meminfo").read_text().splitlines())
        total = int(meminfo["MemTotal"].split()[0]) / 2**20
        avail = int(meminfo["MemAvailable"].split()[0]) / 2**20
    except (OSError, KeyError, ValueError):
        try:
            total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30
        except (ValueError, OSError, AttributeError):
            pass
    load = os.getloadavg()[0] if hasattr(os, "getloadavg") else 0.0
    cores = os.cpu_count() or 1
    return {"cores": cores, "load": round(load, 1), "memory_gb": round(total, 1) if total else None,
            "memory_free_gb": round(avail, 1) if avail else None,
            "disk_free_gb": round(shutil.disk_usage(where).free / 2**30, 1),
            "workers": max(1, min(MAX_WORKERS, int((cores - load) // 2)))}


def estimate(decoded_bytes: int, cand_per_byte: float, over_cut: float, kept: float, fields: int,
             workers: int, images: bool = True) -> dict:
    """Hours, disk and memory of converting, from the decoded files' sizes: candidates per
    byte and the share over the cutoff (score_sample), the share of those kept as molecules
    (repeats merged, overlaps resolved: survey) — all measured on this run's own fields."""
    over = decoded_bytes * cand_per_byte * over_cut
    mol = over * kept
    build = (RATES["build_s_per_mcand"] * over / 1e6 + (RATES["image_s_per_field"] * fields if images else 0)) \
        * 8 / max(1, workers)
    convert = RATES["convert_s_per_mmol"] * mol / 1e6
    return {"molecules": int(mol), "hours": round((build + convert) / 3600, 1),
            "work_gb": round(mol * RATES["work_bytes_per_mol"] / 2**30, 1),
            "store_gb": round(mol * RATES["store_bytes_per_mol"] / 2**30, 1),
            "memory_gb": round(RATES["ram_gb_base"] + mol * RATES["ram_bytes_per_mol"] / 2**30, 1),
            "workers": workers}


# ── images from the raw stacks ──────────────────────────────────────────

IMAGE_SHRINK = 5        # every 5th pixel's worth, as the lab's mosaics
IMAGE_PLANES = 5        # the middle planes, max-projected (the lab's "middle5")
DARK = 17               # a leading frame whose median (8-bit) is at most this is the camera starting


def _field_image(task: dict) -> dict:
    """One field's colours from its raw stack: the middle planes max-projected, squared back
    (the fast zarr keeps the square root), shrunk, turned as the molecules."""
    import zarr

    a = zarr.open(task["stack"], mode="r")
    if not hasattr(a, "shape"):            # a group: the older layout's array is <field>/data
        a = a["data"]
    lead = task.get("lead", 0)             # that layout's first frame is not part of the stack
    n = a.shape[0]
    drop = lead
    while drop < min(8, n) and float(np.median(a[drop][::16, ::16])) <= DARK:
        drop += 1
    ncol, planes = task["colours_in_stack"], (n - drop) // task["colours_in_stack"]
    mid = range(max(0, planes // 2 - IMAGE_PLANES // 2), min(planes, planes // 2 - IMAGE_PLANES // 2 + IMAGE_PLANES))
    k, w = IMAGE_SHRINK, a.shape[1] // IMAGE_SHRINK * IMAGE_SHRINK
    out = []
    for c in task["colours"]:
        c = c % ncol
        im = np.max([a[drop + z * ncol + c][:w, :w].astype(np.float32) ** 2 for z in mid], axis=0)
        im = im.reshape(w // k, k, w // k, k).mean(axis=(1, 3))
        out.append(orient_mask(im[None], task["orientation"])[0])
    return {"index": task["index"], "tiles": np.stack(out), "dropped": drop}


def raw_stack(fs: FieldSet, f: str) -> tuple[Path | None, int]:
    """The field's raw stack and its lead frames: <name>.zarr holding the array (fast zarr),
    else the older storm-control layout, <field number>/data, whose first frame is dropped (as
    the lab's read_im does)."""
    fast = fs.xml(f).with_suffix(".zarr")
    if (fast / ".zarray").exists() or (fast / "zarr.json").exists() and not (fast / ".zgroup").exists():
        return fast, 0
    old = fs.xml_dir / fs.name(f).rsplit("_", 1)[-1] / "data"
    if old.exists():
        return old, 1
    return None, 0


def raw_images(fs: FieldSet, xml: dict, frame: dict, corner: np.ndarray, px: float, centres: np.ndarray,
               work: Path, colours: list[int], workers: int, log=print) -> dict:
    """A set's image per colour, built from its fields' raw stacks and placed exactly as its
    molecules (same orientation and corners; overlaps to the nearest field centre), written as
    a mosaic already in the set's frame: WORK/<round>/mosaics/<round>_set<K>_frameall_col<c>.tiff
    with its placement in placement.json — the image step takes it as placed, no registration."""
    import tifffile
    from scipy.spatial import cKDTree

    t0 = time.time()
    fovs = fs.fields()
    m = ROUND_LIB_SET.match(fs.xml_dir.name)
    rnd = f"H{m['round']}" if m else fs.xml_dir.parent.name      # Mahsa: H1_MER_set1 → H1; Sam: …/H1/H1_BRBB_set1 → H1
    stacks = {f: raw_stack(fs, f) for f in fovs}
    missing = [f for f in fovs if stacks[f][0] is None]
    if len(missing) == len(fovs):
        log(f"set {fs.id}: no raw stacks beside its .xml files: no image")
        return {"stacks": 0, "missing": len(missing)}
    info = xml[fovs[0]]
    k = IMAGE_SHRINK
    um = px * k
    size = np.ceil((corner.max(0) + frame["pixels"]) / k).astype(int)
    canvas = np.zeros((len(colours), size[0], size[1]), np.float32)
    owner_tree = cKDTree(centres / k)
    tasks = [{"index": i, "stack": str(stacks[f][0]), "lead": stacks[f][1], "colours": colours,
              "colours_in_stack": info["colours"] or 1,
              "orientation": frame["orientation"]} for i, f in enumerate(fovs) if f not in missing]
    dropped = []
    task_lead = {t["index"]: t["lead"] for t in tasks}
    with ProcessPoolExecutor(max(1, workers)) as pool:
        for r in pool.map(_field_image, tasks, chunksize=2):
            i, tiles = r["index"], r["tiles"]
            dropped.append(r["dropped"] - task_lead[i])
            x0, y0 = np.round(corner[i] / k).astype(int)
            h, w = tiles.shape[1:]
            gx, gy = np.meshgrid(np.arange(x0, x0 + h) + 0.5, np.arange(y0, y0 + w) + 0.5, indexing="ij")
            mine = owner_tree.query(np.c_[gx.ravel(), gy.ravel()], p=np.inf)[1].reshape(h, w) == i
            region = canvas[:, x0:x0 + h, y0:y0 + w]
            region[:, mine[:region.shape[1], :region.shape[2]]] = tiles[:, :region.shape[1], :region.shape[2]][:, mine[:region.shape[1], :region.shape[2]]]
    folder = work / rnd / "mosaics"
    folder.mkdir(parents=True, exist_ok=True)
    names = {}
    for c, im in zip(colours, canvas):
        col = (c % (info["colours"] or 1))
        tifffile.imwrite(folder / f"{rnd}_set{fs.id}_frameall_col{col}.tiff", im)
        names[f"col{col}"] = "DAPI" if col == (info["colours"] or 1) - 1 else f"colour {col}"
    place = folder / "placement.json"
    placed = json.loads(place.read_text()) if place.exists() else {}
    placed[fs.id] = {"um_per_px": um, "labels": names}
    place.write_text(json.dumps(placed, indent=1) + "\n")
    log(f"set {fs.id}: images from {len(tasks)} raw stacks ({rnd}, colours {', '.join(names.values())},"
        f" {um:.3f} µm/px{f', {len(missing)} fields without a stack' if missing else ''};"
        f" {sum(1 for d in dropped if d)} began with dark camera frames, skipped); {time.time() - t0:.0f} s")
    return {"round": rnd, "um_per_px": um, "stacks": len(tasks), "missing": len(missing)}


def _stamp(path: Path) -> list | None:
    try:
        st = path.stat()
        return [st.st_size, round(st.st_mtime)]
    except OSError:
        return None


def build(run: FieldsRun, work: Path, *, sets: list[str] | None = None, cut: float = -0.5,
          workers: int = 8, colours: list[int] | None = None, strict: bool = False, log=print) -> dict:
    """The baseline shape of the chosen sets in WORK (resumable: a set already written is
    kept). `colours`: which colours of the raw stacks become images ([-1]: the last, DAPI on
    the storm-control scopes; None: no images).

    Never stops to ask: a field whose decoded file cannot be read is skipped (a hole one field
    wide), a set that cannot be placed or holds no molecules is left out, and the report says
    which and why (`left_out`, each set's `fields_skipped`). Building again into the same WORK
    tries the left-out sets again and rebuilds a set whose skipped fields' files have changed
    (re-decoded); the rest are kept. `strict`: stop at the first such problem instead."""
    work = Path(work)
    for d in ("final_spots", "final_mats", "Segmentation2d", ".fields"):
        (work / d).mkdir(parents=True, exist_ok=True)
    report_file = work / "fields_report.json"
    report = json.loads(report_file.read_text()) if report_file.exists() else {"run": str(run.root),
                                                                               "library": run.library, "sets": {}}
    report.setdefault("left_out", {})
    chosen = [s for s in run.sets if not sets or s.id in sets]
    timed: list[tuple[int, float]] = []          # (fields, seconds) of each set built by this call

    def left(done_ids: set) -> str:
        """Where the run stands and what is left, from the sets built so far here (the check's
        rates are a guess; this machine, this share and these answers are measured)."""
        rest = [x for x in chosen if x.id not in done_ids]
        per_field = sum(t for _, t in timed) / max(sum(n for n, _ in timed), 1)
        fields_total = sum(x.positions or 0 for x in chosen) or 1
        have = [report["sets"][x.id] for x in chosen if x.id in report["sets"]]
        mol_per_field = sum(h["molecules_kept"] for h in have) / max(sum(h["fields"] for h in have), 1)
        mol = mol_per_field * fields_total
        build_s = per_field * sum(x.positions or 0 for x in rest)
        store_s = RATES["convert_s_per_mmol"] * mol / 1e6
        steps = ([f"{_hm(build_s)} to build {len(rest)} more at ~{per_field:.2f} s a field here"] if rest else []) \
            + [f"~{_hm(store_s)} to write the store (~{mol / 1e9:.2f} B molecules)"]
        out_ = [x.id for x in chosen if x.id in report["left_out"]]
        gone = f" ({len(out_)} left out: set {', '.join(out_)})" if out_ else ""
        return f"{len(done_ids)} of {len(chosen)} sets done{gone}; about {_hm(build_s + store_s)} left: {', then '.join(steps)}"

    for fs in chosen:
        out = work / "final_spots" / f"spots_final_set{fs.id}.npz"
        answers = {"cut": cut, "decode_dir": str(fs.decode_dir), "mask_dir": str(fs.mask_dir) if fs.mask_dir else None}
        if out.exists() and fs.id in report["sets"]:
            # written with other answers (another cutoff, decode or masks): built again
            was = {k: report["sets"][fs.id].get(k, v) for k, v in answers.items()}   # older reports: no cut
            if was != answers:
                log(f"set {fs.id}: written before with {was}, now {answers}: built again")
                out.unlink()
                del report["sets"][fs.id]
            elif any(_stamp(fs.decoded(f)) != v.get("file") for f, v in
                     (report["sets"][fs.id].get("fields_skipped") or {}).items() if f in fs._of("decoded")):
                log(f"set {fs.id}: a field skipped before has a new decoded file: built again")
                out.unlink()
                del report["sets"][fs.id]
        if out.exists() and fs.id in report["sets"]:
            done = report["sets"][fs.id]
            if colours is not None and "images" not in done:   # built before without its images
                fovs = fs.fields()
                xml = {f: read_xml(fs.xml(f)) for f in fovs}
                corner, px = place(done, np.array([xml[f]["stage"] for f in fovs]))
                done["images"] = raw_images(fs, xml, done, corner, px, corner + (done["pixels"] - 1) / 2, work,
                                            colours, workers, log)
                report_file.write_text(json.dumps(report, indent=1, default=float) + "\n")
            log(f"set {fs.id}: written before")
            continue
        t0 = time.time()
        try:
            fs.broken.clear()
            broken = fs.find_broken()
            if broken:
                listed = "; ".join(f"field {f}: {w}" for f, w in list(broken.items())[:5])
                if strict:
                    raise NotFields(f"set {fs.id}: {len(broken)} decoded files cannot be read ({listed})")
                log(f"set {fs.id}: {len(broken)} field(s) skipped, their decoded files cannot be read — {listed}")
            fovs = fs.fields()
            if not fovs:
                raise LeftOut(f"set {fs.id}: no field's decoded file can be read")
            # a set built again starts clean: masks and cell tables a stopped run left are not kept
            # (a truncated mask from a killed worker, or one named another way, would be read first)
            for f in fovs:
                for stale in [*(work / "Segmentation2d").glob(f"{fs.name(f)}--*--segm.npz"),
                              work / "final_mats" / f"{fs.name(f)}--mat.npz"]:
                    stale.unlink(missing_ok=True)
            xml = {f: read_xml(fs.xml(f)) for f in fovs}
            log(f"set {fs.id}: {len(fovs)} fields (decoded and positioned) from {fs.decode_dir.name},"
                f" masks {'from ' + fs.mask_dir.name if fs.mask_dir else 'none'} ({time.time() - t0:.0f} s for the xml)")
            # the run's own orientation (from sets whose overlaps settled it) is trusted; the
            # camera flags' is a guess the overlaps must confirm in full
            run_known = next(((r["um_per_px"], r["orientation"]) for r in report["sets"].values()
                              if not r.get("settled_by_run")), None)
            frame = fit_frame(fs, xml, cut, log, known=run_known or from_flags(xml, fovs), trusted=bool(run_known))
            stage = np.array([xml[f]["stage"] for f in fovs])
            corner, px = place(frame, stage)
            w = frame["pixels"]
            centres = corner + (w - 1) / 2
            with np.load(fs.decoded(fovs[0]), allow_pickle=False) as d:
                genes = [str(g) for g in d["gns_names"]]
            tmp = work / ".fields" / f"set{fs.id}"
            tmp.mkdir(exist_ok=True)
            tasks = [{"set": fs.id, "fov": f, "index": i, "frame": frame, "px": px, "cut": cut, "name": fs.name(f),
                      "decoded": str(fs.decoded(f)), "corner": corner[i], "centres": centres, "panel": len(genes),
                      "genes": genes, "mask": str(fs.mask(f)) if fs.mask(f) else None,
                      "out_spots": str(tmp / f"{f}.xf.npy"), "out_codes": str(tmp / f"{f}.code.npy"),
                      "out_mask": str(work / "Segmentation2d" / f"{fs.name(f)}--H_set{fs.id}--segm.npz")
                      if fs.mask(f) else None,
                      "out_mat": str(work / "final_mats" / f"{fs.name(f)}--mat.npz")} for i, f in enumerate(fovs)]
            reps = []
            with ProcessPoolExecutor(max(1, workers)) as pool:
                for k, r in enumerate(pool.map(safe_field, tasks, chunksize=2), 1):
                    reps.append(r)
                    if k % 25 == 0 or k == len(tasks):
                        log(f"set {fs.id}: {k}/{len(tasks)} fields ({time.time() - t0:.0f} s)")
            failed = {r["fov"]: r["skipped"] for r in reps if "skipped" in r}
            if failed and strict:
                raise NotFields(f"set {fs.id}: field {next(iter(failed))} failed: {next(iter(failed.values()))}")
            for f, w in failed.items():
                log(f"set {fs.id}: field {f} skipped — {w}")
            for r in reps:
                if "mask_skipped" in r:
                    log(f"set {fs.id}: field {r['fov']}: its mask cannot be read, molecules kept without cells — {r['mask_skipped']}")
            n = sum(r["kept"] for r in reps)
            if n == 0:
                raise LeftOut(f"set {fs.id}: no molecule scores ≥ {cut} in any of its {len(fovs)} fields")
            # the set's spot file, in field order, members stored (read in place)
            built = [t for t in tasks if t["fov"] not in failed]
            names = np.array(genes, dtype="S13")
            part = work / "final_spots" / f".spots_final_set{fs.id}.npz"
            with zipfile.ZipFile(part, "w", zipfile.ZIP_STORED, allowZip64=True) as z:
                _write_member(z, "XF", (np.load(t["out_spots"]) for t in built), np.float32, 5, n)
                _write_member(z, "genes", (names[np.load(t["out_codes"])] for t in built), "S13", None, n)
                for key, val in {"pix_size": np.array([frame["z_step"], px, px]),
                                 "fov_size": np.array([frame.get("planes") or 32, w, w], float),
                                 "pos_fovs_pix": corner.astype(np.float32),
                                 "fovs": np.array([fs.name(f) for f in fovs])}.items():
                    with z.open(f"{key}.npy", "w") as fh:
                        np.lib.format.write_array(fh, val, allow_pickle=False)
            part.replace(out)
            shutil.rmtree(tmp, ignore_errors=True)
            cand = sum(r["candidates"] for r in reps)
            merged = sum(r["molecules"] for r in reps)
            report["sets"][fs.id] = {
                **frame, **answers, "fields": len(fovs), "positions": fs.positions,
                "candidates_over_cut": cand, "molecules_after_merge": merged, "molecules_kept": n,
                "cells_in_masks": sum(r["cells"] for r in reps), "seconds": round(time.time() - t0),
                "fields_skipped": {f: {"why": w, "file": _stamp(fs.decoded(f))} for f, w in {**broken, **failed}.items()},
                "masks_skipped": {r["fov"]: r["mask_skipped"] for r in reps if "mask_skipped" in r}}
            report["left_out"].pop(fs.id, None)
            if colours is not None:
                report["sets"][fs.id]["images"] = raw_images(fs, xml, frame, corner, px, centres, work, colours,
                                                            workers, log)
            report_file.write_text(json.dumps(report, indent=1, default=float) + "\n")
            log(f"set {fs.id}: {cand:,} candidates ≥ {cut} → {merged:,} molecules (repeats merged) → {n:,} after the"
                f" overlap rule; {sum(r['cells'] for r in reps):,} cells in the masks; {time.time() - t0:.0f} s")
        except Exception as e:  # noqa: BLE001 — one set's trouble is not the run's
            if strict or fatal(e):
                raise
            why = str(e) if isinstance(e, (LeftOut, NotFields)) else f"{type(e).__name__}: {e}"
            report["left_out"][fs.id] = why
            report_file.write_text(json.dumps(report, indent=1, default=float) + "\n")
            shutil.rmtree(work / ".fields" / f"set{fs.id}", ignore_errors=True)
            log(f"set {fs.id}: left out — {why}")
            log(f"progress: {left({x.id for x in chosen if x.id in report['sets'] or x.id in report['left_out']})}")
            continue
        timed.append((len(fovs), time.time() - t0))
        log(f"progress: {left({x.id for x in chosen if x.id in report['sets'] or x.id in report['left_out']})}")
    return report


def _hm(seconds: float) -> str:
    m = max(1, round(seconds / 60))
    return f"{m // 60} h {m % 60:02d} min" if m >= 60 else f"{m} min"


CONVERSION = "meyes_conversion"     # a store's root attribute: the run it came from and the answers given


def read_conversion(path: Path) -> tuple[Path, dict] | None:
    """A store MERFISHEYES converted from a raw run (or the folder holding it), with what it
    was converted from and the answers given — so "the remaining sets" needs no one to remember."""
    p = Path(path).expanduser()
    stores = [p] if p.suffix == ".zarr" else sorted(p.glob("*.zarr")) if p.is_dir() else []
    for st in stores:
        try:
            attrs = json.loads((st / "zarr.json").read_text()).get("attributes", {})
        except (OSError, ValueError):
            continue
        if isinstance(attrs.get(CONVERSION), dict):
            return st, attrs[CONVERSION]
    return None


def record_conversion(store: Path, info: dict) -> None:
    """Write (or update) the store's record of its conversion in its root attributes."""
    path = Path(store) / "zarr.json"
    root = json.loads(path.read_text())
    attrs = root.setdefault("attributes", {})
    attrs[CONVERSION] = {**attrs.get(CONVERSION, {}), **info}
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(root, indent=2, ensure_ascii=False) + "\n")
    tmp.replace(path)
    if attrs[CONVERSION].get("run"):
        remember(Path(attrs[CONVERSION]["run"]), Path(store), attrs[CONVERSION])


def _history(root: Path) -> Path | None:
    shared = _shared(Path(root).resolve())
    return shared.with_suffix(".history.json") if shared else None


def remember(root: Path, store: Path, info: dict) -> None:
    """The run's conversions on this computer, beside its listing: a later check of the same
    run — from any folder, into a new store — suggests the answers given before (Sam's run:
    score −0.5, cell cutoff 27) rather than ones worked out again (the blanks rule says −1.0)."""
    f = _history(root)
    if f is None:
        return
    try:
        past = json.loads(f.read_text())
    except (OSError, ValueError):
        past = []
    entry = {"store": str(Path(store).resolve()), **{k: info.get(k) for k in (
        "library", "sets", "score", "decoded", "masks", "images", "min_molecules", "cluster", "mapmycells",
        "converted_at")}}
    past = [e for e in past if e.get("store") != entry["store"]] + [entry]
    _keep(past, f)


def previous(root: Path) -> dict | None:
    """The latest conversion of this run on this computer whose store is still there."""
    f = _history(root)
    try:
        past = json.loads(f.read_text()) if f else []
    except (OSError, ValueError):
        return None
    alive = [e for e in past if Path(e.get("store", "")).exists()]
    return alive[-1] if alive else None


def _sets_spec(spec, have: list[str]) -> list[str]:
    """"1,2" / ["1","2"] / "3-24" → set ids, in the run's order."""
    if not spec:
        return list(have)
    parts = spec.split(",") if isinstance(spec, str) else [str(x) for x in spec]
    want = set()
    for p in parts:
        p = p.strip()
        if re.fullmatch(r"\d+-\d+", p):
            a, b = map(int, p.split("-"))
            want |= {str(i) for i in range(a, b + 1)}
        elif p:
            want.add(str(int(p)) if p.isdigit() else p)
    return [h for h in have if h in want]


def _rel(p: Path | None, analysis: Path) -> str | None:
    """A folder as the answers name it: relative to analysis/, or its full path when it is
    elsewhere (a decode folder the person keeps outside the run)."""
    if p is None:
        return None
    try:
        return str(Path(p).relative_to(analysis))
    except ValueError:
        return str(p)


def check(path: Path, work: Path, opts: dict | None = None, progress=print) -> dict:
    """What a field-by-field run holds and what to ask before converting it: its sets (with
    any not fully decoded), the choices the folders leave open, the decoder's scores (the
    cutoff question, with the blank codewords' share), the cells' molecules (the cell-cutoff
    question), whether its raw stacks give images, and what converting costs on this computer.
    `path` may be the run, any folder inside it, or a store converted from it (then: what it
    holds, the answers given, and only the remaining sets' questions). Reads only."""
    opts = dict(opts or {})
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    done = read_conversion(path)
    converted = None
    pointed = None
    if done:
        store, conv = done
        root = Path(conv["run"])
        converted = {"store": str(store), "sets": [str(x) for x in conv.get("sets", [])], "answers": conv}
        for k in ("library", "decoded", "masks", "score"):
            if opts.get(k) is None and conv.get(k) is not None:
                opts[k] = conv[k]
        if conv.get("work") and Path(conv["work"]).is_dir():
            work = Path(conv["work"])          # its walk of the run is there
        progress(f"{store.name} was converted from {root} (sets {', '.join(converted['sets'])})")
    else:
        root, pointed = find_root(Path(path))
        if pointed:
            progress(f"{path} is inside the run {root}: the run is read from there")
    before = None if converted else previous(root)
    if before:
        progress(f"{root} was converted before into {before['store']} (sets {', '.join(before.get('sets') or [])}):"
                 " its answers are suggested")
        for k in ("library", "score"):
            if opts.get(k) is None and before.get(k) is not None:
                opts[k] = before[k]
    inv = walk_cached(root, work, opts.get("library"), fresh=bool(opts.get("fresh")), log=progress)
    run = decide(inv, opts.get("library"), opts.get("decoded") or None, opts.get("masks"), pointed)
    if before:              # the answers given before are the suggestions
        for q in run.questions:
            prev = (before.get("decoded") or {}).get(q["key"].split(":", 1)[1]) if q["key"].startswith("decoded:") \
                else before.get(q["key"]) if q["key"] in ("masks", "library") else None
            if prev is not None and prev in (q["options"] or []) and prev != q["suggest"]:
                q["text"] = q["text"].replace(f"(suggested: {q['suggest']})", f"(suggested: {prev}, as converted before)")
                q["suggest"] = prev
    progress(f"{len(run.sets)} sets with decoded fields (listed {inv.get('walked_at', 'now')}; {time.time() - t0:.0f} s)")

    per_set, flags = [], []
    for sid in sorted(set(inv["xml_dirs"]) - {s.id for s in run.sets}, key=int):
        flags.append(f"set {sid}: {inv['positions'].get(sid, 0)} fields imaged, none decoded — left out")
    ids = [s.id for s in run.sets]
    have = converted["sets"] if converted else []
    new = [i for i in ids if i not in have]
    chosen = _sets_spec(opts.get("sets"), new if converted else ids) or (new if converted else ids)
    sample = next((s for s in run.sets if s.id == str(opts.get("set") or "")), None) \
        or next((s for s in run.sets if s.id in chosen and s.mask_dir), None) or run.sets[0]
    # the sampled set is listed; the others are sized from ~20 of their files, named as the
    # sampled set names its own (a decode folder's first listing on a network share takes
    # half a minute; a set's .xml listing and a file's size take milliseconds)
    f0 = sample.fields()[0]
    template = sample.decoded(f0).name.replace(sample.name(f0), "{}", 1)
    for fs in run.sets:
        rel = _rel(fs.decode_dir, Path(inv["analysis"]))
        n_dec = fs.decode_dirs.get(rel) or 0
        size = None
        if fs is not sample and "{}" in template and n_dec:
            stems = sorted({fs.name(f) for f in fs._of("xml")})
            picks = stems[:: max(1, len(stems) // 20)][:20]
            sizes = []
            for stem in picks:
                try:
                    sizes.append((fs.decode_dir / template.format(stem)).stat().st_size)
                except OSError:
                    pass
            if len(sizes) >= min(5, len(picks)):
                size = int(np.mean(sizes) * n_dec)
        if size is None:
            fovs = fs.fields()
            n_dec = len(fovs)
            size = sum(fs.decoded(f).stat().st_size for f in fovs)
        n_mask = fs.mask_dirs.get(_rel(fs.mask_dir, Path(inv["analysis"]))) if fs.mask_dir else 0
        row = {"set": fs.id, "positions": fs.positions, "decoded": n_dec, "decoded_bytes": size,
               "decode_dir": rel, "masks": n_mask, "mask_dir": _rel(fs.mask_dir, Path(inv["analysis"]))}
        if fs.positions and n_dec < 0.9 * fs.positions:
            flags.append(f"set {fs.id}: {n_dec} of {fs.positions} fields decoded — still being decoded, or"
                         " fields left out on purpose? (ask: convert it as it is, or leave it out)")
            row["incomplete"] = True
        if fs.mask_dir and (n_mask or 0) < 0.9 * n_dec:
            flags.append(f"set {fs.id}: masks for {n_mask} of {n_dec} decoded fields: the rest have molecules, no cells")
        per_set.append(row)
    # a second decode is told apart by when it was written and how large its files are: ~5 files each
    analysis = Path(inv["analysis"])
    for q in run.questions:
        if not q["key"].startswith("decoded:") or "{}" not in template:
            continue
        fs = next(x for x in run.sets if x.id == q["key"].split(":", 1)[1])
        stems = sorted({fs.name(f) for f in fs._of("xml")})
        picks = stems[:: max(1, len(stems) // 5)][:5]
        about = {}
        for opt in q["options"]:
            st = []
            for stem in picks:
                try:
                    st.append((analysis / opt / template.format(stem)).stat())
                except OSError:
                    pass
            if st:
                about[opt] = {"written": time.strftime("%Y-%m-%d", time.localtime(max(x.st_mtime for x in st))),
                              "mb_per_field": round(float(np.mean([x.st_size for x in st])) / 1e6, 1)}
        if about:
            q["about"] = about
            q["text"] = q["text"].replace(": which is final?", " — " + "; ".join(
                f"{k}: written {v['written']}, {v['mb_per_field']} MB a field" for k, v in sorted(about.items()))
                + ": which is final?")
    if converted:
        run.questions = [q for q in run.questions
                         if not q["key"].startswith("decoded:") or q["key"].split(":", 1)[1] in new]

    progress(f"set {sample.id}: the decoder's scores on its largest fields")
    score = score_sample(sample, work=work, cut=opts.get("score"))
    cut = score["cut"]
    progress(f"set {sample.id}: placing its fields from the overlaps (molecules scoring ≥ {max(cut, PLACE_CUT)})")
    fovs = sample.fields()
    xml = {f: read_xml(sample.xml(f)) for f in fovs}
    res = resources(Path(opts.get("output") or work))
    frame = fit_frame(sample, xml, cut, progress, known=from_flags(xml, fovs))
    progress(f"set {sample.id}: molecules per cell on sampled fields")
    cells = survey(sample, xml, frame, work, cut, workers=res["workers"], log=progress)
    if before:
        score["previous"] = before.get("score")
        cells["previous_cutoff"] = before.get("min_molecules")
    stacks = sum(1 for f in fovs[:5] if raw_stack(sample, f)[0] is not None)
    info = xml[fovs[0]]

    def cost(sel: list[str]) -> dict:
        rows = [p for p in per_set if p["set"] in sel]
        return estimate(sum(p["decoded_bytes"] for p in rows), score["candidates_per_byte"], score["over_cut"],
                        cells.get("kept", 0.15) or 0.15, sum(p["decoded"] for p in rows), res["workers"],
                        images=bool(stacks))
    est = cost(chosen)
    if est["memory_gb"] > (res["memory_free_gb"] or 1e9):
        flags.append(f"the conversion may need about {est['memory_gb']} GB of memory; {res['memory_free_gb']} GB is free now")
    if est["work_gb"] + est["store_gb"] > res["disk_free_gb"]:
        flags.append(f"about {est['work_gb'] + est['store_gb']:.0f} GB is needed and {res['disk_free_gb']} GB is free"
                     f" where the output goes")
    result = {
        "layout": "fields", "run": str(root), "pointed": str(pointed) if pointed else None,
        "library": run.library, "libraries": inv["libs"], "listed_at": inv.get("walked_at"),
        "per_set": per_set, "flags": flags,
        "questions": run.questions, "converted": converted, "new_sets": new if converted else None,
        "sets_estimated": chosen, "score": score, "cells": cells, "previous": before,
        "frame": {"orientation": frame["orientation"], "um_per_px": frame["um_per_px"] * frame["scale"],
                  "camera_deg": float(np.degrees(frame["angle_rad"]))},
        "images": {"raw_stacks": bool(stacks), "colours": info.get("colours"),
                   "dapi": "the last colour (storm-control scopes)" if stacks else None},
        "estimate": est, "estimate_first_two": cost(chosen[:2]) if len(chosen) > 2 else None,
        "resources": res,
        "plots": {k: v for k, v in {"scores": score.get("plot"), "cells": cells.get("plot")}.items() if v},
        "seconds": round(time.time() - t0),
    }
    return result


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("run", type=Path, help="the run folder (holding image/ and analysis/), or any folder inside it")
    ap.add_argument("work", type=Path, help="where the baseline shape is written")
    ap.add_argument("--library")
    ap.add_argument("--sets", help="e.g. 1,2 or 3-24")
    ap.add_argument("--score", type=float, default=None, help="keep candidates with scoreA ≥ this (ask the person)")
    ap.add_argument("--decoded", action="append", default=[], help="SET=FOLDER (relative to analysis/), e.g. 11=decode_BRBB_PVT3_7_set11new")
    ap.add_argument("--masks", help="the masks folder (relative to analysis/), or none")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--strict", action="store_true",
                    help="stop at the first field or set that cannot be read or placed (default: skip it and say so)")
    ap.add_argument("--images", default="-1",
                    help="colours of the raw stacks to make images of, e.g. -1 (the last: DAPI) or 0,3; 'none' for none")
    ap.add_argument("--inventory", action="store_true", help="only say what the run holds and what must be asked")
    ap.add_argument("--check", action="store_true",
                    help="what the run holds, the questions, the scores, molecules per cell and the cost, as JSON")
    a = ap.parse_args(argv)
    decoded = dict(d.split("=", 1) for d in a.decoded)
    if a.check:
        print(json.dumps(check(a.run, a.work, {"library": a.library, "decoded": decoded, "masks": a.masks,
                                               "score": a.score, "sets": a.sets}, progress=lambda m: print(m, flush=True)),
                         indent=1, default=float))
        return 0
    root, pointed = find_root(a.run)
    run = detect_cached(root, a.work, a.library, decoded, a.masks, pointed)
    if a.inventory or a.score is None:
        for s in run.sets:
            print(f"set {s.id}: positions {s.xml_dir.relative_to(run.root)} ({s.positions}); decoded {s.decode_dirs};"
                  f" masks {s.mask_dirs}")
        for q in run.questions + ([] if a.score is not None else [question("score", "Which score cutoff (scoreA)?")]):
            print("QUESTION:", q["text"])
        return 0 if a.inventory else 2
    chosen = _sets_spec(a.sets, [s.id for s in run.sets]) if a.sets else None
    open_q = [q for q in run.questions                # a set not built here needs no answer (as in prepare.py)
              if not (chosen and q["key"].startswith("decoded:") and q["key"].split(":", 1)[1] not in chosen)]
    if open_q:
        for q in open_q:
            print("QUESTION:", q["text"])
        return 2
    colours = None if a.images.lower() == "none" else [int(c) for c in a.images.split(",")]
    build(run, a.work, sets=chosen, cut=a.score, workers=a.workers, colours=colours, strict=a.strict)
    return 0


if __name__ == "__main__":
    sys.exit(main())

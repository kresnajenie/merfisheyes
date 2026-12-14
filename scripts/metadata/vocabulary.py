"""One name per thing in the catalog: docs/specs/conventions.json `catalog.vocabulary`.

The same rule as lib/catalog/vocabulary.ts (tests/fixtures/vocabulary-cases.json holds both to it):
case, spaces, hyphens and underscores never split a value; a key, label or variant names its entry;
a one-letter typo of one names it too (two from ten letters; none under six), unless the spelling
only adds to the end of another ("C57BL/6J") or differs in a digit or symbol ("MERFISH+"). Anything
else stays itself, grouped only by case and spacing.
"""
from __future__ import annotations

import json
import re
import unicodedata
from functools import lru_cache
from pathlib import Path

CONVENTIONS = Path(__file__).resolve().parents[2] / "docs" / "specs" / "conventions.json"


@lru_cache(maxsize=1)
def vocabulary() -> dict:
    return json.loads(CONVENTIONS.read_text())["catalog"].get("vocabulary", {})


def norm_name(raw: str) -> str:
    """A spelling with case, spacing, hyphens and underscores taken out."""
    return re.sub(r"[\s_\-–—]+", " ", unicodedata.normalize("NFKC", raw).lower()).strip()


def _distance(a: str, b: str, cap: int) -> int:
    """Damerau–Levenshtein (adjacent transpositions count one)."""
    if abs(len(a) - len(b)) > cap:
        return cap + 1
    d = [[i if j == 0 else j if i == 0 else 0 for j in range(len(b) + 1)] for i in range(len(a) + 1)]
    for i in range(1, len(a) + 1):
        for j in range(1, len(b) + 1):
            d[i][j] = min(d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + (a[i - 1] != b[j - 1]))
            if i > 1 and j > 1 and a[i - 1] == b[j - 2] and a[i - 2] == b[j - 1]:
                d[i][j] = min(d[i][j], d[i - 2][j - 2] + 1)
    return d[len(a)][len(b)]


def allowed_typos(n: int) -> int:
    return 2 if n >= 10 else 1 if n >= 6 else 0


def _typo_of(a: str, b: str) -> bool:
    if a.startswith(b) or b.startswith(a):
        return False
    marks = lambda x: "".join(c for c in x if not (c.isalpha() or c == " "))  # noqa: E731
    return marks(a) == marks(b)


@lru_cache(maxsize=None)
def _spellings(field: str) -> dict[str, str]:
    out = {}
    for key, e in vocabulary().get(field, {}).items():
        for s in (key, e["label"], *e["variants"]):
            out[norm_name(s)] = key
    return out


def canonical(field: str, raw: str) -> tuple[str, str] | None:
    """(key, label) of the entry a spelling names, or None."""
    n = norm_name(raw)
    m = _spellings(field)
    entry = lambda k: (k, vocabulary()[field][k]["label"])  # noqa: E731
    if n in m:
        return entry(m[n])
    cap = allowed_typos(len(n))
    if not cap:
        return None
    best, best_d, tie = None, cap + 1, False
    for s, key in m.items():
        if not _typo_of(n, s):
            continue
        dd = _distance(n, s, cap)
        if dd < best_d:
            best, best_d, tie = key, dd, False
        elif dd == best_d and key != best:
            tie = True
    return entry(best) if best and best_d <= cap and not tie else None


def facet_key(field: str, raw: str) -> str:
    c = canonical(field, raw)
    return c[0] if c else "~" + norm_name(raw)


def label(field: str, raw: str) -> str:
    """The spelling to record: the entry's label, else the value as given."""
    c = canonical(field, raw)
    return c[1] if c else raw


def group_values(field: str, raws) -> list[tuple[str, list[str]]]:
    """Raw values as one facet: (label, spellings) per value, sorted by label (lib/catalog/vocabulary.ts
    groupValues: a value without an entry shows its capitalised, then most frequent, spelling)."""
    groups: dict[str, list[str]] = {}
    for r in raws:
        if r:
            groups.setdefault(facet_key(field, r), []).append(r)
    out = []
    for k, vals in groups.items():
        if k.startswith("~"):
            counts: dict[str, int] = {}
            for v in vals:
                counts[v] = counts.get(v, 0) + 1
            shown = sorted(counts, key=lambda v: (-(v[:1].isupper()), -counts[v]))[0]
        else:
            shown = vocabulary()[field][k]["label"]
        out.append((shown, list(dict.fromkeys(vals))))
    return sorted(out, key=lambda g: g[0].lower())


def one_spelling(field: str, raws, ontology: bool = False) -> dict[str, str]:
    """raw → the one spelling to record for its value, for every raw value that changes.
    Free text takes the facet's label (group_values). An ontology name (ontology=True) is
    grouped by case and spacing only and keeps its most frequent spelling, which is the
    ontology's own wherever SpatialData-DB wrote most rows."""
    vals = [r for r in raws if isinstance(r, str) and r]
    if ontology:
        counts: dict[str, dict[str, int]] = {}
        for r in vals:
            c = counts.setdefault(norm_name(r), {})
            c[r] = c.get(r, 0) + 1
        shown = {n: max(c, key=lambda v: c[v]) for n, c in counts.items()}
        return {r: shown[norm_name(r)] for r in set(vals) if shown[norm_name(r)] != r}
    return {r: shown for shown, rs in group_values(field, vals) for r in rs if r != shown}

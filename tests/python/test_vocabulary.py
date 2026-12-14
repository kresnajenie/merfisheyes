"""scripts/metadata/vocabulary.py ≡ lib/catalog/vocabulary.ts, on the same cases."""
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "metadata"))
import vocabulary as v  # noqa: E402

CASES = json.loads((ROOT / "tests" / "fixtures" / "vocabulary-cases.json").read_text())


@pytest.mark.parametrize("field,raw,key", CASES["canonical"])
def test_canonical(field, raw, key):
    c = v.canonical(field, raw)
    assert (c[0] if c else None) == key


@pytest.mark.parametrize("field,raws,labels", CASES["groups"])
def test_groups(field, raws, labels):
    assert [g[0] for g in v.group_values(field, raws)] == labels

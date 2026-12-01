"""Shared fixtures.

The package uses a ``src/`` layout so the suite exercises the *installed*
package — which is what catches a broken ``pip install -e .``. The fallback
below exists only so a fresh clone can run the tests before installing; if
``tcschimera`` imports normally, the source tree is never put on the path.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]

try:  # pragma: no cover - import-time environment probe
    import tcschimera  # noqa: F401
except ModuleNotFoundError:  # pragma: no cover
    sys.path.insert(0, str(ROOT / "src"))

PARTS_CSV = ROOT / "examples" / "example_parts.csv"
FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture(scope="session")
def parts_list():
    from tcschimera import parts
    plist, _problems = parts.load_parts(PARTS_CSV)
    return plist


@pytest.fixture(scope="session")
def parts_index(parts_list):
    return {p.part_id: p for p in parts_list}


@pytest.fixture(scope="session")
def sk_seqs(parts_list):
    return {p.part_id: p.protein_seq for p in parts_list if p.role == "SK"}


@pytest.fixture(scope="session")
def sk_annot(parts_list):
    return {p.part_id: (p.hamp_start, p.hamp_end)
            for p in parts_list if p.role == "SK" and p.hamp_start and p.hamp_end}

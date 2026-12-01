"""The worked example must keep producing exactly its committed output.

This is the cheapest possible guard against a silent behaviour change: the
README quotes these numbers, so if the junction mapper or the primer engine
starts answering differently, the documentation becomes wrong and this test
says so. Regenerate deliberately with:

    python examples/worked_example.py > examples/expected/worked_example.txt
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "examples" / "worked_example.py"
EXPECTED = ROOT / "examples" / "expected" / "worked_example.txt"


@pytest.fixture(scope="module")
def actual() -> str:
    env_src = str(ROOT / "src")
    proc = subprocess.run([sys.executable, str(SCRIPT)], capture_output=True,
                          text=True, cwd=ROOT, timeout=300,
                          env={**__import__("os").environ, "PYTHONPATH": env_src})
    assert proc.returncode == 0, proc.stderr
    return proc.stdout


def test_output_matches_committed_expectation(actual):
    expected = EXPECTED.read_text()
    if actual != expected:
        import difflib
        diff = "\n".join(difflib.unified_diff(
            expected.splitlines(), actual.splitlines(),
            fromfile="expected", tofile="actual", lineterm=""))
        pytest.fail("worked example output drifted:\n" + diff)


def test_example_reports_success(actual):
    assert "OK — 8 oligos for 2 chimeras" in actual


def test_example_warns_about_the_synthetic_chassis(actual):
    """A reader must not be able to miss that the primer tails are placeholders."""
    assert "SYNTHETIC default chassis" in actual


def test_example_shows_the_narx_published_junction(actual):
    assert "NarX       598       218        218  -" in actual


def test_example_demonstrates_annotations_changing_calls(actual):
    """The example's whole point: coordinates change the answer."""
    assert "Annotations moved the junction on 3/8 kinases" in actual

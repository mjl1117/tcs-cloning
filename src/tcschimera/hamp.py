"""Recover HAMP domain coordinates for sensor histidine kinases.

Supplying HAMP coordinates is the single highest-value thing a caller can do for
junction accuracy: :func:`tcschimera.crossovers.map_sk_crossover` constrains the
junction to the annotated domain when they are present, and falls back to H-box
localisation plus a hydropathy scan when they are not.

Coverage from a project's own Pfam/HMMER scan is typically well under half the
parents, so the intended order is:

1. :func:`from_domtbl` — an ``hmmsearch --domtblout`` table, if the project has one;
2. :func:`from_uniprot` — per-accession lookup for the gaps;
3. :func:`by_refseq` — RefSeq (``WP_``/``NP_``) cross-reference when only a RefSeq
   accession is known.

Coordinates are **never** transferred onto a sequence that has not been checked:
the network lookups take a mandatory ``expect_seq`` and return nothing when the
retrieved sequence differs from it. A HAMP annotation silently applied to the
wrong isoform moves the junction by tens of residues and raises no flag.

Why one selection rule
----------------------
A kinase can carry more than one HAMP hit, and the rule used to choose between
them changes the junction far more than any downstream tolerance. This module
exposes exactly one knob, ``select``, and defaults it to ``"longest"`` because
that is the rule the package's published concordance figures were measured
under. ``"best_score"`` is offered because upstream pipeline scripts have used
it; the two disagree on multi-HAMP proteins, so mixing them within one project
is the bug this module exists to prevent.
"""
from __future__ import annotations

import json
import urllib.error
import urllib.request
from pathlib import Path
from typing import Iterable, Literal, NamedTuple

UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_ENTRY = "https://rest.uniprot.org/uniprotkb"

#: Pfam/HMM profile names treated as HAMP. ``HAMP`` alone is the default; the
#: variants are opt-in because they are not the same domain model and including
#: them changes which hit "longest" and "best_score" select.
HAMP_PROFILES = ("HAMP",)
HAMP_PROFILES_PERMISSIVE = ("HAMP", "HAMP_2", "CovS-like_HAMP")

Select = Literal["longest", "best_score"]


class HampHit(NamedTuple):
    """One HAMP annotation, with the provenance that makes a later dispute diagnosable."""

    start: int
    end: int
    provenance: str
    accession: str = ""
    profile: str = ""

    @property
    def coords(self) -> tuple[int, int]:
        """1-based inclusive ``(start, end)``, ready for a :class:`~tcschimera.parts.Part`."""
        return (self.start, self.end)

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def coords_map(hits: dict[str, HampHit]) -> dict[str, tuple[int, int]]:
    """Reduce ``{id: HampHit}`` to the ``{id: (start, end)}`` form annotations take."""
    return {pid: h.coords for pid, h in hits.items()}


def load_fasta(path: str | Path) -> dict[str, str]:
    """Read a FASTA file into ``{first_token_of_header: sequence}``."""
    seqs: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0] if len(line) > 1 else "", []
            elif line:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


# --------------------------------------------------------------------- HMMER

#: 0-based indices into an ``hmmsearch --domtblout`` row. The 1-based column
#: numbers are target 1, query 4, domain score 14, ali-from 18, ali-to 19.
_COL_TARGET, _COL_QUERY, _COL_SCORE, _COL_ALI_FROM, _COL_ALI_TO = 0, 3, 13, 17, 18
_MIN_FIELDS = 19


def from_domtbl(path: str | Path, profiles: Iterable[str] = HAMP_PROFILES,
                select: Select = "longest") -> dict[str, HampHit]:
    """Read HAMP coordinates from an ``hmmsearch --domtblout`` table.

    Parameters
    ----------
    path:
        The ``--domtblout`` file. Comment lines and short rows are skipped.
    profiles:
        Profile (query) names counted as HAMP. Defaults to ``("HAMP",)``; pass
        :data:`HAMP_PROFILES_PERMISSIVE` to also accept ``HAMP_2`` and
        ``CovS-like_HAMP``.
    select:
        How to choose when a protein has several accepted hits. ``"longest"``
        (default) takes the widest alignment; ``"best_score"`` takes the highest
        domain score. See the module docstring for why this is explicit.

    Returns
    -------
    ``{protein_id: HampHit}`` in 1-based inclusive residue numbering.
    """
    if select not in ("longest", "best_score"):
        raise ValueError(f"select must be 'longest' or 'best_score', got {select!r}")
    wanted = set(profiles)
    best: dict[str, tuple[float, HampHit]] = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            if len(f) < _MIN_FIELDS or f[_COL_QUERY] not in wanted:
                continue
            pid = f[_COL_TARGET]
            try:
                score = float(f[_COL_SCORE])
                lo, hi = int(f[_COL_ALI_FROM]), int(f[_COL_ALI_TO])
            except ValueError:
                continue
            hit = HampHit(lo, hi, "pfam_domtbl", accession=pid, profile=f[_COL_QUERY])
            rank = float(hi - lo) if select == "longest" else score
            if pid not in best or rank > best[pid][0]:
                best[pid] = (rank, hit)
    return {pid: hit for pid, (_rank, hit) in best.items()}


# -------------------------------------------------------------------- UniProt

def entry_coords(entry: dict, expect_seq: str | None) -> tuple[int, int] | None:
    """Pull HAMP bounds out of a UniProtKB JSON entry.

    Returns ``None`` when the entry carries no HAMP domain feature, or when
    ``expect_seq`` is given and the entry's sequence differs from it.
    """
    seq = entry.get("sequence", {}).get("value", "")
    if expect_seq is not None and seq != expect_seq:
        return None
    for ft in entry.get("features", []):
        if ft.get("type") == "Domain" and "HAMP" in (ft.get("description") or ""):
            loc = ft["location"]
            return (loc["start"]["value"], loc["end"]["value"])
    return None


def _get_json(url: str, timeout: float) -> dict:
    with urllib.request.urlopen(url, timeout=timeout) as r:  # noqa: S310 (fixed host)
        return json.load(r)


def from_uniprot(accession: str, *, expect_seq: str | None,
                 timeout: float = 30.0) -> HampHit | None:
    """HAMP coordinates for a UniProt accession.

    ``expect_seq`` is mandatory and keyword-only on purpose. Pass the sequence
    you hold and the coordinates come back only if UniProt's sequence is
    identical to it; pass ``None`` only as a deliberate, documented choice to
    skip that check.

    Returns ``None`` on a sequence mismatch, a missing HAMP feature, or a
    network/HTTP failure — gap-filling over many accessions should not abort
    because one lookup failed.
    """
    url = f"{UNIPROT_ENTRY}/{accession}.json?fields=ft_domain,sequence"
    try:
        entry = _get_json(url, timeout)
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, ValueError):
        return None
    coords = entry_coords(entry, expect_seq)
    if coords is None:
        return None
    return HampHit(coords[0], coords[1], "uniprot_accession", accession=accession)


def by_refseq(refseq_accession: str, *, expect_seq: str | None,
              timeout: float = 30.0) -> HampHit | None:
    """HAMP coordinates for a RefSeq (``WP_``/``NP_``) accession by cross-reference.

    The version suffix is stripped before querying. The returned hit's
    ``accession`` is the UniProt accession that matched, not the RefSeq one, so
    the provenance records what was actually read.
    """
    bare = refseq_accession.split(".")[0]
    url = (f"{UNIPROT_SEARCH}?query=xref:{bare}"
           "&fields=accession,ft_domain,sequence&format=json&size=5")
    try:
        hits = _get_json(url, timeout).get("results", [])
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, ValueError):
        return None
    for entry in hits:
        coords = entry_coords(entry, expect_seq)
        if coords:
            return HampHit(coords[0], coords[1], "uniprot_refseq_xref",
                           accession=entry.get("primaryAccession", ""))
    return None


def fill_gaps(seqs: dict[str, str], known: dict[str, HampHit] | None = None,
              accession_of: dict[str, str] | None = None,
              refseq_of: dict[str, str] | None = None,
              timeout: float = 30.0) -> tuple[dict[str, HampHit], list[str]]:
    """Complete HAMP coverage over ``seqs``, preferring local annotation.

    Tries, per protein still missing coordinates: the UniProt accession from
    ``accession_of``, then the RefSeq accession from ``refseq_of``. Every lookup
    is sequence-checked against ``seqs``.

    Returns ``(hits, unresolved_ids)``. Hitting the network is why this is a
    separate function from :func:`from_domtbl`: callers who want a purely offline
    run simply never call it.
    """
    hits = dict(known or {})
    unresolved: list[str] = []
    for pid, seq in seqs.items():
        if pid in hits:
            continue
        hit = None
        acc = (accession_of or {}).get(pid)
        if acc:
            hit = from_uniprot(acc, expect_seq=seq, timeout=timeout)
        if hit is None:
            rs = (refseq_of or {}).get(pid)
            if rs:
                hit = by_refseq(rs, expect_seq=seq, timeout=timeout)
        if hit is None:
            unresolved.append(pid)
        else:
            hits[pid] = hit
    return hits, unresolved

"""Back-translation for mined proteins that arrive without a nucleotide sequence.

Codon choice is greedy-by-frequency with local repair: a codon is swapped for the
next-best synonym whenever it would create a forbidden restriction site, a
homopolymer run, an internal repeat long enough to misprime during overlap
extension, or a stretch of extreme GC.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

from Bio.Seq import Seq

DATA = Path(__file__).parent / "data"

DEFAULT_FORBIDDEN = {
    "BsaI": "GGTCTC", "BsmBI": "CGTCTC", "BbsI": "GAAGAC",
    "SapI": "GCTCTTC", "NdeI": "CATATG", "XhoI": "CTCGAG",
    "SalI": "GTCGAC", "BamHI": "GGATCC", "EcoRI": "GAATTC",
}


@lru_cache(maxsize=1)
def usage() -> dict:
    return json.loads((DATA / "codon_usage_ecoli.json").read_text())


def _rc(s: str) -> str:
    return str(Seq(s).reverse_complement())


def _violations(seq: str, forbidden, max_homopolymer, gc_window, gc_lo, gc_hi):
    bad = []
    for name, site in forbidden.items():
        for s in {site, _rc(site)}:
            i = seq.find(s)
            while i >= 0:                      # every occurrence, not just the first
                bad.append((i, f"{name} site"))
                i = seq.find(s, i + 1)
    run, prev = 1, ""
    for i, ch in enumerate(seq):
        run = run + 1 if ch == prev else 1
        prev = ch
        if run > max_homopolymer:
            bad.append((i - run + 1, f"{run}x{ch} homopolymer"))
            run = 1
    if gc_window and len(seq) >= gc_window:
        for i in range(0, len(seq) - gc_window + 1, 3):
            w = seq[i:i + gc_window]
            gc = (w.count("G") + w.count("C")) / len(w)
            if gc < gc_lo or gc > gc_hi:
                bad.append((i, f"GC {gc:.0%} in {gc_window} nt window"))
                break
    return bad


def _repair(cds: str, protein: str, tbl, forbidden, max_homopolymer,
            gc_window, gc_lo, gc_hi, rounds: int = 40) -> str:
    """Clear residual violations by re-picking synonymous codons across the offending
    span. Accepts a substitution only if the total violation count strictly drops."""
    def score(seq):
        # hard constraints (restriction sites, homopolymers) outrank GC-window drift
        v = _violations(seq, forbidden, max_homopolymer, gc_window, gc_lo, gc_hi)
        return sum(1 if "GC " in m else 10 for _i, m in v), v

    for _ in range(rounds):
        before, v = score(cds)
        if not v:
            break
        improved = False
        for i, _msg in v:
            lo, hi = max(0, i // 3 - 4), min(len(protein), i // 3 + 12)
            for k in range(lo, hi):
                for codon, _f in tbl.get(protein[k], []):
                    if codon == cds[k * 3:k * 3 + 3]:
                        continue
                    trial = cds[:k * 3] + codon + cds[k * 3 + 3:]
                    if score(trial)[0] < before:
                        cds, improved = trial, True
                        break
                if improved:
                    break
            if improved:
                break
        if not improved:
            break
    return cds


def back_translate(protein: str, forbidden: dict | None = None, max_homopolymer: int = 6,
                   repeat_len: int = 16, gc_window: int = 60, gc_lo: float = 0.30,
                   gc_hi: float = 0.70, seed_cds: str = "") -> tuple[str, list[str]]:
    """Return ``(cds_without_stop, warnings)``.

    ``seed_cds`` is other sequence already in the same assembly; ``repeat_len``-mers
    shared with it are avoided so overlap-extension products cannot cross-prime.
    """
    forbidden = DEFAULT_FORBIDDEN if forbidden is None else forbidden
    tbl = usage()
    warn: list[str] = []
    out: list[str] = []
    seen = {seed_cds[i:i + repeat_len] for i in range(max(0, len(seed_cds) - repeat_len + 1))}

    for k, aa in enumerate(protein):
        options = tbl.get(aa)
        if not options:
            raise ValueError(f"cannot back-translate residue {aa!r} at position {k+1}")
        chosen = None
        so_far = "".join(out)
        prev_ctx = so_far[-24:]
        n_prev = len(_violations(prev_ctx, forbidden, max_homopolymer, 0, 0, 1))
        for codon, _f in options:                      # options are pre-sorted, best first
            ctx = prev_ctx + codon
            # only reject if this codon ADDS a violation; a pre-existing one upstream
            # cannot be fixed here and must not veto every downstream codon
            if len(_violations(ctx, forbidden, max_homopolymer, 0, 0, 1)) > n_prev:
                continue
            full_tail = (so_far + codon)[-repeat_len:]
            if len(full_tail) == repeat_len and (full_tail in seen or _rc(full_tail) in seen):
                continue
            chosen = codon
            break
        if chosen is None:
            chosen = options[0][0]
            warn.append(f"residue {k+1} ({aa}): no synonym avoided all constraints, used {chosen}")
        out.append(chosen)
        tail = "".join(out)[-repeat_len:]
        if len(tail) == repeat_len:
            seen.add(tail)

    cds = _repair("".join(out), protein, tbl, forbidden, max_homopolymer, gc_window, gc_lo, gc_hi)
    for i, msg in _violations(cds, forbidden, max_homopolymer, gc_window, gc_lo, gc_hi):
        warn.append(f"residual constraint violation at nt {i+1}: {msg}")
    assert str(Seq(cds).translate()) == protein, "back-translation does not round-trip"
    return cds, warn


def harmonize(cds: str, protein: str) -> str:
    """Trim a supplied CDS to the coding region and drop a trailing stop codon."""
    cds = cds.upper().replace("U", "T")
    if len(cds) % 3 == 0 and str(Seq(cds).translate()).rstrip("*") == protein:
        return cds[:len(protein) * 3]
    raise ValueError("supplied nucleotide_seq does not encode the supplied protein")

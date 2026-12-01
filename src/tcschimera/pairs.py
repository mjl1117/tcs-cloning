"""Design SOEing/Gibson primers for explicitly chosen parent pairs.

The library modes in :mod:`tcschimera.chimera` enumerate designs from a fixed
chassis. When the pairing is already decided — an existing build list, a set of
candidates that came out of a screen — that is the wrong tool: a mode expects
cognate regulators and will invent designs nobody asked for. This module takes
the pairs as given and does nothing else.

    >>> plan, primers = design_pairs(                     # doctest: +SKIP
    ...     [("CHI_01", "CusS", "LiaS")],
    ...     seqs, annot=hamp_coords, prefix="MJLo")

Every plan row carries ``product_contains_cds``: the simulated overlap-extension
product checked against the intended coding sequence. **A ``False`` there is a
hard failure, not a warning** — the oligos would build something other than the
chimera you designed.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Iterable, Sequence

from . import assembly, chimera, soe
from .parts import Part

#: ``(chimera_id, sensor_parent_id, kinase_parent_id)``
PairSpec = tuple[str, str, str]


def warning_text(w: object) -> str:
    """Render a :func:`tcschimera.soe.design_assembly` warning as a string.

    That function yields dicts, but :class:`~tcschimera.assembly.LET` rewrites
    its own warnings to strings in place once primers are de-duplicated, so
    anything consuming warnings from both paths has to tolerate either.
    """
    if isinstance(w, str):
        return w
    if isinstance(w, dict):
        return soe.format_warning(w)
    return str(w)


def flag_text(flags: object) -> str:
    """Normalise a chimera's ``flags`` to a single string.

    :attr:`tcschimera.chimera.Chimera.flags` is already a ``";"``-joined string.
    Joining it again character-by-character — ``";".join(ch.flags)`` — turns
    ``"snapped-to-HAMP-motif(+1)"`` into ``"s;n;a;p;..."``, which is both
    unreadable and unparseable downstream. This accepts either form.
    """
    if flags is None:
        return ""
    if isinstance(flags, str):
        return flags
    if isinstance(flags, Iterable):
        return ";".join(str(f) for f in flags)
    return str(flags)


def sk_part_factory(seqs: dict[str, str],
                    annot: dict[str, tuple[int, int]] | None = None,
                    ) -> Callable[[str], Part]:
    """Return ``f(part_id) -> Part`` over ``{id: protein_seq}`` and optional HAMP coords.

    ``annot`` maps a part id to 1-based inclusive ``(hamp_start, hamp_end)``;
    see :mod:`tcschimera.hamp` for recovering it. Parts with no entry are built
    without coordinates, which means their junction is placed heuristically and
    flagged.
    """
    def build(pid: str) -> Part:
        if pid not in seqs:
            raise KeyError(f"no sequence for part {pid!r}; have {len(seqs)} sequences")
        hs, he = (annot or {}).get(pid, (None, None))
        return Part(part_id=pid, role="SK", protein_seq=seqs[pid], accession=pid,
                    hamp_start=hs, hamp_end=he, donor_role="both")
    return build


def junctions(seqs: dict[str, str],
              annot: dict[str, tuple[int, int]] | None = None) -> list[dict]:
    """Map the mid-HAMP junction for every sequence in ``seqs``.

    Returns one row per protein with the junction residue, the flags and the
    annotation actually used — so a run with and without ``annot`` can be
    compared directly. ``junction`` is ``None`` where the mapper refused; that
    is an honest refusal, not a crash, and callers must handle it.

    The flag that matters is ``no-HAMP-Nx(M/L/I/V)-motif-within-Naa``: inspect
    those parents by hand. Unflagged calls are the ones worth trusting.
    """
    from . import crossovers
    part_of = sk_part_factory(seqs, annot)
    rows: list[dict] = []
    for pid, seq in seqs.items():
        hs, he = (annot or {}).get(pid, (None, None))
        m = crossovers.map_sk_crossover(part_of(pid))
        rows.append({"part": pid, "length": len(seq), "junction": m.query_residue,
                     "identity_pct": round(m.identity, 1),
                     "hamp_start": hs, "hamp_end": he,
                     "annotated": hs is not None,
                     "flag": flag_text(m.flag)})
    return rows


@dataclass
class PairResult:
    """Outcome of designing one explicit pair."""

    plan: list[dict]
    primers: list[dict]

    @property
    def failures(self) -> list[dict]:
        """Plan rows whose simulated product does not contain the intended CDS."""
        return [r for r in self.plan if not r["product_contains_cds"]]

    @property
    def ok(self) -> bool:
        return not self.failures


def design_pairs(pairs: Sequence[PairSpec], seqs: dict[str, str],
                 annot: dict[str, tuple[int, int]] | None = None,
                 prefix: str = "P", start_index: int = 1,
                 chassis: dict | None = None, chassis_path: str | Path | None = None,
                 cassette: str | None = None, flank_len: int = 40,
                 anneal_tm: float = 60.0, overlap_tm: float = 48.0) -> PairResult:
    """Design SOE primers for explicit ``(chimera_id, sensor_id, kinase_id)`` triples.

    Parameters
    ----------
    pairs:
        The pairings, already decided. ``sensor_id`` contributes the periplasmic
        domain, both TM helices and HAMP AS1; ``kinase_id`` contributes AS2, the
        DHp and the CA domain.
    seqs:
        ``{part_id: protein_seq}`` covering every id named in ``pairs``.
    annot:
        Optional ``{part_id: (hamp_start, hamp_end)}``. Supply it wherever you
        have it — it is what constrains the junction to the annotated domain.
    prefix, start_index:
        Oligo naming. Numbering runs continuously across all pairs so one order
        sheet comes out of one call.
    chassis / chassis_path:
        A loaded chassis dict, or a path to one. Neither given, the packaged
        **synthetic** chassis is used and its flanks are placeholders.

    Returns
    -------
    :class:`PairResult`, whose ``plan`` has one row per pair and ``primers`` one
    row per oligo. Check ``.ok`` before ordering.
    """
    ch_def = chassis if chassis is not None else assembly.load_chassis(chassis_path)
    group = ch_def["expression_cassettes"]
    cas = group[assembly.resolve_key(group, cassette, "cassette")]
    utr = cas["utr_5p"][-flank_len:] if flank_len else ""
    term = cas["term_3p"][:flank_len] if flank_len else ""

    part_of = sk_part_factory(seqs, annot)
    cache: dict[str, str] = {}
    plan: list[dict] = []
    primer_rows: list[dict] = []
    idx = start_index

    for cid, sensor, kinase in pairs:
        ch = chimera.build_sk_chimera(part_of(sensor), part_of(kinase), cache)
        flags = flag_text(ch.flags)
        if not ch.segments:
            plan.append({"chimera_id": cid, "sensor": sensor, "kinase": kinase,
                         "junction": None, "n_fragments": 0, "cds_len": 0,
                         "protein_len": 0, "product_contains_cds": False,
                         "flags": flags or "unmappable", "warnings": "",
                         "n_primers": 0})
            continue

        frags = assembly.coding_fragments(ch, {})
        prs, warns = soe.design_assembly(frags, prefix=prefix, start_index=idx,
                                         anneal_tm=anneal_tm, overlap_tm=overlap_tm,
                                         flank_5p=utr, flank_3p=term)
        idx += len(prs)
        product = soe.assembled_sequence(frags, prs)
        plan.append({
            "chimera_id": cid, "sensor": sensor, "kinase": kinase,
            "junction": ch.crossover, "n_fragments": len(frags),
            "cds_len": len(ch.cds), "protein_len": len(ch.protein),
            "product_contains_cds": ch.cds in product,
            "flags": flags,
            "warnings": " | ".join(warning_text(w) for w in warns),
            "n_primers": len(prs)})
        for p in prs:
            primer_rows.append({
                "chimera_id": cid, "primer": p.name, "direction": p.direction,
                "fragment": p.fragment, "sequence": p.tail.upper() + p.anneal.upper(),
                "tail_nt": len(p.tail), "anneal_nt": len(p.anneal),
                "length_nt": p.length, "gc_pct": round(p.gc, 1),
                "tm_anneal_C": round(p.tm_anneal, 1), "tm_full_C": round(p.tm_full, 1),
                "notes": p.notes})
    return PairResult(plan, primer_rows)

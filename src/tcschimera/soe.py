"""Junction-driven primer design for splicing-by-overlap-extension / Gibson assembly.

Given an ordered list of fragments, each with the sequence to be amplified and the
template it will be amplified from, the engine grows every annealing region until
it reaches a target nearest-neighbour Tm and every 5' homology arm until the
overlap it forms with the neighbouring fragment reaches a target overlap Tm. It
then screens each oligo for 3'-end self/cross complementarity, hairpins, and
non-unique annealing sites on its own template.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt
from Bio.SeqUtils import gc_fraction

#: nearest-neighbour Tm conditions; dnac1 in nM of the primer, monovalent salt in mM
TM_KW = dict(dnac1=500, dnac2=0, Na=50, saltcorr=5)


def rc(s: str) -> str:
    return str(Seq(s).reverse_complement())


def tm(s: str, **kw) -> float:
    if len(s) < 8:
        return 0.0
    return mt.Tm_NN(Seq(s), **{**TM_KW, **kw})


def gc(s: str) -> float:
    return 100.0 * gc_fraction(s) if s else 0.0


def dimer3(a: str, b: str, n: int = 8) -> int:
    """Longest 3'-end complementarity between the 3' end of ``a`` and any part of ``b``."""
    best = 0
    for k in range(3, n + 1):
        if rc(a[-k:]) in b:
            best = k
    return best


def hairpin3(s: str, stem: int = 5, min_loop: int = 3) -> int:
    """Longest self-complementary stem involving the 3'-terminal ``stem`` nt."""
    best = 0
    for k in range(stem, min(12, len(s) // 2) + 1):
        tail = s[-k:]
        if rc(tail) in s[:len(s) - k - min_loop]:
            best = k
    return best


def occurrences(needle: str, template: str, circular: bool = False) -> int:
    hay = template + template[:len(needle)] if circular else template
    n = 0
    for strand in (hay, rc(hay)):
        i = strand.find(needle)
        while i >= 0:
            n += 1
            i = strand.find(needle, i + 1)
    return n


@dataclass
class Fragment:
    name: str
    seq: str                    # the region to be amplified, 5'->3' as it appears in the product
    template: str               # full template the fragment is amplified from
    circular: bool = False
    kind: str = "insert"        # insert | cassette | backbone
    source: str = ""


@dataclass
class Primer:
    name: str
    fragment: str
    direction: str              # F | R
    tail: str
    anneal: str
    template: str = ""
    tm_anneal: float = 0.0
    tm_full: float = 0.0
    notes: str = ""

    @property
    def seq(self) -> str:
        """5' tail in upper case (not on the template) + annealing region in lower case."""
        return self.tail.upper() + self.anneal.lower()

    @property
    def length(self) -> int:
        return len(self.tail) + len(self.anneal)

    @property
    def gc(self) -> float:
        return gc(self.tail + self.anneal)


def _grow_anneal(seq: str, target_tm: float, lo: int, hi: int, from_5p: bool) -> str:
    """Grow an annealing region from one end of ``seq`` until it reaches ``target_tm``."""
    best = seq[:lo] if from_5p else seq[-lo:]
    for n in range(lo, min(hi, len(seq)) + 1):
        cand = seq[:n] if from_5p else seq[-n:]
        best = cand
        if tm(cand) >= target_tm and cand[-1 if from_5p else 0] in "GC":
            return cand
        if tm(cand) >= target_tm + 3:
            return cand
    return best


def _grow_overlap(donor_tail_source: str, target_tm: float, lo: int, hi: int,
                  from_3p_end: bool) -> str:
    for n in range(lo, min(hi, len(donor_tail_source)) + 1):
        cand = donor_tail_source[-n:] if from_3p_end else donor_tail_source[:n]
        if tm(cand) >= target_tm:
            return cand
    return donor_tail_source[-hi:] if from_3p_end else donor_tail_source[:hi]


def design_assembly(fragments: list[Fragment], prefix: str = "P", start_index: int = 1,
                    anneal_tm: float = 60.0, anneal_min: int = 18, anneal_max: int = 45,
                    overlap_tm: float = 48.0, overlap_min: int = 18, overlap_max: int = 40,
                    flank_5p: str = "", flank_3p: str = "") -> tuple[list[Primer], list[str]]:
    """Design one primer pair per fragment for a linear ordered assembly.

    ``flank_5p`` / ``flank_3p`` are universal amplification handles appended to the
    outermost primers so a single pair can re-amplify any finished template.
    """
    primers: list[Primer] = []
    warn: list[str] = []
    n = len(fragments)
    idx = start_index
    for i, f in enumerate(fragments):
        fwd_anneal = _grow_anneal(f.seq, anneal_tm, anneal_min, anneal_max, from_5p=True)
        rev_anneal = rc(_grow_anneal(f.seq, anneal_tm, anneal_min, anneal_max, from_5p=False))
        if i == 0:
            fwd_tail = flank_5p
        else:
            fwd_tail = _grow_overlap(fragments[i - 1].seq, overlap_tm, overlap_min,
                                     overlap_max, from_3p_end=True)
        if i == n - 1:
            rev_tail = rc(flank_3p) if flank_3p else ""
        else:
            rev_tail = rc(_grow_overlap(fragments[i + 1].seq, overlap_tm, overlap_min,
                                        overlap_max, from_3p_end=False))
        for direction, tail, anneal in (("F", fwd_tail, fwd_anneal), ("R", rev_tail, rev_anneal)):
            p = Primer(f"{prefix}{idx:03d}", f.name, direction, tail, anneal, f.template)
            p.tm_anneal = tm(anneal)
            p.tm_full = tm(tail + anneal)
            notes = []
            occ = occurrences(anneal, f.template, f.circular)
            if occ != 1:
                notes.append(f"annealing site occurs {occ}x on template")
            hp = hairpin3(tail + anneal)
            if hp >= 6:
                notes.append(f"3' hairpin stem {hp} nt")
            p.notes = "; ".join(notes)
            primers.append(p)
            idx += 1

    for i in range(0, len(primers), 2):
        f_, r_ = primers[i], primers[i + 1]
        d = max(dimer3(f_.seq.upper(), r_.seq.upper()), dimer3(r_.seq.upper(), f_.seq.upper()))
        if d >= 6:
            warn.append({"primers": [f_, r_],
                         "message": f"{d} nt 3' complementarity within the pair"})
    lows = [p for p in primers if p.tm_anneal < anneal_tm - 5]
    if lows:
        warn.append({"primers": lows,
                     "message": "annealing Tm below target; use two-step cycling "
                                f"(5 cycles at {min(p.tm_anneal for p in lows):.0f} C, "
                                "then anneal/extend at 68 C)"})
    return primers, warn


def format_warning(w: dict) -> str:
    return f"{'/'.join(p.name for p in w['primers'])}: {w['message']}"


def pairs(fragments: list[Fragment], primers: list[Primer]):
    """Zip fragments with their primer pair. Primers are stored F,R per fragment in order.

    Index pairing is deliberate: after global de-duplication two fragments can share
    an oligo object, so a name-keyed lookup is not safe.
    """
    if len(primers) != 2 * len(fragments):
        raise ValueError(f"expected {2*len(fragments)} primers, got {len(primers)}")
    return [(f, primers[2 * i], primers[2 * i + 1]) for i, f in enumerate(fragments)]


def overlap_report(fragments: list[Fragment], primers: list[Primer]) -> list[dict]:
    """Per-junction summary: overlap sequence, length and Tm."""
    pr = pairs(fragments, primers)
    rows = []
    for i in range(len(fragments) - 1):
        ov = pr[i + 1][1].tail
        rows.append({"junction": f"{fragments[i].name} | {fragments[i+1].name}",
                     "overlap_nt": len(ov), "overlap_tm": round(tm(ov), 1),
                     "overlap_gc": round(gc(ov), 1), "overlap_seq": ov})
    return rows


def product_size(fragments: list[Fragment], primers: list[Primer]) -> dict:
    return {f.name: len(F.tail) + len(f.seq) + len(R.tail)
            for f, F, R in pairs(fragments, primers)}


def assembled_sequence(fragments: list[Fragment], primers: list[Primer]) -> str:
    """Sequence of the spliced product, including the outer universal handles."""
    pr = pairs(fragments, primers)
    return pr[0][1].tail + "".join(f.seq for f in fragments) + rc(pr[-1][2].tail)

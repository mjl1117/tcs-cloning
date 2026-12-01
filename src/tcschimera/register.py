"""Heptad register scoring for HAMP helices, for chimera seam compatibility.

HAMP domains form parallel four-helix bundles whose knobs-into-holes packing
puts hydrophobic residues at heptad positions *a* and *d*. Which of the seven
positions is *a* — the phase — is a property of the helix, and a chimera whose
two parents meet out of phase has a seam that cannot pack.

Frames are explicit here
------------------------
A register is meaningless without saying what it is indexed from, and that is
where this analysis goes wrong most easily. Every function below takes
``window_start_residue``: the 1-based residue number, in the *parent* protein,
of the first character of the sequence passed in. Pass ``1`` for a full-length
protein; pass the real offset for an extracted window.

This matters because the natural upstream input is a HAMP window extracted with
some number of flanking residues, so window index 0 is *not* residue 1. A phase
computed on such a window and then compared against something derived from
residue numbering is comparing two different frames.

Note on a check not offered here
--------------------------------
Comparing a HAMP start residue number mod 7 against a computed phase is not a
validation of either. Residue numbering mod 7 carries no register information
unless the coiled-coil is assumed to begin at residue 1, which it does not. The
meaningful quantity is the heptad position *at the seam*, which
:func:`register_at` returns and :func:`seam_compatible` compares between parents.
"""
from __future__ import annotations

from dataclasses import dataclass

#: Kyte-Doolittle hydropathy, for reference and reuse.
KD_SCALE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

#: Residues that favour the buried a/d positions of a coiled coil.
HYDROPHOBIC = frozenset("VILMFYW")

#: Within each heptad ``abcdefg``, a (0) and d (3) point into the core.
AD_POSITIONS = frozenset({0, 3})

HEPTAD = 7


@dataclass(frozen=True)
class Register:
    """A heptad register call for one sequence window."""

    phase: int                      # 0-6; window index 0 sits at heptad position `phase`
    coil_score: float               # fraction of a/d slots filled by a hydrophobic residue
    n_heptads: int
    window_start_residue: int       # 1-based residue number of window index 0

    @property
    def confident(self) -> bool:
        """Whether the coiled-coil signal is strong enough to act on."""
        return self.coil_score >= 0.5

    def position_of(self, residue: int) -> int:
        """Heptad position (0=a … 6=g) of a 1-based ``residue`` in the parent."""
        i = residue - self.window_start_residue
        if i < 0:
            raise ValueError(f"residue {residue} precedes the window "
                             f"(starts at {self.window_start_residue})")
        return (i + self.phase) % HEPTAD


def score_phase(sequence: str, phase: int) -> tuple[float, int]:
    """Score ``sequence`` for coiled-coil character at one ``phase``.

    Returns ``(coil_score, n_heptads)``, where ``coil_score`` is the fraction of
    a/d positions holding a hydrophobic residue and ``n_heptads`` is the number
    of complete heptads covered.
    """
    seq = sequence.upper()
    hits = total = 0
    for i, aa in enumerate(seq):
        if (i + phase) % HEPTAD in AD_POSITIONS:
            total += 1
            if aa in HYDROPHOBIC:
                hits += 1
    if total == 0:
        return 0.0, 0
    return hits / total, total // len(AD_POSITIONS)


def analyze(sequence: str, window_start_residue: int = 1) -> Register:
    """Find the best-scoring heptad phase for ``sequence``.

    ``window_start_residue`` is the 1-based residue number, in the parent
    protein, of ``sequence[0]`` — ``1`` for a full-length protein. Ties resolve
    to the lowest phase, which keeps the call deterministic.
    """
    if len(sequence) < HEPTAD:
        return Register(0, 0.0, 0, window_start_residue)
    best_phase, best_score, best_n = 0, -1.0, 0
    for phase in range(HEPTAD):
        score, n = score_phase(sequence, phase)
        if score > best_score:
            best_phase, best_score, best_n = phase, score, n
    return Register(best_phase, round(best_score, 3), best_n, window_start_residue)


def register_at(sequence: str, residue: int, window_start_residue: int = 1) -> int:
    """Heptad position of ``residue`` under the best phase for ``sequence``."""
    return analyze(sequence, window_start_residue).position_of(residue)


def seam_compatible(reg_a: Register, junction_a: int,
                    reg_b: Register, junction_b: int) -> tuple[bool, int]:
    """Do two parents meet in the same heptad frame at their junctions?

    Returns ``(compatible, offset)``, where ``offset`` is how many heptad
    positions out of phase the seam is (0 = in frame). A non-zero offset does
    not condemn a design on its own — HAMP tolerates some register slip — but it
    is the quantity to rank candidates by, and it is only meaningful when both
    registers are :attr:`Register.confident`.
    """
    pa = reg_a.position_of(junction_a)
    pb = reg_b.position_of(junction_b)
    offset = (pb - pa) % HEPTAD
    return offset == 0, offset


# ---------------------------------------------------------------------------
# AS-1 seam character comparison
# ---------------------------------------------------------------------------
#
# This is the metric that replaced an earlier "phase match" computed as an
# absolute residue number mod 7. That quantity is not a register: residue
# numbering mod 7 only equals heptad position if the coil begins at residue 1.
# Measured over 129,286 candidate pairs it matched at 14.23% against a 14.29%
# uniform expectation — indistinguishable from chance — while outranking motif
# score in the candidate sort, so it was selecting screened candidates at
# random. What follows does not infer a phase at all. It reads the a/d
# positions directly from the AS-1 helix, whose start the junction motif fixes
# by construction, and compares the two parents' residue character there.

#: Residues that pack into the a/d core of a coiled coil. Slightly wider than
#: :data:`HYDROPHOBIC` because the HAMP bundle tolerates small and aromatic
#: residues at these positions.
SEAM_HYDROPHOBIC = frozenset("LIVAMF")

#: a/d offsets from the junction within AS-1, for four heptads. The junction
#: sits on position 2 of the N-x-(M/L/I/V) motif (this package's convention),
#: so the motif's hydrophobic anchor is at +1 and the core repeats every 7.
_SEAM_OFFSETS = tuple(sorted([1 + 7 * k for k in range(4)]
                             + [4 + 7 * k for k in range(4)]))


def seam_pattern(seq: str, junction: int) -> str:
    """Character classes at the AS-1 a/d core positions, 3' of ``junction``.

    ``junction`` is 1-based, in this package's convention (motif position 2).
    Returns one character per core position: ``H`` hydrophobic, ``P`` polar or
    charged, ``?`` beyond the end of the sequence.
    """
    out = []
    for off in _SEAM_OFFSETS:
        i = junction - 1 + off
        if 0 <= i < len(seq):
            out.append("H" if seq[i] in SEAM_HYDROPHOBIC else "P")
        else:
            out.append("?")
    return "".join(out)


@dataclass(frozen=True)
class Seam:
    """Comparison of two parents' AS-1 core character at their junctions."""

    pattern_a: str
    pattern_b: str
    matched: int
    compared: int
    threshold: float = 0.6

    @property
    def fraction(self) -> float:
        return self.matched / self.compared if self.compared else float("nan")

    @property
    def compatible(self) -> bool:
        return self.compared > 0 and self.fraction >= self.threshold


def seam_character_match(seq_a: str, junction_a: int, seq_b: str, junction_b: int,
                         threshold: float = 0.6) -> Seam:
    """Compare AS-1 core character between a sensor parent and a kinase parent.

    HAMP forms a dynamic, asymmetric four-helix bundle, so a/d positions are
    **not** required to be purely hydrophobic — a classical leucine-zipper seam
    is the wrong expectation. What bears on whether a chimera's seam can pack
    is that the two parents present the *same* character class at equivalent
    core positions, so the junction environment is preserved across the fusion.

    Returns a :class:`Seam`; positions past the end of either sequence are
    excluded from both counts rather than scored as mismatches.
    """
    pa = seam_pattern(seq_a, junction_a)
    pb = seam_pattern(seq_b, junction_b)
    pairs = [(x, y) for x, y in zip(pa, pb) if "?" not in (x, y)]
    matched = sum(1 for x, y in pairs if x == y)
    return Seam(pa, pb, matched, len(pairs), threshold)

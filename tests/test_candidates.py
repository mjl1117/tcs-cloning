"""Candidate finding, and the two defects that porting it surfaced.

The important tests here are the ones that pin *why* the ported code was
changed: the junction caller must be the alignment transfer, not the forward
motif scan, and no ranking tier may be a mod-7 phase.
"""
from __future__ import annotations

import pytest

from tcschimera import candidates, crossovers, register


# ---------------------------------------------------- junction calling

def test_narx_junction_is_the_published_boundary(sk_seqs, sk_annot):
    J = candidates.call_junctions(sk_seqs, sk_annot)
    assert J["NarX"].junction == 218
    assert J["NarX"].clean


def test_call_junctions_agrees_with_the_mapper_everywhere(sk_seqs, sk_annot):
    """One junction convention, one caller. If these ever diverge, the screen
    and the build are designing different constructs."""
    from tcschimera.parts import Part
    J = candidates.call_junctions(sk_seqs, sk_annot)
    for pid, j in J.items():
        hs, he = sk_annot.get(pid, (None, None))
        m = crossovers.map_sk_crossover(
            Part(part_id=pid, role="SK", protein_seq=sk_seqs[pid],
                 hamp_start=hs, hamp_end=he, donor_role="both"))
        assert j.junction == m.query_residue, pid


def test_motif_scan_disagrees_with_the_mapper_on_lias(sk_seqs, sk_annot):
    """Regression for the reason call_junctions does not use the motif scan.

    The AS-1 junction sits ~40 residues into HAMP, so the first motif in a
    forward window from hamp_start can land at the TM2/AS1 boundary instead.
    On LiaS that is a 41-residue error. If this assertion ever fails, re-check
    whether the cheap scan has become safe to use.
    """
    hs = sk_annot["LiaS"][0]
    scan = candidates.motif_junction(sk_seqs["LiaS"], hs)
    mapped = candidates.call_junctions(sk_seqs, sk_annot)["LiaS"].junction
    assert scan == 75
    assert mapped == 116
    assert abs(mapped - scan) == 41


def test_motif_scan_and_mapper_agree_where_they_should(sk_seqs, sk_annot):
    """They coincide on most parents; LiaS is the exception, not the rule."""
    J = candidates.call_junctions(sk_seqs, sk_annot)
    agree = sum(1 for pid, j in J.items()
                if candidates.motif_junction(sk_seqs[pid], sk_annot[pid][0]) == j.junction)
    assert agree >= 4


def test_mapper_refusals_are_omitted_not_guessed(sk_seqs):
    J = candidates.call_junctions(sk_seqs, annot=None)
    for j in J.values():
        assert isinstance(j.junction, int) and j.junction > 0


def test_require_clean_drops_flagged_calls(sk_seqs, sk_annot):
    allj = candidates.call_junctions(sk_seqs, sk_annot)
    clean = candidates.call_junctions(sk_seqs, sk_annot, require_clean=True)
    assert len(clean) < len(allj)
    assert all(j.clean for j in clean.values())


def test_annot_accepts_a_bare_hamp_start(sk_seqs, sk_annot):
    bare = {k: v[0] for k, v in sk_annot.items()}
    assert candidates.call_junctions(sk_seqs, bare)["NarX"].junction == 218


def test_junction_windows_are_sized_and_padded(sk_seqs, sk_annot):
    J = candidates.call_junctions(sk_seqs, sk_annot, window=25)
    for j in J.values():
        assert len(j.window) <= 25 + 25 + 5
        assert j.sensor == sk_seqs[j.part_id][:j.junction - 1]


# ---------------------------------------------------- motif scoring

def test_motif_score_on_a_perfect_signature():
    # N-x-M-L-L placed so that position 2 of the motif is the junction
    seq = "AAAA" + "NQMLL" + "AAAA"
    assert candidates.motif_score(seq, 6) == 5


def test_motif_score_penalises_acidic_position_2():
    assert candidates.motif_score("AAAA" + "NEMLL" + "AAAA", 6) == 4


def test_motif_score_range(sk_seqs, sk_annot):
    J = candidates.call_junctions(sk_seqs, sk_annot)
    for j in J.values():
        assert 0 <= j.score <= 5


# ---------------------------------------------------- identity

def test_pct_identity_identical_and_disjoint():
    assert candidates.pct_identity("ACDEFGHIKL", "ACDEFGHIKL") == 100.0
    assert candidates.pct_identity("AAAAAAAAAA", "WWWWWWWWWW") < 20.0


def test_pct_identity_empty_is_zero():
    assert candidates.pct_identity("", "ACDE") == 0.0


def test_pct_identity_does_not_parse_printed_alignments():
    """The earlier implementation read the str() of an alignment, which depends
    on a display format that changes between biopython releases. Identity must
    come from the aligned sequences themselves."""
    import inspect
    src = inspect.getsource(candidates.pct_identity)
    assert "str(aln)" not in src
    assert "aln[0]" in src and "aln[1]" in src


# ---------------------------------------------------- pairing and ranking

def test_find_pairs_requires_sensor_divergence(sk_seqs, sk_annot):
    J = candidates.call_junctions(sk_seqs, sk_annot)
    pairs = candidates.find_pairs(sk_seqs, J, identity_threshold=15.0)
    for p in pairs:
        assert p.sensor_identity < p.junction_identity


def test_find_pairs_can_drop_the_divergence_requirement(sk_seqs, sk_annot):
    J = candidates.call_junctions(sk_seqs, sk_annot)
    strict = candidates.find_pairs(sk_seqs, J, identity_threshold=15.0)
    loose = candidates.find_pairs(sk_seqs, J, identity_threshold=15.0,
                                  require_sensor_divergence=False)
    assert len(loose) >= len(strict)


def test_threshold_monotonicity(sk_seqs, sk_annot):
    J = candidates.call_junctions(sk_seqs, sk_annot)
    lo = candidates.find_pairs(sk_seqs, J, identity_threshold=10.0)
    hi = candidates.find_pairs(sk_seqs, J, identity_threshold=30.0)
    assert len(lo) >= len(hi)


def test_pairs_are_unordered_and_unique(sk_seqs, sk_annot):
    J = candidates.call_junctions(sk_seqs, sk_annot)
    pairs = candidates.find_pairs(sk_seqs, J, identity_threshold=10.0)
    seen = {frozenset((p.acceptor, p.donor)) for p in pairs}
    assert len(seen) == len(pairs)


def test_no_mod_7_arithmetic_in_the_executable_code():
    """Regression. phase_match was an absolute residue number mod 7, measured
    at 14.23% over 129,286 pairs against a 14.29% chance expectation, and it
    outranked motif score — so it was selecting screened candidates at random.

    Asserted over the AST, not the text: the module docstring discusses the
    removal and necessarily contains the expression it is warning about.
    """
    import ast
    import inspect
    tree = ast.parse(inspect.getsource(candidates))
    offenders = [
        node for node in ast.walk(tree)
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mod)
        and isinstance(node.right, ast.Constant) and node.right.value == 7
    ]
    assert not offenders, f"{len(offenders)} mod-7 expression(s) reintroduced"


def test_phase_match_is_not_a_reported_field():
    """It must not come back as a Pair field or an output column."""
    assert "phase_match" not in candidates.Pair.__dataclass_fields__
    assert not any("phase" in f for f in candidates.Pair.__dataclass_fields__)


def test_rank_orders_by_seam_then_motif_then_identity():
    mk = lambda seam, motif, jid: candidates.Pair(
        acceptor="a", donor="b", junction_acceptor=1, junction_donor=1,
        junction_identity=jid, sensor_identity=0.0, motif_score=motif,
        seam_fraction=1.0, seam_compatible=seam)
    worst, mid, best = mk(False, 10, 99.0), mk(True, 2, 10.0), mk(True, 9, 50.0)
    assert candidates.rank([worst, mid, best]) == [best, mid, worst]


def test_pair_as_dict_is_serialisable(sk_seqs, sk_annot):
    J = candidates.call_junctions(sk_seqs, sk_annot)
    pairs = candidates.find_pairs(sk_seqs, J, identity_threshold=10.0)
    assert pairs
    d = pairs[0].as_dict()
    assert set(d) >= {"acceptor", "donor", "junction_identity", "motif_score",
                      "seam_compatible", "seam_fraction"}
    assert "phase_match" not in d

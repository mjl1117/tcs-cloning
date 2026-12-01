"""Scoring junction calls against a project's own convention.

Junction inference is tested against synthetic chimeras built to a known
boundary, so the expected answer is arithmetic rather than a judgement.

Note on the skipped scoring tests: :func:`tcschimera.concordance.is_concordant`
raises until the tolerance policy is chosen. That is deliberate — a default
tolerance would silently set every number in the report — so the end-to-end
scoring tests are marked xfail and become live the moment the policy lands.
"""
from __future__ import annotations

import pytest

from tcschimera import concordance

def _pseudo_protein(seed: int, n: int) -> str:
    """Deterministic non-repeating test protein.

    Periodic sequences are unusable here: a repeating parent makes the chimera's
    suffix occur at several positions, which `infer_junction` correctly refuses
    as ambiguous rather than guessing. Real proteins are not periodic.
    """
    import random
    rng = random.Random(seed)
    return "M" + "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(n - 1))


SENSOR = _pseudo_protein(11, 160)
KINASE = _pseudo_protein(22, 160)


def build_inclusive(j_sensor: int, j_kinase: int) -> str:
    """Chimera under this package's convention: sensor 1..J, kinase J+1..end."""
    return SENSOR[:j_sensor] + KINASE[j_kinase:]


def build_exclusive(j: int) -> str:
    """Chimera under the other convention: sensor 1..J-1, kinase J..end."""
    return SENSOR[:j - 1] + KINASE[j - 1:]


def test_infer_recovers_a_known_inclusive_boundary():
    chim = build_inclusive(40, 55)
    inf = concordance.infer_junction("C1", chim, SENSOR, KINASE)
    assert inf.resolved
    assert inf.j_sensor == 40
    assert inf.j_kinase == 55


def test_infer_roundtrips_over_many_boundaries():
    for j_s in range(20, 100, 7):
        inf = concordance.infer_junction("C", build_inclusive(j_s, j_s), SENSOR, KINASE)
        assert (inf.j_sensor, inf.j_kinase) == (j_s, j_s), j_s


def test_exclusive_convention_shows_up_as_a_constant_offset():
    """A project cutting before the junction residue differs by exactly one."""
    inferred = []
    for j in range(30, 90, 6):
        inf = concordance.infer_junction("C", build_exclusive(j), SENSOR, KINASE)
        inferred.append(concordance.Inferred("C", "S", "K", inf.j_sensor, inf.j_kinase))
    # The package would predict j; the project's chimera shows j-1.
    predicted = {"S": 60}
    only_60 = [i for i in inferred if i.j_sensor == 59]
    assert only_60, "expected a chimera built at j=60 under the exclusive convention"
    offset, dist = concordance.detect_offset(only_60, predicted)
    assert offset == 1, dist


def test_detect_offset_is_zero_for_matching_conventions():
    inferred = [concordance.Inferred("C", "S", "K", 60, 60)]
    offset, _ = concordance.detect_offset(inferred, {"S": 60})
    assert offset == 0


def test_detect_offset_reports_the_distribution():
    inferred = [concordance.Inferred(f"C{i}", "S", "K", 60, 60) for i in range(3)]
    inferred.append(concordance.Inferred("C9", "S", "K", 58, 58))
    offset, dist = concordance.detect_offset(inferred, {"S": 60})
    assert offset == 0
    assert dist[2] == 1, "a disagreeing pair must still appear in the distribution"


def test_detect_offset_empty_input():
    offset, dist = concordance.detect_offset([], {})
    assert offset == 0 and not dist


# ---------------------------------------------------------- inference refusals

def test_chimera_not_starting_with_sensor_is_refused():
    inf = concordance.infer_junction("C", "QQQQQQ" + KINASE[20:], SENSOR, KINASE)
    assert not inf.resolved
    assert "does not start with the sensor" in inf.note


def test_suffix_absent_from_kinase_is_refused():
    inf = concordance.infer_junction("C", SENSOR[:40] + "QQQQQQQQQQ", SENSOR, KINASE)
    assert not inf.resolved
    assert "not found in the kinase parent" in inf.note


def test_chimera_identical_to_sensor_is_refused():
    inf = concordance.infer_junction("C", SENSOR, SENSOR, KINASE)
    assert not inf.resolved


def test_empty_sequence_is_refused():
    assert not concordance.infer_junction("C", "", SENSOR, KINASE).resolved


def test_ambiguity_is_reported_when_the_seam_is_underdetermined():
    """Where the parents agree across the boundary, sequence alone cannot place
    it, and a nominal 1-residue disagreement is not evidence of a wrong call.

    Here both parents carry Z at the seam, so the splits (6, 5) and (7, 6)
    produce byte-identical chimeras. The inference reports one of them and
    flags the slack rather than pretending the boundary is determined.
    """
    sensor = "MAAAAAZBBBB"
    kinase = "QQQQQZCCCC"
    chim = sensor[:6] + kinase[5:]          # "MAAAAA" + "ZCCCC"
    assert chim == sensor[:7] + kinase[6:]  # the other split is indistinguishable
    inf = concordance.infer_junction("C", chim, sensor, kinase)
    assert inf.resolved
    assert inf.ambiguity >= 1, inf


def test_no_ambiguity_when_the_seam_is_determined():
    """A clean seam must report zero slack, or the measure is useless."""
    inf = concordance.infer_junction("C", build_inclusive(40, 55), SENSOR, KINASE)
    assert inf.resolved
    assert inf.ambiguity == 0, inf


# ------------------------------------------------------------------- report

def test_report_summary_renders():
    rep = concordance.Report(arm="annotated", n_pairs=10, placed=18, concordant=16,
                             flagged_error=1, silent_error=1, unplaced=2,
                             chimeras_reconstructed=8)
    s = rep.summary()
    assert "annotated" in s and "silent errors 1" in s


def test_silent_error_rate_is_over_placed_calls():
    rep = concordance.Report(arm="x", placed=20, silent_error=2)
    assert rep.silent_error_rate == pytest.approx(0.1)


def test_silent_error_rate_handles_zero_placed():
    assert concordance.Report(arm="x").silent_error_rate == 0.0


# ------------------------------------------------- pending the policy decision

def test_is_concordant_refuses_until_the_policy_is_chosen():
    """Documents current state: scoring will not silently pick a tolerance."""
    with pytest.raises(NotImplementedError, match="tolerance policy"):
        concordance.is_concordant(218, 218)


@pytest.mark.xfail(raises=NotImplementedError, strict=True,
                   reason="is_concordant tolerance policy not yet chosen")
def test_score_end_to_end(sk_seqs):
    manifest = [{"chimera_id": "C1", "sensor": "CusS", "kinase": "LiaS",
                 "chimera_seq": sk_seqs["CusS"][:250] + sk_seqs["LiaS"][116:]}]
    rep = concordance.score(manifest, sk_seqs, annot=None)
    assert rep.n_pairs == 1
    assert rep.concordant + rep.flagged_error + rep.silent_error + rep.unplaced == 2

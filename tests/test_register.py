"""Heptad register, with the frame made explicit.

The bug these tests guard against is a frame error, not an arithmetic one: a
phase computed over an extracted window is not comparable to anything derived
from residue numbering in the parent protein.
"""
from __future__ import annotations

import pytest

from tcschimera import register


def test_perfect_coil_scores_one():
    # a and d positions (index 0 and 3 of each heptad) filled with Leu
    seq = "LEELEEE" * 4
    reg = register.analyze(seq)
    assert reg.phase == 0
    assert reg.coil_score == 1.0
    assert reg.confident


def test_phase_shift_is_detected():
    """Insert one residue and the detected phase must move by one."""
    base = "LEELEEE" * 4
    shifted = "E" + base
    assert register.analyze(shifted).phase == (register.HEPTAD - 1) % register.HEPTAD


def test_no_coil_signal_scores_low():
    reg = register.analyze("EEEEEEE" * 4)
    assert reg.coil_score == 0.0
    assert not reg.confident


def test_short_sequence_is_not_called():
    reg = register.analyze("LEE")
    assert reg.n_heptads == 0 and reg.coil_score == 0.0


def test_window_start_residue_shifts_the_frame():
    """The core of the fix: identical sequence, different window offset, the
    heptad position of a given *residue number* must differ accordingly."""
    seq = "LEELEEE" * 4
    at_1 = register.analyze(seq, window_start_residue=1)
    at_101 = register.analyze(seq, window_start_residue=101)
    # Same sequence, so the same phase...
    assert at_1.phase == at_101.phase
    # ...but a residue NUMBER maps to a different heptad position in each frame.
    # Window index 0 is residue 1 in one frame and residue 101 in the other.
    assert at_1.position_of(1) == at_101.position_of(101)
    assert at_1.position_of(5) == at_101.position_of(105)
    # Equal residue numbers must NOT agree, or the frame is being ignored.
    assert at_1.position_of(102) != at_101.position_of(102)


def test_position_of_rejects_residue_before_window():
    reg = register.analyze("LEELEEE" * 4, window_start_residue=100)
    with pytest.raises(ValueError, match="precedes the window"):
        reg.position_of(50)


def test_position_of_is_consistent_with_phase():
    seq = "LEELEEE" * 4
    reg = register.analyze(seq, window_start_residue=30)
    for offset in range(10):
        assert reg.position_of(30 + offset) == (offset + reg.phase) % register.HEPTAD


def test_register_at_matches_analyze():
    seq = "LEELEEE" * 4
    assert register.register_at(seq, 5, 1) == register.analyze(seq, 1).position_of(5)


def test_seam_in_frame():
    a = register.analyze("LEELEEE" * 4, window_start_residue=1)
    b = register.analyze("LEELEEE" * 4, window_start_residue=1)
    compatible, offset = register.seam_compatible(a, 8, b, 8)
    assert compatible and offset == 0


def test_seam_out_of_frame_reports_the_offset():
    a = register.analyze("LEELEEE" * 4, window_start_residue=1)
    b = register.analyze("LEELEEE" * 4, window_start_residue=1)
    compatible, offset = register.seam_compatible(a, 8, b, 10)
    assert not compatible
    assert offset == 2


def test_offset_is_modular():
    a = register.analyze("LEELEEE" * 4, window_start_residue=1)
    _, offset = register.seam_compatible(a, 1, a, 1 + register.HEPTAD)
    assert offset == 0, "a full heptad apart is the same register"


def test_kd_scale_is_complete():
    assert len(register.KD_SCALE) == 20
    assert register.HYDROPHOBIC <= set(register.KD_SCALE)


# ---------------------------------------------------------------------------
# AS-1 seam character comparison (the replacement for the mod-7 phase metric)
# ---------------------------------------------------------------------------

def test_seam_pattern_reads_ad_positions():
    # junction at 1; a/d offsets are +1,+4,+8,+11,+15,+18,+22,+25
    seq = "X" + "L" * 40          # everything hydrophobic
    assert set(register.seam_pattern(seq, 1)) == {"H"}


def test_seam_pattern_marks_polar_positions():
    seq = "X" + "E" * 40
    assert set(register.seam_pattern(seq, 1)) == {"P"}


def test_seam_pattern_marks_missing_positions():
    assert "?" in register.seam_pattern("XLLL", 1)


def test_identical_parents_have_a_compatible_seam():
    seq = "M" + "LEEVKKA" * 6
    s = register.seam_character_match(seq, 2, seq, 2)
    assert s.compatible and s.fraction == 1.0
    assert s.pattern_a == s.pattern_b


def test_opposite_character_parents_are_incompatible():
    hydro = "M" + "L" * 40
    polar = "M" + "E" * 40
    s = register.seam_character_match(hydro, 2, polar, 2)
    assert not s.compatible
    assert s.fraction == 0.0


def test_seam_excludes_missing_positions_from_both_counts():
    s = register.seam_character_match("MLLL", 2, "MLLL", 2)
    assert s.compared < len(register._SEAM_OFFSETS)
    assert s.matched <= s.compared


def test_seam_threshold_is_honoured():
    hydro = "M" + "L" * 40
    polar = "M" + "E" * 40
    lenient = register.seam_character_match(hydro, 2, polar, 2, threshold=0.0)
    assert lenient.compatible


def test_seam_fraction_nan_when_nothing_comparable():
    s = register.seam_character_match("M", 1, "M", 1)
    assert s.compared == 0
    assert not s.compatible


def test_register_module_has_no_absolute_position_mod_7():
    """Regression: residue number mod 7 is not a heptad register. Only offsets
    within a helix may be taken mod 7, which score_phase and position_of do."""
    import inspect
    src = inspect.getsource(register)
    assert "hamp_start % 7" not in src
    assert "junction % 7" not in src

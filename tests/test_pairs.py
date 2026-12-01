"""Explicit-pair design, and the regressions that bit this code before."""
from __future__ import annotations

import pytest

from tcschimera import pairs


# ------------------------------------------------------------- flag handling

def test_flag_text_does_not_explode_a_string():
    """Regression. `";".join(ch.flags)` on an already-joined string splits it
    character by character, turning one flag into dozens of garbage tokens and
    making the flags column unparseable. Chimera.flags is a string."""
    assert pairs.flag_text("snapped-to-HAMP-motif(+1)") == "snapped-to-HAMP-motif(+1)"
    assert ";" not in pairs.flag_text("abc")


def test_flag_text_joins_a_real_sequence():
    assert pairs.flag_text(["a", "b"]) == "a;b"


def test_flag_text_handles_empty_and_none():
    assert pairs.flag_text("") == ""
    assert pairs.flag_text(None) == ""


def test_warning_text_accepts_both_shapes():
    """design_assembly yields dicts; LET rewrites its warnings to strings."""
    assert pairs.warning_text("already a string") == "already a string"


# -------------------------------------------------------------- part factory

def test_part_factory_applies_annotations(sk_seqs, sk_annot):
    build = pairs.sk_part_factory(sk_seqs, sk_annot)
    p = build("CusS")
    assert p.role == "SK"
    assert (p.hamp_start, p.hamp_end) == sk_annot["CusS"]


def test_part_factory_tolerates_missing_annotation(sk_seqs):
    build = pairs.sk_part_factory(sk_seqs, {})
    p = build("CusS")
    assert p.hamp_start is None and p.hamp_end is None


def test_part_factory_rejects_unknown_id(sk_seqs):
    build = pairs.sk_part_factory(sk_seqs, {})
    with pytest.raises(KeyError, match="no sequence for part"):
        build("NOT_A_PART")


# ------------------------------------------------------------------ junctions

def test_junctions_reports_one_row_per_sequence(sk_seqs, sk_annot):
    rows = pairs.junctions(sk_seqs, sk_annot)
    assert len(rows) == len(sk_seqs)
    assert {r["part"] for r in rows} == set(sk_seqs)


def test_junctions_marks_whether_annotation_was_used(sk_seqs, sk_annot):
    rows = {r["part"]: r for r in pairs.junctions(sk_seqs, sk_annot)}
    assert rows["CusS"]["annotated"] is True
    bare = {r["part"]: r for r in pairs.junctions(sk_seqs)}
    assert bare["CusS"]["annotated"] is False


def test_narx_junction_is_218_through_the_pairs_api(sk_seqs, sk_annot):
    rows = {r["part"]: r for r in pairs.junctions(sk_seqs, sk_annot)}
    assert rows["NarX"]["junction"] == 218
    assert rows["NarX"]["flag"] == ""


# -------------------------------------------------------------- design_pairs

PAIRS = [("CHI_CusS_LiaS", "CusS", "LiaS"), ("CHI_NarX_YdfH", "NarX", "YdfH")]


@pytest.fixture(scope="module")
def result(sk_seqs_mod, annot_mod):
    return pairs.design_pairs(PAIRS, sk_seqs_mod, annot=annot_mod, prefix="T")


@pytest.fixture(scope="module")
def sk_seqs_mod(request):
    from tcschimera import parts
    from .conftest import PARTS_CSV
    plist, _ = parts.load_parts(PARTS_CSV)
    return {p.part_id: p.protein_seq for p in plist if p.role == "SK"}


@pytest.fixture(scope="module")
def annot_mod():
    from tcschimera import parts
    from .conftest import PARTS_CSV
    plist, _ = parts.load_parts(PARTS_CSV)
    return {p.part_id: (p.hamp_start, p.hamp_end)
            for p in plist if p.role == "SK" and p.hamp_start and p.hamp_end}


def test_product_contains_the_intended_cds(result):
    """The hard gate. A False here means the oligos build something else."""
    assert result.ok, result.failures
    assert all(r["product_contains_cds"] for r in result.plan)


def test_one_row_per_pair(result):
    assert len(result.plan) == len(PAIRS)
    assert [r["chimera_id"] for r in result.plan] == [p[0] for p in PAIRS]


def test_four_primers_per_two_fragment_chimera(result):
    for r in result.plan:
        assert r["n_fragments"] == 2
        assert r["n_primers"] == 4
    assert len(result.primers) == 4 * len(PAIRS)


def test_primer_numbering_is_continuous_across_pairs(result):
    names = [p["primer"] for p in result.primers]
    assert names == [f"T{i:03d}" for i in range(1, len(names) + 1)]


def test_annealing_tm_near_target(result):
    for p in result.primers:
        assert 54.0 <= p["tm_anneal_C"] <= 68.0, p


def test_primer_sequences_are_dna(result):
    for p in result.primers:
        assert set(p["sequence"]) <= set("ACGT"), p["primer"]
        assert p["tail_nt"] + p["anneal_nt"] == p["length_nt"]


def test_protein_length_matches_cds(result):
    for r in result.plan:
        assert r["cds_len"] == r["protein_len"] * 3


def test_flags_column_is_not_character_exploded(result):
    """Companion to test_flag_text_does_not_explode_a_string, end to end."""
    for r in result.plan:
        assert ";;" not in r["flags"]
        for token in filter(None, r["flags"].split(";")):
            assert len(token) > 1, r["flags"]


def test_custom_start_index(sk_seqs_mod, annot_mod):
    res = pairs.design_pairs(PAIRS[:1], sk_seqs_mod, annot=annot_mod,
                             prefix="LAB", start_index=36)
    assert res.primers[0]["primer"] == "LAB036"


def test_unknown_parent_raises(sk_seqs_mod):
    with pytest.raises(KeyError):
        pairs.design_pairs([("X", "NOPE", "LiaS")], sk_seqs_mod)

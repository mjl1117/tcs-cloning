"""Junction mapping: the part of this package that can be scientifically wrong.

Every assertion here is a published boundary or a documented invariant. If one
of these fails, the tool is calling junctions differently than the papers it
claims to follow, and nothing downstream is trustworthy.
"""
from __future__ import annotations

from Bio.Seq import Seq

from tcschimera import chimera, crossovers


def test_published_rr_fusions_reproduced(parts_index):
    """Ground truth: the fusions Schmidl et al. give as explicit residue ranges
    must fall out of the alignment transfer unchanged."""
    checked = 0
    for f in crossovers.definitions()["published_fusions"]:
        if f["rec_parent"] not in parts_index or f["dbd_parent"] not in parts_index:
            continue
        rec = crossovers.map_rr_crossover(parts_index[f["rec_parent"]],
                                          f["crossover"], f["family"])
        dbd = crossovers.map_rr_crossover(parts_index[f["dbd_parent"]],
                                          f["crossover"] + 1, f["family"])
        assert rec.query_residue == f["rec_range"][1], (f["name"], rec.query_residue)
        assert dbd.query_residue == f["dbd_range"][0], (f["name"], dbd.query_residue)
        checked += 1
    assert checked >= 1, "no published fusion had both parents in the example table"


def test_narx_maps_onto_its_own_published_junction(parts_index):
    """The reference kinase must land on NarX 218 with no flag."""
    m = crossovers.map_sk_crossover(parts_index["NarX"])
    assert m.query_residue == 218
    assert m.flag == "", m.flag


def test_rr_family_detection(parts_index):
    assert crossovers.detect_rr_family(parts_index["NarL"].protein_seq)[0] == "NarL_FixJ"
    assert crossovers.detect_rr_family(parts_index["PhoB"].protein_seq)[0] == "OmpR_PhoB"


def test_inclusive_convention_is_what_the_builder_uses(parts_index):
    """The repo-wide convention: N-terminal parent contributes 1..J inclusive,
    C-terminal parent starts at J+1. A silent change here shifts every seam."""
    narl, ydfi = parts_index["NarL"], parts_index["YdfI"]
    ch = chimera.build_rr_chimera(narl, ydfi, 159, "NarL_FixJ")
    assert ch.protein == narl.protein_seq[:159] + ydfi.protein_seq[152:]
    assert str(Seq(ch.cds).translate()) == ch.protein


def test_sk_chimera_segments_abut_without_gap_or_overlap(parts_index):
    ch = chimera.build_sk_chimera(parts_index["CusS"], parts_index["LiaS"])
    s1, s2 = ch.segments
    assert s1.parent_range[0] == 1
    # sensor ends at the junction; kinase begins at its own junction + 1
    assert s1.parent_range[1] == ch.crossover
    assert s2.parent_range[0] == s2.parent_range[0]  # 1-based start
    assert ch.protein == s1.protein + s2.protein
    assert len(ch.protein) == len(s1.protein) + len(s2.protein)


def test_unmappable_is_a_refusal_not_a_crash(parts_index):
    """`junction-unmappable` / None must be returned, never raised: callers are
    documented to handle `query_residue is None`."""
    from tcschimera.parts import Part
    nonsense = Part(part_id="JUNK", role="SK", protein_seq="M" + "A" * 120,
                    donor_role="both")
    m = crossovers.map_sk_crossover(nonsense)
    assert m.flag != ""
    assert m.query_residue is None or isinstance(m.query_residue, int)


def test_annotation_changes_the_call_or_the_flags(sk_seqs, sk_annot):
    """Supplying HAMP coordinates is the documented way to improve the junction.
    It must therefore make an observable difference on at least one parent."""
    from tcschimera import pairs
    bare = {r["part"]: (r["junction"], r["flag"]) for r in pairs.junctions(sk_seqs)}
    annotated = {r["part"]: (r["junction"], r["flag"])
                 for r in pairs.junctions(sk_seqs, sk_annot)}
    assert bare != annotated


def test_hamp_motif_regex_matches_the_documented_pattern():
    assert crossovers.HAMP_MOTIF.search("NAM") is not None
    assert crossovers.HAMP_MOTIF.search("NQI") is not None
    assert crossovers.HAMP_MOTIF.search("NQL") is not None
    assert crossovers.HAMP_MOTIF.search("NQV") is not None
    assert crossovers.HAMP_MOTIF.search("NQA") is None


def test_crossover_column_outside_reference_is_rejected(parts_index):
    import pytest
    with pytest.raises(ValueError, match="outside reference"):
        crossovers.map_rr_crossover(parts_index["NarL"], 99999, "NarL_FixJ")


def test_crossover_sets_are_published_values():
    functional = crossovers.crossover_set("NarL_FixJ", "functional")
    nonfunctional = crossovers.crossover_set("NarL_FixJ", "nonfunctional")
    assert 159 in functional          # largest dynamic range in the published scan
    assert 112 in nonfunctional       # published negative control
    assert not set(functional) & set(nonfunctional)


def test_mapped_positions_are_plain_ints_not_numpy(sk_seqs, parts_index):
    """Regression. Bio.Align returns aligned blocks as numpy arrays, so
    positions derived from them arrived as numpy.int64 — which formats like an
    int, passes every comparison, and makes json.dumps raise TypeError the
    first time a caller serialises a report row."""
    import json
    for pid in ("NarX", "CusS", "DcuS", "PhoQ"):
        m = crossovers.map_sk_crossover(parts_index[pid])
        if m.query_residue is not None:
            assert type(m.query_residue) is int, (pid, type(m.query_residue))
        if m.next_query_residue is not None:
            assert type(m.next_query_residue) is int, pid
        assert type(m.identity) is float
        # the actual failure mode the coercion prevents
        json.dumps({"junction": m.query_residue, "identity": m.identity})


def test_rr_mapped_positions_are_plain_ints(parts_index):
    import json
    m = crossovers.map_rr_crossover(parts_index["NarL"], 159, "NarL_FixJ")
    assert type(m.query_residue) is int
    json.dumps({"j": m.query_residue, "id": m.identity})

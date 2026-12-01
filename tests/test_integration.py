"""End-to-end: every template must encode its chimera and rebuild from its own primers.

These are the slow tests. They are also the ones that would catch a frameshift
introduced anywhere between the junction call and the order sheet.
"""
from __future__ import annotations

import pytest
from Bio.Seq import Seq

from tcschimera import assembly, chimera, cli, codon, soe

from .conftest import PARTS_CSV

BASE_OVERRIDES = {
    "parts": {"path": str(PARTS_CSV)},
    "chassis": {"sk": "CusS", "rr": "NarL", "sensor_donor": "CusS",
                "default_promoter": "PdcuS"},
    "crossovers": {"rr_columns": [159]},
}


def _cfg(**extra):
    """Base overrides deep-merged with per-test ones."""
    import copy
    overrides = copy.deepcopy(BASE_OVERRIDES)
    for key, value in extra.items():
        if isinstance(value, dict) and isinstance(overrides.get(key), dict):
            overrides[key].update(value)
        else:
            overrides[key] = value
    return cli.load_config(overrides=overrides)


@pytest.fixture(scope="module")
def built(parts_list_mod):
    cfg = _cfg(run={"mode": "dbd-swap"}, library={"dbd_donors": ["YdfI", "LiaR"]})
    chs = assembly.load_chassis()
    designs = chimera.enumerate_designs("dbd-swap", parts_list_mod, cfg,
                                        chs["output_promoters"])
    cds_of = {p.part_id: chimera._cds_for(p)[0] for p in parts_list_mod}
    lets, primers, warnings = assembly.build_lets(designs, chs, cfg, cds_of)
    return cfg, chs, designs, lets, primers, warnings


@pytest.fixture(scope="module")
def parts_list_mod():
    from tcschimera import parts
    plist, _ = parts.load_parts(PARTS_CSV)
    return plist


def test_designs_were_enumerated(built):
    _, _, designs, _, _, _ = built
    assert len(designs) >= 1


def test_every_expression_let_encodes_its_chimera(built):
    """The ORF round-trip: each SK/RR template must translate to exactly its chimera."""
    cfg, chs, designs, lets, _, _ = built
    want = {}
    for d in designs:
        want[f"LET_SK_{d.sk.chimera_id}"] = d.sk.protein
        want[f"LET_RR_{d.rr.chimera_id}"] = d.rr.protein
    cassette = assembly.resolve_key(chs["expression_cassettes"], None, "cassette")
    utr = chs["expression_cassettes"][cassette]["utr_5p"]
    checked = 0
    for let in lets:
        if let.role == "reporter":
            continue
        start = let.sequence.find(utr) + len(utr)
        orf = let.sequence[start:]
        tr = str(Seq(orf[:len(orf) // 3 * 3]).translate())
        assert tr[:tr.find("*")] == want[let.let_id], let.let_id
        checked += 1
    assert checked > 0


def test_each_let_rebuilds_from_its_own_primers(built):
    _, _, _, lets, _, _ = built
    for let in lets:
        assert soe.assembled_sequence(let.fragments, let.primers) == let.sequence, let.let_id


def test_overlaps_are_within_spec(built):
    _, _, _, lets, _, _ = built
    for let in lets:
        for row in soe.overlap_report(let.fragments, let.primers):
            assert 15 <= row["overlap_nt"] <= 45, row
            assert row["overlap_tm"] >= 45, row


def test_primers_are_globally_deduplicated(built):
    _, _, _, _, primers, _ = built
    seqs = [p.seq.upper() for p in primers]
    assert len(seqs) == len(set(seqs)), "the same oligo was ordered twice"


def test_primer_names_are_unique(built):
    _, _, _, _, primers, _ = built
    names = [p.name for p in primers]
    assert len(names) == len(set(names))


def test_back_translation_roundtrips_and_avoids_forbidden_sites(parts_index):
    cds, _warn = codon.back_translate(parts_index["NarL"].protein_seq)
    assert str(Seq(cds).translate()) == parts_index["NarL"].protein_seq
    for site in codon.DEFAULT_FORBIDDEN.values():
        assert site not in cds
        assert str(Seq(site).reverse_complement()) not in cds


def test_supplied_cds_must_encode_the_protein():
    with pytest.raises(ValueError, match="does not encode"):
        codon.harmonize("ATGAAAGGG", "MKV")


@pytest.mark.parametrize("mode,extra", [
    ("dbd-swap", {"dbd_donors": ["YdfI"]}),
    ("relay-swap", {"relay_pairs": [{"kinase": "LiaS", "rr": "LiaR", "column": 159}]}),
    ("full", {"dbd_donors": ["YdfI"],
              "relay_pairs": [{"kinase": "LiaS", "rr": "LiaR", "column": 159}]}),
])
def test_each_mode_produces_a_full_build_package(mode, extra, tmp_path):
    cfg = _cfg(run={"mode": mode}, library=extra)
    res = cli.run(cfg, tmp_path / mode)
    assert res["designs"] >= 1
    for f in ("primers.csv", "designs.csv", "lets.gb", "qc_report.md",
              "pcr_worklist.csv", "cfps_plate.csv", "crossover_map.csv",
              "chimeras.faa"):
        assert (tmp_path / mode / f).exists(), (mode, f)


def test_chassis_resolution_is_explicit_when_ambiguous():
    chassis = {"expression_cassettes": {"a": {}, "b": {}}}
    with pytest.raises(KeyError, match="name one in the config"):
        assembly.resolve_key(chassis["expression_cassettes"], None, "cassette")


def test_chassis_resolution_autoselects_a_lone_entry():
    assert assembly.resolve_key({"only": {}}, None, "cassette") == "only"


def test_unknown_requested_chassis_key_raises():
    with pytest.raises(KeyError, match="not in chassis"):
        assembly.resolve_key({"a": {}}, "b", "cassette")


def test_shipped_chassis_is_flagged_synthetic():
    """Nobody should be able to order from the default chassis by accident."""
    chs = assembly.load_chassis()
    assert assembly.is_synthetic(chs) is True
    assert "SYNTHETIC" in chs["_note"]

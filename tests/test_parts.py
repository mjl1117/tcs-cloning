"""Parts table: alias mapping and validation.

The alias table is what lets an arbitrary mining pipeline's output load without
hand-editing, so it is worth testing against the column names such pipelines
actually emit.
"""
from __future__ import annotations

import pytest

from tcschimera import parts


def test_example_table_loads_without_errors(parts_list):
    problems = parts.validate(parts_list)
    errors = [p for p in problems if p["level"] == "error"]
    assert not errors, errors


def test_example_table_has_both_roles(parts_list):
    roles = {p.role for p in parts_list}
    assert roles == {"SK", "RR"}


def test_required_columns_are_mapped():
    cmap = parts.build_column_map(["locus_tag", "type", "translation"])
    assert set(cmap.values()) >= {"part_id", "role", "protein_seq"}


def test_aliases_are_case_and_punctuation_insensitive():
    cmap = parts.build_column_map(["Locus-Tag", "PROTEIN_TYPE", "AA Seq"])
    assert cmap["Locus-Tag"] == "part_id"
    assert cmap["PROTEIN_TYPE"] == "role"
    assert cmap["AA Seq"] == "protein_seq"


def test_config_override_beats_the_alias_table():
    cmap = parts.build_column_map(["name", "type", "protein"],
                                  overrides={"name": "accession"})
    assert cmap["name"] == "accession"


def test_unknown_columns_are_ignored():
    cmap = parts.build_column_map(["part_id", "role", "protein_seq", "wibble"])
    assert "wibble" not in cmap


def test_validator_catches_nonstandard_residues():
    bad = parts.Part(part_id="x", role="RR", protein_seq="ACDEFZ")
    msgs = " ".join(p["message"] for p in parts.validate([bad]))
    assert "non-standard residues" in msgs


def test_validator_catches_duplicate_ids():
    a = parts.Part(part_id="x", role="RR", protein_seq="ACDEFG" * 30)
    b = parts.Part(part_id="x", role="RR", protein_seq="ACDEFG" * 30)
    levels = [p for p in parts.validate([a, b]) if "duplicate" in p["message"]]
    assert levels and levels[0]["level"] == "error"


def test_validator_catches_bad_role():
    bad = parts.Part(part_id="x", role="KINASE", protein_seq="ACDEFG" * 30)
    msgs = " ".join(p["message"] for p in parts.validate([bad]))
    assert "role must be one of" in msgs


def test_validator_catches_cds_protein_mismatch():
    bad = parts.Part(part_id="x", role="RR", protein_seq="MKV",
                     nucleotide_seq="ATGAAAGGG")  # encodes MKG
    msgs = " ".join(p["message"] for p in parts.validate([bad]))
    assert "does not translate" in msgs


def test_validator_accepts_matching_cds():
    good = parts.Part(part_id="x", role="RR", protein_seq="MKV",
                      nucleotide_seq="ATGAAAGTG")
    errs = [p for p in parts.validate([good]) if p["level"] == "error"]
    assert not errs


def test_validator_warns_when_sk_donor_lacks_hamp_coords():
    p = parts.Part(part_id="k", role="SK", protein_seq="M" + "A" * 400,
                   donor_role="sensor")
    msgs = " ".join(x["message"] for x in parts.validate([p]))
    assert "hamp_start" in msgs


def test_empty_table_raises(tmp_path):
    f = tmp_path / "empty.csv"
    f.write_text("part_id,role,protein_seq\n")
    with pytest.raises(ValueError, match="no data rows"):
        parts.load_parts(f)


def test_unmappable_required_column_raises(tmp_path):
    f = tmp_path / "bad.csv"
    f.write_text("alpha,beta\n1,2\n")
    with pytest.raises(ValueError, match="required column"):
        parts.load_parts(f)


def test_tsv_is_detected_by_suffix(tmp_path):
    f = tmp_path / "x.tsv"
    f.write_text("part_id\trole\tprotein_seq\nA\tRR\t" + "ACDEFG" * 30 + "\n")
    plist, _ = parts.load_parts(f)
    assert len(plist) == 1 and plist[0].part_id == "A"


def test_hk_role_is_normalised_to_sk(tmp_path):
    f = tmp_path / "x.csv"
    f.write_text("part_id,role,protein_seq\nA,hk," + "ACDEFG" * 70 + "\n")
    plist, _ = parts.load_parts(f)
    assert plist[0].role == "SK"


def test_strict_mode_raises_on_error(tmp_path):
    f = tmp_path / "x.csv"
    f.write_text("part_id,role,protein_seq\nA,RR,ACDEFZ\n")
    with pytest.raises(ValueError, match="failed validation"):
        parts.load_parts(f, strict=True)


def test_roundtrip_through_write_parts(parts_list, tmp_path):
    out = tmp_path / "out.csv"
    parts.write_parts(parts_list[:3], out)
    back, _ = parts.load_parts(out)
    assert [p.part_id for p in back] == [p.part_id for p in parts_list[:3]]
    assert back[0].protein_seq == parts_list[0].protein_seq

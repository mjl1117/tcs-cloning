"""Parts table: schema, column mapping, validation.

The parts table is the hand-off point from a TCS genome-mining pipeline. One row
per protein part (a sensor histidine kinase or a response regulator). Only four
columns are strictly required; everything else is optional and, where absent, is
either inferred by the crossover mapper or left unconstrained.
"""
from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Iterable

AA = set("ACDEFGHIKLMNPQRSTVWY")
DNA = set("ACGT")

REQUIRED = ("part_id", "role", "protein_seq")

#: canonical column -> accepted aliases (lower-cased, non-alphanumerics stripped)
ALIASES = {
    "part_id": ["id", "name", "partid", "locustag", "locus_tag", "protein_id", "query"],
    "role": ["type", "protein_type", "class", "component"],
    "family": ["rr_family", "regulator_family", "subfamily", "pfam_family"],
    "organism": ["species", "source_organism", "strain", "taxon"],
    "accession": ["acc", "uniprot", "refseq", "genbank", "ncbi_accession"],
    "protein_seq": ["protein", "aa_seq", "aaseq", "sequence_aa", "translation", "prot_sequence"],
    "nucleotide_seq": ["cds", "dna_seq", "nt_seq", "gene_seq", "sequence_nt", "cds_seq"],
    "ligand": ["input", "signal", "inducer", "analyte", "predicted_ligand"],
    "output_promoter": ["promoter", "target_promoter", "output", "cognate_promoter"],
    "partner_id": ["cognate", "cognate_partner", "operon_partner", "pair_id"],
    "hamp_start": ["hamp_from", "hampstart"],
    "hamp_end": ["hamp_to", "hampend"],
    "rec_start": ["response_reg_start", "rec_from"],
    "rec_end": ["response_reg_end", "rec_to"],
    "dbd_start": ["trans_reg_c_start", "gere_start", "dbd_from"],
    "dbd_end": ["trans_reg_c_end", "gere_end", "dbd_to"],
    "donor_role": ["donor", "swap_role", "role_hint"],
    "notes": ["note", "comment", "description"],
}

ROLES = {"SK", "RR"}
#: what a part is allowed to contribute in a chimera
DONOR_ROLES = {
    "SK": {"sensor", "kinase", "both", ""},   # sensor = TM+periplasmic+HAMP-N; kinase = HAMP-C+DHp+CA
    "RR": {"rec", "dbd", "both", ""},
}


@dataclass
class Part:
    part_id: str
    role: str
    protein_seq: str
    family: str = ""
    organism: str = ""
    accession: str = ""
    nucleotide_seq: str = ""
    ligand: str = ""
    output_promoter: str = ""
    partner_id: str = ""
    hamp_start: int | None = None
    hamp_end: int | None = None
    rec_start: int | None = None
    rec_end: int | None = None
    dbd_start: int | None = None
    dbd_end: int | None = None
    donor_role: str = "both"
    notes: str = ""

    def as_dict(self) -> dict:
        return asdict(self)

    @property
    def length(self) -> int:
        return len(self.protein_seq)


def _norm(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def build_column_map(header: Iterable[str], overrides: dict | None = None) -> dict:
    """Map the columns of an arbitrary mining output onto the canonical schema.

    ``overrides`` is a ``{source_column: canonical_field}`` dict from the config
    file and always wins over the alias table.
    """
    overrides = {_norm(k): v for k, v in (overrides or {}).items()}
    lookup = {}
    for canon, alts in ALIASES.items():
        lookup[_norm(canon)] = canon
        for a in alts:
            lookup.setdefault(_norm(a), canon)
    mapping = {}
    for col in header:
        n = _norm(col)
        if n in overrides:
            mapping[col] = overrides[n]
        elif n in lookup:
            mapping[col] = lookup[n]
    return mapping


def _int_or_none(v):
    try:
        return int(float(v))
    except (TypeError, ValueError):
        return None


def load_parts(path, column_map: dict | None = None, strict: bool = False):
    """Read a CSV/TSV parts table. Returns ``(parts, problems)``.

    ``problems`` is a list of ``{part_id, level, message}`` dicts; with
    ``strict=True`` any ``error``-level problem raises instead.
    """
    path = Path(path)
    delim = "\t" if path.suffix.lower() in (".tsv", ".tab") else ","
    with path.open(newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter=delim))
    if not rows:
        raise ValueError(f"{path} has no data rows")
    cmap = build_column_map(rows[0].keys(), column_map)
    missing = [c for c in REQUIRED if c not in cmap.values()]
    if missing:
        raise ValueError(
            f"{path}: could not map required column(s) {missing}. "
            f"Columns seen: {list(rows[0].keys())}. Add a parts.column_map entry to the config."
        )
    parts, problems = [], []
    int_fields = {"hamp_start", "hamp_end", "rec_start", "rec_end", "dbd_start", "dbd_end"}
    for i, row in enumerate(rows, start=2):
        rec = {}
        for src, canon in cmap.items():
            v = (row.get(src) or "").strip()
            rec[canon] = _int_or_none(v) if canon in int_fields else v
        pid = rec.get("part_id") or f"row{i}"
        rec["part_id"] = pid
        rec["role"] = rec.get("role", "").upper().replace("HK", "SK")
        rec["protein_seq"] = re.sub(r"[\s*]", "", rec.get("protein_seq", "")).upper()
        rec["nucleotide_seq"] = re.sub(r"\s", "", rec.get("nucleotide_seq", "")).upper()
        rec["donor_role"] = (rec.get("donor_role") or "both").lower()
        parts.append(Part(**{k: v for k, v in rec.items() if k in Part.__dataclass_fields__}))
    problems = validate(parts)
    if strict and any(p["level"] == "error" for p in problems):
        raise ValueError("parts table failed validation:\n" + "\n".join(
            f"  [{p['level']}] {p['part_id']}: {p['message']}" for p in problems))
    return parts, problems


def validate(parts) -> list[dict]:
    """Structural checks. Errors block design; warnings are reported and kept."""
    out = []
    seen = {}

    def add(pid, level, msg):
        out.append({"part_id": pid, "level": level, "message": msg})

    for p in parts:
        if p.part_id in seen:
            add(p.part_id, "error", "duplicate part_id")
        seen[p.part_id] = p
        if p.role not in ROLES:
            add(p.part_id, "error", f"role must be one of {sorted(ROLES)}, got {p.role!r}")
        if not p.protein_seq:
            add(p.part_id, "error", "empty protein_seq")
            continue
        bad = sorted(set(p.protein_seq) - AA)
        if bad:
            add(p.part_id, "error", f"non-standard residues in protein_seq: {bad}")
        if p.role == "RR" and not (150 <= p.length <= 600):
            add(p.part_id, "warning",
                f"length {p.length} aa is unusual for a response regulator (expect ~180-260)")
        if p.role == "SK" and p.donor_role in ("sensor", "kinase") and not p.hamp_start:
            add(p.part_id, "warning",
                "no hamp_start/hamp_end annotation: the HAMP junction will be placed by "
                "H-box + hydropathy heuristic and flagged. Supply Pfam PF00672 coordinates "
                "from the mining pipeline for a reliable junction.")
        if p.role == "SK" and not (200 <= p.length <= 1400):
            add(p.part_id, "warning", f"length {p.length} aa is unusual for a histidine kinase")
        if p.role in DONOR_ROLES and p.donor_role not in DONOR_ROLES[p.role]:
            add(p.part_id, "error",
                f"donor_role {p.donor_role!r} invalid for role {p.role}; "
                f"expected one of {sorted(DONOR_ROLES[p.role])}")
        if p.nucleotide_seq:
            nt = p.nucleotide_seq
            if set(nt) - DNA:
                add(p.part_id, "error", f"non-ACGT characters in nucleotide_seq")
            elif len(nt) % 3:
                add(p.part_id, "error", f"nucleotide_seq length {len(nt)} is not a multiple of 3")
            else:
                from Bio.Seq import Seq
                tr = str(Seq(nt).translate()).rstrip("*")
                if tr != p.protein_seq:
                    add(p.part_id, "error",
                        "nucleotide_seq does not translate to protein_seq "
                        f"(first mismatch at residue {_first_diff(tr, p.protein_seq)})")
        for a, b, lbl in [("rec_start", "rec_end", "REC"), ("dbd_start", "dbd_end", "DBD"),
                          ("hamp_start", "hamp_end", "HAMP")]:
            s, e = getattr(p, a), getattr(p, b)
            if s is not None and e is not None:
                if not (1 <= s < e <= p.length):
                    add(p.part_id, "warning", f"{lbl} coordinates {s}-{e} out of range for {p.length} aa")
    return out


def _first_diff(a: str, b: str):
    for i, (x, y) in enumerate(zip(a, b), start=1):
        if x != y:
            return i
    return min(len(a), len(b)) + 1


def write_parts(parts, path):
    """Round-trip a parts list back out as a canonical-schema CSV."""
    fields = list(Part.__dataclass_fields__)
    with Path(path).open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for p in parts:
            w.writerow(p.as_dict())
    return path

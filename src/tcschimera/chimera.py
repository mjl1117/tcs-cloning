"""Construct chimeric response regulators and sensor kinases, and enumerate designs.

Three library modes:

``dbd-swap``
    Wild-type sensing and phosphorelay. The kinase and the REC domain of the
    response regulator are held constant; the DNA-binding domain is swapped for
    each donor at each crossover point.

``relay-swap``
    Sensing domain and DNA-binding domain held constant. The phosphorelay is
    varied: the sensor kinase is cut at the HAMP crossover and its DHp/CA half
    replaced by a donor kinase, while the response regulator is cut at its
    crossover and its REC domain replaced by the donor kinase's cognate REC.

``full``
    The product of the two: every DBD variant on every phosphorelay variant.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field

from Bio.Seq import Seq

from . import codon, crossovers
from .parts import Part


@dataclass
class Segment:
    parent: str
    parent_range: tuple[int, int]     # 1-based inclusive residue range in the parent
    protein: str
    cds: str
    label: str


@dataclass
class Chimera:
    chimera_id: str
    role: str                     # "SK" or "RR"
    segments: list[Segment]
    crossover: int | None
    family: str
    protein: str
    cds: str
    parents: tuple[str, ...]
    flags: str = ""
    notes: str = ""

    @property
    def is_wildtype(self) -> bool:
        return len(self.segments) == 1

    @property
    def junction_residue(self) -> int | None:
        return len(self.segments[0].protein) if len(self.segments) > 1 else None


@dataclass
class Design:
    design_id: str
    mode: str
    sk: Chimera
    rr: Chimera
    output_promoter: str
    ligand: str = ""
    expected: str = ""            # positive-control annotation from published data
    notes: str = ""
    flags: str = ""


def _cds_for(part: Part, seed: str = "", **kw) -> tuple[str, list[str]]:
    if part.nucleotide_seq:
        return codon.harmonize(part.nucleotide_seq, part.protein_seq), []
    return codon.back_translate(part.protein_seq, seed_cds=seed, **kw)


def _segment(part: Part, lo: int, hi: int, label: str, cds_cache: dict, seed: str) -> Segment:
    if part.part_id not in cds_cache:
        cds_cache[part.part_id] = _cds_for(part, seed=seed)[0]
    cds = cds_cache[part.part_id]
    return Segment(part.part_id, (lo, hi), part.protein_seq[lo - 1:hi],
                   cds[(lo - 1) * 3: hi * 3], label)


def build_rr_chimera(rec_part: Part, dbd_part: Part, column: int, family: str | None = None,
                     cds_cache: dict | None = None) -> Chimera:
    """REC parent 1..map(column) + DBD parent map(column+1)..end."""
    cds_cache = {} if cds_cache is None else cds_cache
    fam = family or rec_part.family or crossovers.detect_rr_family(rec_part.protein_seq)[0]
    m_rec = crossovers.map_rr_crossover(rec_part, column, fam)
    m_dbd = crossovers.map_rr_crossover(dbd_part, column + 1, fam)
    flags = ";".join(f for f in (m_rec.flag, m_dbd.flag) if f)
    if m_rec.query_residue is None or m_dbd.query_residue is None:
        return Chimera(f"{rec_part.part_id}REC-{dbd_part.part_id}DBD_{column}", "RR", [], column,
                       fam, "", "", (rec_part.part_id, dbd_part.part_id),
                       flags=flags or "unmappable", notes="crossover column falls in a gap")
    s1 = _segment(rec_part, 1, m_rec.query_residue, "REC", cds_cache, "")
    s2 = _segment(dbd_part, m_dbd.query_residue, dbd_part.length, "DBD", cds_cache, s1.cds)
    prot = s1.protein + s2.protein
    return Chimera(f"{rec_part.part_id}REC-{dbd_part.part_id}DBD_{column}", "RR", [s1, s2],
                   column, fam, prot, s1.cds + s2.cds,
                   (rec_part.part_id, dbd_part.part_id), flags=flags)


def build_sk_chimera(sensor_part: Part, kinase_part: Part,
                     cds_cache: dict | None = None) -> Chimera:
    """Sensing parent 1..HAMP junction + kinase parent (junction+1)..end."""
    cds_cache = {} if cds_cache is None else cds_cache
    m_s = crossovers.map_sk_crossover(sensor_part)
    m_k = crossovers.map_sk_crossover(kinase_part)
    flags = ";".join(f for f in (m_s.flag, m_k.flag) if f)
    if m_s.query_residue is None or m_k.query_residue is None:
        return Chimera(f"{sensor_part.part_id}SEN-{kinase_part.part_id}KIN", "SK", [], None,
                       "HAMP_AS2", "", "", (sensor_part.part_id, kinase_part.part_id),
                       flags=flags or "unmappable")
    s1 = _segment(sensor_part, 1, m_s.query_residue, "sensor+HAMP-N", cds_cache, "")
    s2 = _segment(kinase_part, m_k.query_residue + 1, kinase_part.length, "HAMP-C+DHp+CA",
                  cds_cache, s1.cds)
    return Chimera(f"{sensor_part.part_id}SEN-{kinase_part.part_id}KIN", "SK", [s1, s2],
                   m_s.query_residue, "HAMP_AS2", s1.protein + s2.protein, s1.cds + s2.cds,
                   (sensor_part.part_id, kinase_part.part_id), flags=flags)


def wildtype(part: Part, cds_cache: dict | None = None) -> Chimera:
    cds_cache = {} if cds_cache is None else cds_cache
    s = _segment(part, 1, part.length, "full-length", cds_cache, "")
    fam = part.family or (crossovers.detect_rr_family(part.protein_seq)[0]
                          if part.role == "RR" else "HAMP_AS2")
    return Chimera(f"{part.part_id}_wt", part.role, [s], None, fam,
                   s.protein, s.cds, (part.part_id,))


# ---------------------------------------------------------------- library modes

def _expected(fam: str, rec_id: str, dbd_id: str, column: int) -> str:
    """Annotate a design with the published fold change when the pair was tested."""
    out = crossovers.definitions().get("dbd_swap_outcomes", {})
    key = f"{rec_id.split('_')[0]}_REC"
    tab = out.get(key, {})
    if isinstance(tab, dict):
        hit = tab.get(dbd_id.split("_")[0], {})
        if isinstance(hit, dict) and str(column) in hit:
            fc = hit[str(column)]
            return f"published fold change {fc}x ({'functional' if fc >= 1.5 else 'not functional'})"
    d = crossovers.definitions()["response_regulator"].get(fam, {})
    if column in d.get("functional", []):
        return f"crossover {column} functional in the published scan for this family"
    if column in d.get("nonfunctional", []):
        return f"crossover {column} NOT functional in the published scan (negative control)"
    return ""


def _promoter_for(part: Part, promoters: dict, fallback: str) -> str:
    if part.output_promoter:
        return part.output_promoter
    for name, meta in promoters.items():
        if meta.get("cognate_rr", "").lower() == part.part_id.split("_")[0].lower():
            return name
    return fallback


def enumerate_designs(mode: str, parts: list[Part], cfg: dict, promoters: dict) -> list[Design]:
    idx = {p.part_id: p for p in parts}
    ch = cfg["chassis"]
    cache: dict = {}
    designs: list[Design] = []

    def part(pid):
        if pid not in idx:
            raise KeyError(f"chassis part {pid!r} not present in the parts table")
        return idx[pid]

    sk_wt = wildtype(part(ch["sk"]), cache)
    rr_ref = part(ch["rr"])
    fam = rr_ref.family or crossovers.detect_rr_family(rr_ref.protein_seq)[0]
    cols = cfg["crossovers"].get("rr_columns") or crossovers.crossover_set(fam, "recommended")

    dbd_donors = [p for p in parts if p.role == "RR" and p.donor_role in ("dbd", "both")
                  and p.part_id != ch["rr"]]
    if cfg["library"].get("dbd_donors"):
        dbd_donors = [idx[d] for d in cfg["library"]["dbd_donors"]]

    relay_pairs = cfg["library"].get("relay_pairs") or []

    if mode in ("dbd-swap", "full"):
        rr_variants = [(wildtype(rr_ref, cache), None)]
        for d, c in itertools.product(dbd_donors, cols):
            rr_variants.append((build_rr_chimera(rr_ref, d, c, fam, cache), d))
    else:
        rr_variants = [(wildtype(rr_ref, cache), None)]

    if mode in ("relay-swap", "full"):
        sk_variants = [(sk_wt, None)]
        for pair in relay_pairs:
            skc = build_sk_chimera(part(ch["sensor_donor"]), part(pair["kinase"]), cache)
            sk_variants.append((skc, pair))
    else:
        sk_variants = [(sk_wt, None)]

    for (rrv, dbd_donor), (skv, pair) in itertools.product(rr_variants, sk_variants):
        rr_final, notes = rrv, []
        if pair is not None:
            # swap the REC domain for the kinase donor's cognate regulator, keeping the DBD
            rec_donor = part(pair["rr"])
            col = pair.get("column") or cols[0]
            dbd_source = dbd_donor if dbd_donor is not None else rr_ref
            rr_final = build_rr_chimera(rec_donor, dbd_source, col, fam, cache)
            notes.append(f"relay from {pair['kinase']}/{pair['rr']}")
        if rr_final.protein == "" or skv.protein == "":
            continue
        dbd_parent = rr_final.segments[-1].parent if not rr_final.is_wildtype else rr_ref.part_id
        prom = _promoter_for(idx.get(dbd_parent, rr_ref), promoters, cfg["chassis"]["default_promoter"])
        did = f"{skv.chimera_id}__{rr_final.chimera_id}"
        designs.append(Design(
            did, mode, skv, rr_final, prom,
            ligand=part(ch["sensor_donor"] if pair or mode == "relay-swap" else ch["sk"]).ligand,
            expected=_expected(fam, rr_final.parents[0], dbd_parent, rr_final.crossover or 0),
            notes="; ".join(notes),
            flags=";".join(f for f in (skv.flags, rr_final.flags) if f)))
    return designs

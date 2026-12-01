"""Turn designs into linear expression templates, PCR reactions and liquid-handler worklists.

Every design becomes three linear expression templates (LETs):

* an **SK LET** and an **RR LET**, each ``T7 promoter - RBS - CDS - terminator``,
  built by splicing the chimeric coding segments between two universal cassette
  fragments amplified once from the expression vector;
* a **reporter LET**, ``output promoter - hairpin/RBS - reporter - terminator``,
  amplified in one piece from the matching reporter plasmid.

Cassette, reporter and promoter sequences all come from the chassis definition
(see ``docs/chassis.md``); nothing about a particular vector is hard-coded here.

Universal cassette fragments and any coding segment shared between designs are
built once and re-used, so the PCR count grows with the number of distinct
segments rather than with the number of designs.
"""
from __future__ import annotations

import json
import string
from dataclasses import dataclass, field
from pathlib import Path

from . import soe
from .chimera import Design
from .soe import Fragment, Primer

DATA = Path(__file__).parent / "data"


def load_chassis(path: str | Path | None = None) -> dict:
    """Load a chassis definition.

    With no ``path`` the packaged default is used. That default is **synthetic**
    (see ``docs/chassis.md``): it exists so the tool, its tests and the worked
    example run out of the box, and its sequences must not be ordered. Supply a
    real chassis with ``--chassis my_chassis.json``.
    """
    p = Path(path) if path else (DATA / "chassis.json")
    chassis = json.loads(p.read_text())
    chassis.setdefault("_source", str(p))
    return chassis


def is_synthetic(chassis: dict) -> bool:
    """True if this chassis is the shipped placeholder rather than real sequence."""
    return bool(chassis.get("_synthetic"))


def resolve_key(group: dict, requested: str | None, label: str) -> str:
    """Pick an entry from a chassis sub-dictionary.

    An explicit ``requested`` name always wins. Otherwise, a group holding
    exactly one entry resolves to it — so a user's own chassis need not adopt
    the packaged key names. An ambiguous group is an error rather than a guess,
    because silently picking the wrong cassette changes every template.
    """
    if requested:
        if requested not in group:
            raise KeyError(f"{label} {requested!r} not in chassis; have {sorted(group)}")
        return requested
    if len(group) == 1:
        return next(iter(group))
    raise KeyError(f"chassis defines {len(group)} {label}s {sorted(group)}; "
                   f"name one in the config (chassis.{label})")


@dataclass
class LET:
    let_id: str
    role: str                 # SK | RR | reporter
    fragments: list[Fragment]
    primers: list[Primer] = field(default_factory=list)
    sequence: str = ""
    warnings: list = field(default_factory=list)
    designs: list[str] = field(default_factory=list)
    _reactions: list[str] = field(default_factory=list)

    @property
    def n_fragments(self) -> int:
        return len(self.fragments)


def _cassette_fragments(chassis: dict, cassette: str | None = None):
    group = chassis["expression_cassettes"]
    c = group[resolve_key(group, cassette, "cassette")]
    utr = Fragment("cassette_5p_T7UTR", c["utr_5p"], c["utr_5p"], kind="cassette",
                   source=c["source_plasmid"])
    term = Fragment("cassette_3p_T7term", c["term_3p"], c["term_3p"], kind="cassette",
                    source=c["source_plasmid"])
    return utr, term


def coding_fragments(ch, cds_of_parent: dict) -> list[Fragment]:
    """One fragment per chimera segment, named so identical segments collapse."""
    out = []
    for k, s in enumerate(ch.segments):
        lo, hi = s.parent_range
        name = f"{s.parent}_{lo}-{hi}aa"
        template = cds_of_parent.get(s.parent, s.cds)
        seq = s.cds
        if k == 0:
            seq = seq if seq[:3] == "ATG" else "ATG" + seq
        if k == len(ch.segments) - 1:
            seq = seq + "TAA"
        out.append(Fragment(name, seq, template, kind="insert", source=s.parent))
    return out


def build_lets(designs: list[Design], chassis: dict, cfg: dict,
               cds_of_parent: dict) -> tuple[list[LET], list[Primer], list[str]]:
    utr, term = _cassette_fragments(chassis, cfg["chassis"].get("cassette"))
    handles = chassis["amplification_handles"]
    pk = cfg["primers"]
    lets: dict[str, LET] = {}
    warnings: list[str] = []

    def register(role: str, ch, design_id: str):
        key = ch.chimera_id
        if key in lets:
            lets[key].designs.append(design_id)
            return lets[key]
        frags = [utr] + coding_fragments(ch, cds_of_parent) + [term]
        primers, w = soe.design_assembly(
            frags, prefix=pk.get("prefix", "P"), start_index=1,
            anneal_tm=pk["anneal_tm"], anneal_min=pk["anneal_min"], anneal_max=pk["anneal_max"],
            overlap_tm=pk["overlap_tm"], overlap_min=pk["overlap_min"],
            overlap_max=pk["overlap_max"],
            flank_5p=handles["fwd"], flank_3p=handles["rev"])
        let = LET(f"LET_{role}_{key}", role, frags, primers,
                  soe.assembled_sequence(frags, primers), list(w), [design_id])
        lets[key] = let
        return let

    reporter_lets: dict[str, LET] = {}
    rep_group = chassis["reporter_cassette"]
    rep = rep_group[resolve_key(rep_group, cfg["chassis"].get("reporter"), "reporter")]
    for d in designs:
        register("SK", d.sk, d.design_id)
        register("RR", d.rr, d.design_id)
        if d.output_promoter not in reporter_lets:
            meta = chassis["output_promoters"][d.output_promoter]
            seq = meta["seq"] + rep["spacer_hairpin"] + rep["rbs"] + rep["reporter_cds"] + rep["terminator"]
            f = Fragment(f"reporter_{d.output_promoter}", seq, seq, kind="cassette",
                         source=meta["plasmid"])
            pr, w = soe.design_assembly([f], prefix=pk.get("prefix", "P"),
                                        anneal_tm=pk["anneal_tm"], anneal_min=pk["anneal_min"],
                                        anneal_max=pk["anneal_max"],
                                        flank_5p=handles["fwd"], flank_3p=handles["rev"])
            reporter_lets[d.output_promoter] = LET(f"LET_reporter_{d.output_promoter}", "reporter",
                                                   [f], pr, soe.assembled_sequence([f], pr), w,
                                                   [d.design_id])
        else:
            reporter_lets[d.output_promoter].designs.append(d.design_id)

    all_lets = list(lets.values()) + list(reporter_lets.values())
    # global primer de-duplication: one oligo per unique sequence, renumbered in order
    uniq: dict[str, Primer] = {}
    order: list[Primer] = []
    for let in all_lets:
        for p in let.primers:
            s = p.seq.upper()
            if s not in uniq:
                uniq[s] = p
                order.append(p)
    start = cfg["primers"].get("start_index", 1)
    for i, p in enumerate(order):
        p.name = f"{pk.get('prefix', 'P')}{start + i:03d}"
    for let in all_lets:
        let.primers = [uniq[p.seq.upper()] for p in let.primers]
        for w in let.warnings:
            w["primers"] = [uniq[p.seq.upper()] for p in w["primers"]]
        msgs = [soe.format_warning(w) for w in let.warnings]
        let.warnings = msgs
        warnings.extend(f"{let.let_id}: {m}" for m in msgs)
    return all_lets, order, warnings


# ------------------------------------------------------------------ worklists

def wells(fmt: int = 96, order: str = "column"):
    rows = string.ascii_uppercase[:8 if fmt == 96 else 16]
    ncol = 12 if fmt == 96 else 24
    if order == "column":
        return [f"{r}{c}" for c in range(1, ncol + 1) for r in rows]
    return [f"{r}{c}" for r in rows for c in range(1, ncol + 1)]


def pcr_worklist(lets: list[LET], fmt: int = 96) -> list[dict]:
    """One row per unique fragment PCR, with its plate position."""
    seen: dict[tuple, dict] = {}
    names: dict[str, int] = {}
    for let in lets:
        for f, F, R in soe.pairs(let.fragments, let.primers):
            key = (f.name, F.name, R.name)
            if key in seen:
                seen[key]["used_in"].append(let.let_id)
                continue
            n = names.get(f.name, 0) + 1
            names[f.name] = n
            seen[key] = {
                "reaction_id": f.name if n == 1 else f"{f.name}_v{n}",
                "fragment": f.name, "kind": f.kind, "template": f.source or f.name,
                "primer_F": F.name, "primer_R": R.name,
                "product_bp": len(F.tail) + len(f.seq) + len(R.tail),
                "anneal_tm_C": round(min(F.tm_anneal, R.tm_anneal), 1),
                "used_in": [let.let_id]}
    rows = list(seen.values())
    for let in lets:
        let._reactions = [seen[(f.name, F.name, R.name)]["reaction_id"]
                          for f, F, R in soe.pairs(let.fragments, let.primers)]
    w = wells(fmt)
    if len(rows) > len(w):
        raise ValueError(f"{len(rows)} PCRs exceed a single {fmt}-well plate; raise plate_format")
    for r, well in zip(rows, w):
        r["plate"] = f"PCR1_{fmt}"
        r["well"] = well
        r["n_uses"] = len(r["used_in"])
        r["used_in"] = ";".join(r["used_in"])
    return rows


def assembly_worklist(lets: list[LET], pcr_rows: list[dict], method: str = "soe",
                      fmt: int = 96, total_ul: float = 20.0) -> list[dict]:
    """One row per LET assembly, listing source wells and per-fragment volumes."""
    pos = {r["reaction_id"]: r["well"] for r in pcr_rows}
    w = wells(fmt)
    rows = []
    for let, well in zip(lets, w):
        n = let.n_fragments
        srcs = ";".join(pos[rid] for rid in let._reactions)
        if n == 1:
            rows.append({"assembly_id": let.let_id, "method": "direct PCR (no assembly)",
                         "n_fragments": 1, "sources": srcs,
                         "volume_per_fragment_ul": total_ul, "dest_plate": f"ASM_{fmt}",
                         "dest_well": well, "product_bp": len(let.sequence),
                         "designs": ";".join(let.designs)})
            continue
        rows.append({
            "assembly_id": let.let_id,
            "method": "primerless SOE then flanking PCR" if method == "soe"
                      else "Gibson (NEBuilder HiFi) then LET PCR",
            "n_fragments": n, "sources": srcs,
            "volume_per_fragment_ul": round((total_ul * 0.5) / n, 2),
            "dest_plate": f"ASM_{fmt}", "dest_well": well,
            "product_bp": len(let.sequence),
            "designs": ";".join(let.designs)})
    return rows


def echo_picklist(assembly_rows: list[dict], pcr_rows: list[dict],
                  nl_per_fragment: int = 250) -> list[dict]:
    """Acoustic-dispenser transfer list: one row per fragment transfer."""
    src_plate = pcr_rows[0]["plate"] if pcr_rows else "PCR1"
    out = []
    for a in assembly_rows:
        for wsrc in a["sources"].split(";"):
            out.append({"Source Plate Name": src_plate, "Source Well": wsrc,
                        "Destination Plate Name": a["dest_plate"],
                        "Destination Well": a["dest_well"],
                        "Transfer Volume": nl_per_fragment,
                        "Sample Name": a["assembly_id"]})
    return out


def cfps_worklist(designs: list[Design], lets: list[LET], fmt: int = 96,
                  nm_sk: float = 5.0, nm_rr: float = 5.0, nm_rep: float = 5.0) -> list[dict]:
    """Final assay plate: which three LETs go into each cell-free reaction."""
    byid = {l.let_id: l for l in lets}
    sk_of = {d.design_id: f"LET_SK_{d.sk.chimera_id}" for d in designs}
    rr_of = {d.design_id: f"LET_RR_{d.rr.chimera_id}" for d in designs}
    w = wells(fmt)
    rows = []
    for d, well in zip(designs, w):
        rows.append({"assay_plate": f"CFPS_{fmt}", "well": well, "design_id": d.design_id,
                     "sk_let": sk_of[d.design_id], "rr_let": rr_of[d.design_id],
                     "reporter_let": f"LET_reporter_{d.output_promoter}",
                     "sk_nM": nm_sk, "rr_nM": nm_rr, "reporter_nM": nm_rep,
                     "ligand": d.ligand, "expected": d.expected, "flags": d.flags})
    return rows

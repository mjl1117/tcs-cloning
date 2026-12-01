"""Output writers: order sheets, worklists, annotated GenBank records, QC report."""
from __future__ import annotations

import csv
from datetime import date
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO


def write_csv(rows, path, fieldnames=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    if not rows:
        path.write_text("")
        return path
    fieldnames = fieldnames or list(rows[0].keys())
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return path


def primer_rows(primers, lets):
    used = {}
    for let in lets:
        for p in let.primers:
            used.setdefault(p.name, set()).add(let.let_id)
    out = []
    for p in primers:
        out.append({
            "id": p.name, "name": f"{p.fragment}_{p.direction}", "direction": p.direction,
            "sequence_5to3": p.seq, "length_nt": p.length, "gc_pct": round(p.gc, 1),
            "tm_anneal_C": round(p.tm_anneal, 1), "tm_full_C": round(p.tm_full, 1),
            "tail_nt": len(p.tail), "anneal_nt": len(p.anneal),
            "fragment": p.fragment, "n_lets": len(used.get(p.name, [])),
            "notes": p.notes})
    return out


def design_rows(designs):
    out = []
    for d in designs:
        sk, rr = d.sk, d.rr
        out.append({
            "design_id": d.design_id, "mode": d.mode,
            "sk_id": sk.chimera_id, "sk_parents": "+".join(sk.parents),
            "sk_junction_aa": sk.junction_residue or "", "sk_length_aa": len(sk.protein),
            "rr_id": rr.chimera_id, "rr_parents": "+".join(rr.parents),
            "rr_family": rr.family, "rr_crossover": rr.crossover or "",
            "rr_junction_aa": rr.junction_residue or "", "rr_length_aa": len(rr.protein),
            "output_promoter": d.output_promoter, "ligand": d.ligand,
            "expected": d.expected, "flags": d.flags, "notes": d.notes})
    return out


def let_rows(lets):
    return [{"let_id": l.let_id, "role": l.role, "n_fragments": l.n_fragments,
             "length_bp": len(l.sequence),
             "fragments": ";".join(f.name for f in l.fragments),
             "primers": ";".join(p.name for p in l.primers),
             "n_designs": len(l.designs), "warnings": ";".join(l.warnings)} for l in lets]


def crossover_rows(mapped):
    return [{"part_id": m.part_id, "family": m.family, "column": m.column,
             "reference_aa": m.ref_residue, "query_residue": m.query_residue or "",
             "query_aa": m.query_aa, "c_term_parent_starts_at": m.next_query_residue or "",
             "identity_pct": round(m.identity, 1), "junction_identity_pct": round(m.window_identity, 1),
             "flag": m.flag} for m in mapped]


def write_genbank(lets, designs, path, chassis):
    """Annotated GenBank of every LET: promoter, RBS, each coding segment, terminator."""
    by_design = {}
    for d in designs:
        by_design.setdefault(d.sk.chimera_id, d)
        by_design.setdefault(d.rr.chimera_id, d)
    recs = []
    for let in lets:
        s = let.sequence
        r = SeqRecord(Seq(s), id=let.let_id[:16], name=let.let_id[:16],
                      description=f"{let.role} linear expression template "
                                  f"({let.n_fragments} fragments, {len(s)} bp)",
                      annotations={"molecule_type": "DNA", "topology": "linear",
                                   "date": date.today().strftime("%d-%b-%Y").upper(),
                                   "source": "tcschimera"})
        pos = 0
        # locate the outer handle
        h = chassis["amplification_handles"]["fwd"]
        if s.startswith(h):
            r.features.append(SeqFeature(SimpleLocation(0, len(h), 1), type="misc_feature",
                                         qualifiers={"label": "universal amp handle (fwd)"}))
            pos = len(h)
        for f in let.fragments:
            i = s.find(f.seq, pos)
            if i < 0:
                continue
            ftype = {"cassette": "misc_feature", "insert": "CDS"}.get(f.kind, "misc_feature")
            q = {"label": f.name}
            if ftype == "CDS":
                q["translation"] = str(Seq(f.seq).translate()).rstrip("*")
            r.features.append(SeqFeature(SimpleLocation(i, i + len(f.seq), 1), type=ftype,
                                         qualifiers=q))
            pos = i + len(f.seq)
        # whole-ORF feature for expression LETs
        if let.role in ("SK", "RR"):
            coding = [f for f in let.fragments if f.kind == "insert"]
            if coding:
                a = s.find(coding[0].seq)
                b = s.find(coding[-1].seq) + len(coding[-1].seq)
                if a >= 0 and b > a and (b - a) % 3 == 0:
                    r.features.append(SeqFeature(
                        SimpleLocation(a, b, 1), type="CDS",
                        qualifiers={"label": let.let_id.replace("LET_", ""),
                                    "translation": str(Seq(s[a:b]).translate()).rstrip("*")}))
        recs.append(r)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(recs, str(path), "genbank")
    return path


def write_fasta(designs, path):
    recs = []
    for d in designs:
        for ch in (d.sk, d.rr):
            recs.append(SeqRecord(Seq(ch.protein), id=ch.chimera_id,
                                  description=f"{ch.role} {'+'.join(ch.parents)} "
                                              f"crossover={ch.crossover}"))
    seen, uniq = set(), []
    for r in recs:
        if r.id not in seen:
            seen.add(r.id)
            uniq.append(r)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(uniq, str(path), "fasta")
    return path


def qc_report(path, cfg, designs, lets, primers, mapped, problems, warnings, sizes):
    L = []
    A = L.append
    A(f"# tcschimera design run — {cfg['run']['name']}")
    A("")
    A(f"Mode `{cfg['run']['mode']}` · {len(designs)} designs · {len(lets)} unique LETs · "
      f"{len(primers)} unique oligos · generated {date.today().isoformat()}")
    A("")
    A("## Library composition")
    A("")
    A("| quantity | n |")
    A("|---|---|")
    A(f"| designs (cell-free reactions) | {len(designs)} |")
    for role in ("SK", "RR", "reporter"):
        A(f"| unique {role} LETs | {sum(1 for l in lets if l.role == role)} |")
    A(f"| unique fragment PCRs | {sizes['n_pcr']} |")
    A(f"| unique oligos to order | {len(primers)} |")
    A(f"| oligos per design | {len(primers)/max(1,len(designs)):.2f} |")
    A("")
    A("## Junction definitions in force")
    A("")
    used = cfg.get("_families_used", {})
    for fam, d in cfg["_definitions"]["response_regulator"].items():
        u = used.get(fam)
        A(f"- **{fam}** — reference {d['reference']['name']} ({d['reference']['uniprot']}); "
          f"functional crossovers {d['functional']}; "
          + (f"using {u}" if u else "no part of this family in the run"))
    hk = cfg["_definitions"]["histidine_kinase"]["HAMP_AS2"]
    A(f"- **HAMP_AS2** — reference NarX ({hk['reference']['uniprot']}); sensing parent ends at the "
      f"residue aligned to NarX {hk['crossover_after_reference_residue']}")
    A("")
    A("## Crossover transfer")
    A("")
    flagged = [m for m in mapped if m.flag]
    A(f"{len(mapped)} transfers, {len(flagged)} flagged.")
    if flagged:
        A("")
        A("| part | column | query residue | identity % | flag |")
        A("|---|---|---|---|---|")
        for m in flagged:
            A(f"| {m.part_id} | {m.column} | {m.query_residue} | {m.identity:.0f} | {m.flag} |")
    A("")
    A("## Parts-table validation")
    A("")
    if not problems:
        A("No problems.")
    else:
        A("| level | part | message |")
        A("|---|---|---|")
        for p in problems:
            A(f"| {p['level']} | {p['part_id']} | {p['message']} |")
    A("")
    A("## Primer warnings")
    A("")
    A("\n".join(f"- {w}" for w in warnings) if warnings else "None.")
    A("")
    A("## Assembly")
    A("")
    A(f"- Method: **{cfg['assembly']['method']}**")
    A(f"- Fragment PCRs: {sizes['n_pcr']} (plate `PCR1_{cfg['assembly']['plate_format']}`)")
    A(f"- Assemblies: {sizes['n_asm']} (plate `ASM_{cfg['assembly']['plate_format']}`)")
    A(f"- LET length range: {sizes['let_min']}–{sizes['let_max']} bp")
    A("")
    A("Each cell-free reaction receives three LETs — sensor kinase, response regulator and "
      "reporter — at the concentrations set in `cfps` in the config.")
    Path(path).write_text("\n".join(L) + "\n")
    return path

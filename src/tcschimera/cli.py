"""Command-line entry point: ``python -m tcschimera design ...``"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import assembly, chimera, codon, crossovers, parts, report

DEFAULT_CONFIG = {
    "run": {"name": "tcschimera run", "mode": "dbd-swap"},
    "parts": {"path": None, "column_map": {}, "strict": False},
    "chassis": {
        # path: None uses the packaged *synthetic* chassis (docs/chassis.md).
        # Point it at your own file, or pass --chassis, for real sequence.
        "path": None,
        "sk": "NarX", "rr": "NarL", "sensor_donor": "NarX",
        # cassette / reporter / default_promoter: None resolves automatically when
        # the chassis defines exactly one candidate, so your own key names work.
        "cassette": None, "reporter": None, "default_promoter": None},
    "crossovers": {"rr_columns": None, "which": "recommended"},
    "library": {"dbd_donors": None, "relay_pairs": []},
    "codon": {"forbidden_sites": list(codon.DEFAULT_FORBIDDEN), "max_homopolymer": 6},
    "primers": {"prefix": "P", "start_index": 1, "anneal_tm": 60.0, "anneal_min": 18,
                "anneal_max": 45, "overlap_tm": 48.0, "overlap_min": 18, "overlap_max": 40},
    "assembly": {"method": "soe", "plate_format": 96, "reaction_ul": 20.0,
                 "echo_nl_per_fragment": 250},
    "cfps": {"sk_nM": 5.0, "rr_nM": 5.0, "reporter_nM": 5.0},
}


def _deep_update(base: dict, new: dict) -> dict:
    for k, v in (new or {}).items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            _deep_update(base[k], v)
        else:
            base[k] = v
    return base


def load_config(path=None, overrides=None) -> dict:
    cfg = json.loads(json.dumps(DEFAULT_CONFIG))
    if path:
        text = Path(path).read_text()
        if str(path).lower().endswith((".yaml", ".yml")):
            try:
                import yaml
            except ImportError:
                raise SystemExit(f"{path} is YAML but PyYAML is not installed "
                                 "(pip install 'tcschimera[yaml]'), or pass a JSON config")
            user = yaml.safe_load(text)
        else:
            user = json.loads(text)
        _deep_update(cfg, user or {})
    _deep_update(cfg, overrides or {})
    cfg["_definitions"] = crossovers.definitions()
    return cfg


def run(cfg: dict, outdir) -> dict:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    plist, problems = parts.load_parts(cfg["parts"]["path"], cfg["parts"].get("column_map"),
                                       strict=cfg["parts"].get("strict", False))
    chassis = assembly.load_chassis(cfg["chassis"].get("path"))
    promoters = chassis["output_promoters"]
    if assembly.is_synthetic(chassis):
        print("WARNING: using the packaged SYNTHETIC chassis. Cassette, reporter and "
              "promoter sequences are placeholders and must not be ordered. "
              "Pass --chassis with your own definition (docs/chassis.md).",
              file=sys.stderr)
    if not cfg["chassis"].get("default_promoter"):
        cfg["chassis"]["default_promoter"] = next(iter(promoters))

    designs = chimera.enumerate_designs(cfg["run"]["mode"], plist, cfg, promoters)
    if not designs:
        raise SystemExit("no designs enumerated — check chassis parts and donor selection")

    cds_of_parent = {}
    for p in plist:
        try:
            cds_of_parent[p.part_id] = chimera._cds_for(p)[0]
        except Exception:
            pass

    lets, primers, warnings = assembly.build_lets(designs, chassis, cfg, cds_of_parent)
    pcr = assembly.pcr_worklist(lets, cfg["assembly"]["plate_format"])
    asm = assembly.assembly_worklist(lets, pcr, cfg["assembly"]["method"],
                                     cfg["assembly"]["plate_format"],
                                     cfg["assembly"]["reaction_ul"])
    echo = assembly.echo_picklist(asm, pcr, cfg["assembly"]["echo_nl_per_fragment"])
    cfps = assembly.cfps_worklist(designs, lets, cfg["assembly"]["plate_format"],
                                  cfg["cfps"]["sk_nM"], cfg["cfps"]["rr_nM"],
                                  cfg["cfps"]["reporter_nM"])

    # the crossover map documents the transfers the run actually depends on: the
    # requested columns for regulators of the chassis family, the family's own
    # recommended set for regulators of the other family
    chassis_rr = next((p for p in plist if p.part_id == cfg["chassis"]["rr"]), None)
    chassis_fam = (chassis_rr.family or crossovers.detect_rr_family(chassis_rr.protein_seq)[0]
                   ) if chassis_rr else "NarL_FixJ"
    requested = cfg["crossovers"].get("rr_columns")
    mapped, families = [], {}
    for p in plist:
        if p.role == "RR":
            fam = p.family or crossovers.detect_rr_family(p.protein_seq)[0]
            cols = (requested if (fam == chassis_fam and requested)
                    else crossovers.crossover_set(fam, cfg["crossovers"].get("which", "recommended")))
            families[fam] = cols
            for col in cols:
                mapped.append(crossovers.map_rr_crossover(p, col, fam))
        else:
            mapped.append(crossovers.map_sk_crossover(p))
    cfg["_families_used"] = families

    report.write_csv(report.primer_rows(primers, lets), outdir / "primers.csv")
    report.write_csv(report.design_rows(designs), outdir / "designs.csv")
    report.write_csv(report.let_rows(lets), outdir / "lets.csv")
    report.write_csv(report.crossover_rows(mapped), outdir / "crossover_map.csv")
    report.write_csv(pcr, outdir / "pcr_worklist.csv")
    report.write_csv(asm, outdir / "assembly_worklist.csv")
    report.write_csv(echo, outdir / "echo_picklist.csv")
    report.write_csv(cfps, outdir / "cfps_plate.csv")
    report.write_genbank(lets, designs, outdir / "lets.gb", chassis)
    report.write_fasta(designs, outdir / "chimeras.faa")
    sizes = {"n_pcr": len(pcr), "n_asm": len(asm),
             "let_min": min(len(l.sequence) for l in lets),
             "let_max": max(len(l.sequence) for l in lets)}
    report.qc_report(outdir / "qc_report.md", cfg, designs, lets, primers, mapped,
                     problems, warnings, sizes)
    return {"designs": len(designs), "lets": len(lets), "primers": len(primers),
            "pcrs": len(pcr), "outdir": str(outdir), "problems": problems,
            "warnings": warnings}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="tcschimera",
                                 description="Design TCS chimera libraries as cell-free "
                                             "linear expression templates.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("design", help="enumerate designs and emit the full build package")
    d.add_argument("--parts", required=True, help="genome-mining parts table (CSV/TSV)")
    d.add_argument("--mode", choices=["dbd-swap", "relay-swap", "full"], default=None,
                   help="overrides run.mode in the config (default: dbd-swap)")
    d.add_argument("--config", default=None, help="YAML or JSON config overriding the defaults")
    d.add_argument("--chassis", default=None,
                   help="chassis JSON (cassettes, reporter, output promoters). Omitted, the "
                        "packaged SYNTHETIC placeholder is used — see docs/chassis.md")
    d.add_argument("--out", default="out", help="output directory")
    d.add_argument("--name", default=None)
    v = sub.add_parser("validate", help="check a parts table against the schema")
    v.add_argument("--parts", required=True)
    v.add_argument("--config", default=None)
    s = sub.add_parser("crossovers", help="print the pinned crossover definitions")

    a = ap.parse_args(argv)
    if a.cmd == "crossovers":
        json.dump(crossovers.definitions(), sys.stdout, indent=1)
        return 0
    cfg = load_config(getattr(a, "config", None))
    cfg["parts"]["path"] = a.parts
    if a.cmd == "validate":
        _, problems = parts.load_parts(a.parts, cfg["parts"].get("column_map"))
        for p in problems:
            print(f"[{p['level']}] {p['part_id']}: {p['message']}")
        print(f"{len(problems)} problem(s)")
        return 1 if any(p["level"] == "error" for p in problems) else 0
    if a.mode:
        cfg["run"]["mode"] = a.mode
    if a.name:
        cfg["run"]["name"] = a.name
    if getattr(a, "chassis", None):
        cfg["chassis"]["path"] = a.chassis
    res = run(cfg, a.out)
    print(f"{res['designs']} designs, {res['lets']} LETs, {res['primers']} oligos, "
          f"{res['pcrs']} PCRs -> {res['outdir']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

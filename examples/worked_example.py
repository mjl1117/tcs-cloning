#!/usr/bin/env python3
"""Worked example: two explicit sensor/kinase pairs, start to order sheet.

Runs offline in a few seconds and prints exactly the output committed in
``examples/expected/worked_example.txt``. If what you see differs, something in
the junction mapping or primer design has changed behaviour.

    python examples/worked_example.py

What it does, and why in this order:

1. Load the parts table (20 public UniProt proteins).
2. Map the mid-HAMP junction for every sensor kinase, twice: without HAMP
   annotations and with them. The difference is the entire argument for
   recovering coordinates.
3. Design SOEing primers for two chosen pairings, checking that the simulated
   overlap-extension product really contains the intended coding sequence.
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

try:
    from tcschimera import pairs, parts
except ModuleNotFoundError:  # running from a clone without installing
    sys.path.insert(0, str(ROOT / "src"))
    from tcschimera import pairs, parts

PARTS_CSV = HERE / "example_parts.csv"

#: (chimera_id, sensor parent, kinase parent). The sensor parent contributes the
#: periplasmic domain, both TM helices and HAMP AS1; the kinase parent
#: contributes AS2, the DHp and the CA domain.
PAIRS = [
    ("CHI_CusS_LiaS", "CusS", "LiaS"),   # copper sensing -> LiaRS phosphorelay
    ("CHI_NarX_YdfH", "NarX", "YdfH"),   # nitrate sensing -> YdfHI phosphorelay
]


def rule(title: str) -> None:
    print(f"\n{title}\n{'-' * len(title)}")


def main() -> int:
    plist, problems = parts.load_parts(PARTS_CSV)
    sk = {p.part_id: p.protein_seq for p in plist if p.role == "SK"}
    annot = {p.part_id: (p.hamp_start, p.hamp_end)
             for p in plist if p.role == "SK" and p.hamp_start and p.hamp_end}

    rule("1. Parts table")
    print(f"{len(plist)} parts loaded ({len(sk)} sensor kinases), "
          f"{sum(1 for x in problems if x['level'] == 'error')} errors, "
          f"{sum(1 for x in problems if x['level'] == 'warning')} warnings")
    print(f"HAMP coordinates available for {len(annot)}/{len(sk)} kinases")

    rule("2. Mid-HAMP junction calls")
    bare = {r["part"]: r for r in pairs.junctions(sk)}
    full = {r["part"]: r for r in pairs.junctions(sk, annot)}
    print(f"{'kinase':8s} {'len':>5s} {'no annot':>9s} {'annotated':>10s}  flag (annotated)")
    for pid in sk:
        b, f = bare[pid], full[pid]
        print(f"{pid:8s} {f['length']:5d} {str(b['junction']):>9s} "
              f"{str(f['junction']):>10s}  {f['flag'] or '-'}")

    moved = [p for p in sk if bare[p]["junction"] != full[p]["junction"]]
    clean = [p for p in sk if not full[p]["flag"]]
    print(f"\nAnnotations moved the junction on {len(moved)}/{len(sk)} kinases: "
          f"{', '.join(moved) or 'none'}")
    print(f"Unflagged (trust these) {len(clean)}/{len(sk)}: {', '.join(clean)}")
    print("Flagged calls are not failures — inspect them by hand. "
          "`no-HAMP-Nx(M/L/I/V)-motif` is the flag that matters most.")

    rule("3. SOEing primers for two explicit pairs")
    result = pairs.design_pairs(PAIRS, sk, annot=annot, prefix="DEMO")
    for row in result.plan:
        print(f"{row['chimera_id']}: {row['sensor']} + {row['kinase']} "
              f"junction={row['junction']} "
              f"protein={row['protein_len']} aa cds={row['cds_len']} bp "
              f"fragments={row['n_fragments']} primers={row['n_primers']}")
        print(f"  product_contains_cds={row['product_contains_cds']}  "
              f"flags={row['flags'] or '-'}")

    print(f"\n{'oligo':8s} {'dir':3s} {'fragment':18s} {'len':>4s} {'Tm':>5s} sequence")
    for p in result.primers:
        print(f"{p['primer']:8s} {p['direction']:3s} {p['fragment']:18s} "
              f"{p['length_nt']:4d} {p['tm_anneal_C']:5.1f} {p['sequence']}")

    rule("Verdict")
    if result.ok:
        print(f"OK — {len(result.primers)} oligos for {len(result.plan)} chimeras; "
              "every simulated product contains its intended CDS.")
    else:
        print(f"FAILED — {len(result.failures)} chimeras whose product does not "
              "contain the intended CDS. Do not order these.")
    print("NOTE: primer tails come from the SYNTHETIC default chassis. "
          "Pass your own chassis before ordering (docs/chassis.md).")
    return 0 if result.ok else 1


if __name__ == "__main__":
    raise SystemExit(main())

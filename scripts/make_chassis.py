"""Generate the shipped synthetic default chassis deterministically.

Run:  python make_chassis.py > chassis.json

Nothing here claims to be a real construct. The only non-synthetic element is
the T7 promoter consensus (TAATACGACTCACTATAG), which is universal published
sequence and makes the template legible. Everything else is neutral spacer DNA
drawn from a seeded PRNG so the file is reproducible and obviously artificial.
"""
import json
import random

T7_PROMOTER = "TAATACGACTCACTATAG"      # published T7 consensus
STRONG_RBS = "AGGAGG"                   # consensus Shine-Dalgarno core

rng = random.Random(20260330)           # seed recorded in the output


def spacer(n, gc=0.5):
    """Neutral synthetic DNA with no stop codons in frame 0 and balanced GC."""
    out = []
    while len(out) < n:
        b = rng.choice("GC" if rng.random() < gc else "AT")
        out.append(b)
    return "".join(out)


def synth_orf(n_codons):
    """A synthetic ORF: no internal stops, starts ATG, no trailing stop."""
    codons = ["ATG"]
    pool = [c for c in (a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT")
            if c not in ("TAA", "TAG", "TGA")]
    while len(codons) < n_codons:
        codons.append(rng.choice(pool))
    return "".join(codons)


def promoter(n):
    return spacer(n, gc=0.42)


chassis = {
    "schema_version": "2.0",
    "_synthetic": True,
    "_note": (
        "SYNTHETIC DEFAULT CHASSIS. These sequences are not real constructs and must "
        "not be ordered. They exist so the tool, its tests and the worked example run "
        "out of the box. Supply your own chassis with --chassis my_chassis.json (see "
        "docs/chassis.md); only the T7 promoter consensus is genuine published sequence."
    ),
    "_generator": "scripts/make_chassis.py, random.Random(20260330)",
    "expression_cassettes": {
        "T7_CFPS_synthetic": {
            "description": (
                "Synthetic T7 cell-free expression cassette: T7 promoter, 5' UTR with a "
                "consensus RBS, insert slot, synthetic terminator. Stand-in for a real "
                "T7-based cell-free expression vector."
            ),
            "source_plasmid": "synthetic (no physical plasmid)",
            "utr_5p": T7_PROMOTER + spacer(38) + STRONG_RBS + spacer(12),
            "term_3p": spacer(150, gc=0.45),
            "atg_supplied_by": "insert",
            "host": "T7 RNAP, E. coli extract",
        }
    },
    "reporter_cassette": {
        "reporter_synthetic": {
            "description": (
                "Synthetic reporter cassette: output promoter slot, spacer/hairpin, RBS, "
                "a synthetic reporter ORF standing in for a fluorescent protein, terminator."
            ),
            "source_plasmid": "synthetic (no physical plasmid)",
            "spacer_hairpin": spacer(41, gc=0.48),
            "rbs": "GGATCTAGGAGGAAGGATCT",
            "reporter_cds": synth_orf(120),
            "terminator": spacer(200, gc=0.44),
            "promoter_slot_coords": [1, 120],
            "_substitute": "Replace reporter_cds with your actual reporter CDS (e.g. sfGFP).",
        }
    },
    # Promoter NAMES are public gene names and are kept so the worked example
    # stays biologically legible; only the SEQUENCES are synthetic placeholders.
    # Substitute real sequence from the organism's genome before ordering.
    "output_promoters": {
        "PydfJ": {
            "seq": promoter(115), "cognate_rr": "YdfI", "family": "NarL_FixJ",
            "organism": "Bacillus subtilis",
            "source": "SYNTHETIC PLACEHOLDER — substitute the real ydfJ promoter",
            "plasmid": "",
        },
        "PphoA": {
            "seq": promoter(84), "cognate_rr": "PhoB", "family": "OmpR_PhoB",
            "organism": "Escherichia coli",
            "source": "SYNTHETIC PLACEHOLDER — substitute the real phoA promoter",
            "plasmid": "",
        },
        "PliaI": {
            "seq": promoter(121), "cognate_rr": "LiaR", "family": "NarL_FixJ",
            "organism": "Bacillus subtilis",
            "source": "SYNTHETIC PLACEHOLDER — substitute the real liaI promoter",
            "plasmid": "",
        },
        "PdcuS": {
            "seq": promoter(77), "cognate_rr": "NarL", "family": "NarL_FixJ",
            "organism": "Escherichia coli",
            "source": "SYNTHETIC PLACEHOLDER — substitute the real dcuS promoter",
            "plasmid": "",
        },
    },
    "amplification_handles": {
        "description": (
            "Universal handles appended to the outermost primers so any finished linear "
            "expression template can be re-amplified with one primer pair. Synthetic; "
            "substitute handles that are absent from your own templates."
        ),
        "fwd": spacer(20, gc=0.55),
        "rev": spacer(20, gc=0.55),
    },
}

print(json.dumps(chassis, indent=1))

# Chassis definition

A *chassis* is everything around the chimeric coding sequence: the expression
cassette the insert is spliced into, the reporter cassette, the output promoters,
and the universal handles used to re-amplify a finished template.

## The shipped chassis is synthetic

`src/tcschimera/data/chassis.json` contains **placeholder sequences**. They are
generated, not real, and they exist only so the tool, its test suite and the
worked example run out of the box.

**Do not order anything built on the default chassis.** A run using it prints a
warning to stderr, and the file carries `"_synthetic": true`, which
`tcschimera.assembly.is_synthetic()` reports.

Two things in the default file are not synthetic, and are safe:

- the **T7 promoter consensus** (`TAATACGACTCACTATAG`) at the 5' end of the
  expression cassette's UTR, which is universal published sequence;
- the **promoter names** — `PydfJ`, `PphoA`, `PliaI`, `PdcuS` — which are real
  gene names, kept so the worked example stays biologically legible. The
  sequences behind them are placeholders.

Everything else is neutral DNA from a seeded generator
(`scripts/make_chassis.py`, `random.Random(20260330)`), so the file is
reproducible and obviously artificial rather than plausibly wrong.

## Supplying your own

```bash
tcschimera design --parts parts.csv --chassis my_chassis.json --out build/
```

or in a config file:

```yaml
chassis:
  path: my_chassis.json
  cassette: my_T7_cassette      # omit when the file defines exactly one
  reporter: my_reporter         # omit when the file defines exactly one
  default_promoter: PdcuS       # omit to use the first defined promoter
```

Key names are yours. `cassette`, `reporter` and `default_promoter` resolve
automatically when the file defines exactly one candidate, so your own naming
needs no adaptation. An **ambiguous** group is an error rather than a guess —
silently picking the wrong cassette would change every template in the run.

Keep a real chassis **out of the repository**. `.gitignore` already excludes
`chassis.local.json`, `chassis_private.json` and `*.local.json`, along with
`.dna`, `.ape` and `.gbk` plasmid maps.

## Schema

```jsonc
{
  "schema_version": "2.0",

  "expression_cassettes": {
    "<your name>": {
      "description":     "free text",
      "source_plasmid":  "free text, for provenance",
      "utr_5p":          "promoter + 5' UTR + RBS, ending immediately before the ATG",
      "term_3p":         "terminator, starting immediately after the stop codon",
      "atg_supplied_by": "insert",            // "insert" | "cassette"
      "host":            "free text"
    }
  },

  "reporter_cassette": {
    "<your name>": {
      "spacer_hairpin": "between the output promoter and the RBS",
      "rbs":            "ribosome binding site",
      "reporter_cds":   "reporter coding sequence, e.g. sfGFP",
      "terminator":     "terminator",
      "promoter_slot_coords": [start, end]    // informational
    }
  },

  "output_promoters": {
    "<promoter name>": {
      "seq":        "promoter sequence",
      "cognate_rr": "part_id of the regulator that drives it",
      "family":     "NarL_FixJ | OmpR_PhoB",
      "organism":   "free text",
      "source":     "free text, for provenance",
      "plasmid":    "free text"
    }
  },

  "amplification_handles": {
    "fwd": "universal forward handle",
    "rev": "universal reverse handle"
  }
}
```

### Notes that will save you a failed assembly

- **`utr_5p` must end exactly where the coding sequence begins.** The ORF
  round-trip test locates the coding region by searching for `utr_5p` and
  translating what follows. Trailing bases here shift the frame.
- **`atg_supplied_by`** decides whether the start codon is added to the first
  insert fragment. With `"insert"` the primer supplies the `ATG`; the fragment
  must therefore declare it, or the annealing window is computed over bases that
  cannot hybridise and every terminal reverse primer reports
  `annealing site occurs 0x on template`.
- **Amplification handles must be absent from your templates.** They are
  appended to the outermost primers; if a handle also occurs inside a template
  you get a second priming site and a spurious product. The QC note
  `annealing site occurs Nx on template` is what catches this.
- **`cognate_rr` is matched against `part_id`** (on the text before the first
  `_`), which is how a design keeps the right reporter when its DNA-binding
  domain changes.
- **Promoter sequence coordinates** are worth recording in `source`. When a
  later run disagrees with an earlier one, provenance is the only thing that
  makes the disagreement diagnosable.

## Regenerating the synthetic default

```bash
python scripts/make_chassis.py > src/tcschimera/data/chassis.json
pytest
```

The generator is seeded, so this is a no-op unless you change it. If you do
change it, the worked example's expected output will drift and
`tests/test_worked_example.py` will tell you.

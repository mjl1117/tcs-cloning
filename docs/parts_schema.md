# Parts-table schema

The parts table is the hand-off point between a two-component-system genome-mining
pipeline and `tcschimera`. One row per protein. CSV or TSV, header required.

## Columns

| column | required | type | meaning |
|---|---|---|---|
| `part_id` | yes | str | unique, used verbatim in chimera names, LET names and oligo comments. Keep it short and free of `_` where possible (`_` separates fields in generated IDs). |
| `role` | yes | `SK` / `RR` | sensor histidine kinase or response regulator. |
| `protein_seq` | yes | str | full-length amino-acid sequence, no stop. |
| `nucleotide_seq` | no | str | CDS without stop. If given it must translate to `protein_seq` exactly; if absent the CDS is back-translated (see below). |
| `accession` | no | str | UniProt / RefSeq / your internal ID. Carried into the GenBank output. |
| `organism` | no | str | free text. |
| `family` | no | `NarL_FixJ` / `OmpR_PhoB` | RR only. Left blank it is detected by alignment score against the two reference regulators. |
| `donor_role` | no | `dbd` / `sensor` / `kinase` / `chassis` | what the part is allowed to contribute. Parts with no `donor_role` are still usable as explicit chassis or donors named in the config. |
| `cognate_promoter` | no | str | name of an output promoter in `data/chassis.json`, or `PROM:<sequence>` to supply one inline. Used to pick the reporter LET for designs that keep this RR's DBD. |
| `ligand` | no | str | free text, propagated to the assay plate so the induction panel is self-documenting. |
| `hamp_start`, `hamp_end` | SK donors: strongly recommended | int | 1-based HAMP domain bounds (Pfam PF00672 / InterPro IPR003660). |
| `tm_segments` | no | str | `start-end;start-end`, 1-based. Informational; the junction finder runs its own hydropathy scan when HAMP bounds are absent. |
| `rec_start`, `rec_end`, `dbd_start`, `dbd_end` | no | int | RR domain bounds, if your pipeline has them. Only used for reporting — the crossover itself is transferred by alignment, not from these. |
| `notes` | no | str | free text, carried into `designs.csv`. |

Unknown columns are ignored. Column names are matched case-insensitively against a
list of aliases (`id`, `name`, `locus_tag` → `part_id`; `aa`, `sequence`, `translation`
→ `protein_seq`; `dna`, `cds`, `nt_seq` → `nucleotide_seq`; and so on). Anything the
aliases miss can be mapped explicitly in the config:

```yaml
parts:
  path: mined_tcs.tsv
  column_map:
    locus: part_id
    pfam_hamp_start: hamp_start
```

## Validation

`tcschimera validate --parts <file>` reports two levels.

**Errors** (design refuses to run under `parts.strict: true`, and the part is skipped
otherwise): missing `part_id`/`role`/`protein_seq`; duplicate `part_id`; non-standard
residues; internal stop; a `nucleotide_seq` that does not translate to `protein_seq`;
an internal stop codon in a supplied `nucleotide_seq`.

**Warnings**: RR length outside 150-600 aa (not a canonical two-domain regulator); no `hamp_start`/`hamp_end` on an SK marked as a `sensor` or `kinase`
donor — the HAMP junction then falls back to a heuristic (DHp H-box localisation +
Kyte-Doolittle hydropathy + conserved-motif snapping) and every affected design is
flagged in `crossover_map.csv`; RR family not detected confidently; SK length outside 200-1400 aa;
domain coordinates outside the protein; missing `cognate_promoter` on an RR that will keep its own DBD.

## Back-translation

Rows without `nucleotide_seq` are back-translated with an *E. coli* K-12 usage table,
greedy by frequency with local repair. The repair pass clears, in priority order:
type IIS and common cloning sites (`BsaI BsmBI BbsI SapI NdeI XhoI SalI BamHI EcoRI`
by default, configurable), homopolymers longer than 6, 16-mers shared with anything
else in the same assembly (which would let SOE products cross-prime), and 60-nt GC
windows outside 30–70 %. Hard constraints are always cleared; a GC window that cannot
be satisfied without breaking a hard constraint is left in place and reported as a
warning in `qc_report.md`.

## Minimal example

```csv
part_id,role,protein_seq,accession,organism,donor_role,cognate_promoter,ligand,hamp_start,hamp_end
NarX,SK,MLKRCLS...,P0AFA2,E. coli K-12,chassis,,nitrate,176,228
NarL,RR,MSNQEPAT...,P0AF28,E. coli K-12,chassis,PdcuS,,,
YdfI,RR,MKSKILIV...,O05253,B. subtilis 168,dbd,PydfJ,,,
```

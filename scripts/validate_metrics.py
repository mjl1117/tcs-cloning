"""Does junction_identity discriminate compatible sensor-swap partners?

Design
------
Labels come from DIAMOND best-hit Swiss-Prot gene names. Peruzzi et al. 2023
report NarX paired with CusS, RssA and VanS as functional chimeras, so:

  positives  cross-gene pairs in {narX} x {cusS, rssA, vanS}
  background cross-gene pairs that are not a published pair
  control    same-gene pairs (homologues of one system)

The control is a sanity check with a known answer: if junction identity cannot
separate same-gene pairs from cross-gene pairs, it measures nothing at all.

These positives are a PROXY. A narX homologue from another organism is not
E. coli NarX, and compatibility is not guaranteed to transfer. But this is the
generalisation the screen itself relies on when it ranks homologues of
characterised systems, and it is far better powered than the two labelled
pairs available in the example table.

Summary statistic is AUC: the probability that a random positive pair scores
above a random background pair. 0.5 is no signal.
"""
from __future__ import annotations

import argparse
import random
import re
import statistics as st
from pathlib import Path

from tcschimera import candidates, hamp, register

POSITIVE_GENES = {"cuss", "rssa", "vans"}
ANCHOR_GENE = "narx"
WIDTHS = (4, 6, 8, 10, 15, 20, 25, 35)
SAMPLE_BACKGROUND = 2500
SAMPLE_CONTROL = 600
RNG = random.Random(7)


def best_hit_genes(path: Path) -> dict[str, str]:
    """{protein_id: gene}, first (best) DIAMOND line per query."""
    genes: dict[str, str] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8 or f[0] in genes:
                continue
            m = re.search(r"\bGN=(\S+)", f[7])
            if m:
                genes[f[0]] = m.group(1).lower()
    return genes


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reps", required=True,
                    help="FASTA of representative histidine kinases")
    ap.add_argument("--domtbl", required=True,
                    help="hmmsearch --domtblout over those sequences")
    ap.add_argument("--annotation", required=True,
                    help="DIAMOND Swiss-Prot TSV; gene names are read from GN= "
                         "in the stitle column and used as the labels")
    ap.add_argument("--anchor", default="narx",
                    help="gene whose published partners define the positives")
    ap.add_argument("--partners", default="cuss,rssa,vans",
                    help="comma-separated genes known to pair with --anchor")
    ap.add_argument("--sample", type=int, default=220,
                    help="background proteins to sample, for runtime")
    args = ap.parse_args(argv)

    global ANCHOR_GENE, POSITIVE_GENES
    ANCHOR_GENE = args.anchor.lower()
    POSITIVE_GENES = {g.strip().lower() for g in args.partners.split(",") if g.strip()}

    genes = best_hit_genes(Path(args.annotation))
    seqs = hamp.load_fasta(Path(args.reps))
    hits = hamp.from_domtbl(Path(args.domtbl))                  # package rule: longest, ali coords
    print(f"annotation {len(genes)} | sequences {len(seqs)} | HAMP calls {len(hits)}")

    # proteins that are named, have a sequence, and have HAMP coordinates
    usable = [p for p in hits if p in seqs and p in genes]
    by_gene: dict[str, list[str]] = {}
    for p in usable:
        by_gene.setdefault(genes[p], []).append(p)
    print(f"usable (named + HAMP + sequence): {len(usable)} across {len(by_gene)} genes")
    for g in sorted({ANCHOR_GENE} | POSITIVE_GENES):
        print(f"  {g}: {len(by_gene.get(g, []))}")

    # keep runtime sane: all focus-gene proteins plus a sample of the rest
    focus = {ANCHOR_GENE} | POSITIVE_GENES
    focus_p = [p for p in usable if genes[p] in focus]
    other_p = [p for p in usable if genes[p] not in focus]
    RNG.shuffle(other_p)
    subset = focus_p + other_p[:args.sample]
    print(f"\njunction-calling {len(subset)} proteins via map_sk_crossover ...")

    annot = {p: hits[p].coords for p in subset}
    J = candidates.call_junctions({p: seqs[p] for p in subset}, annot)
    print(f"  called {len(J)} ({len(subset) - len(J)} refused)")
    flagged = sum(1 for j in J.values() if not j.clean)
    print(f"  flagged {flagged}, clean {len(J) - flagged}")

    pids = [p for p in subset if p in J]
    pos, bg, ctl = [], [], []
    for i, a in enumerate(pids):
        for b in pids[i + 1:]:
            ga, gb = genes[a], genes[b]
            if ga == gb:
                ctl.append((a, b))
            elif ((ga == ANCHOR_GENE and gb in POSITIVE_GENES)
                  or (gb == ANCHOR_GENE and ga in POSITIVE_GENES)):
                pos.append((a, b))
            else:
                bg.append((a, b))
    RNG.shuffle(bg); RNG.shuffle(ctl)
    bg, ctl = bg[:SAMPLE_BACKGROUND], ctl[:SAMPLE_CONTROL]
    print(f"\npositives {len(pos)} | background {len(bg)} | same-gene control {len(ctl)}")
    if not pos:
        print("no positive pairs — cannot validate")
        return 1

    def window(pid: str, w: int, mask_motif: bool = False) -> str:
        j = J[pid].junction
        s = seqs[pid]
        lo, hi = max(0, j - 1 - w), min(len(s), j - 1 + w + 1)
        seg = list(s[lo:hi])
        if mask_motif:
            # blank the three motif residues, which are present by construction
            for off in (-1, 0, 1):
                k = (j - 1 + off) - lo
                if 0 <= k < len(seg):
                    seg[k] = "X"
        return "".join(seg)

    def auc(p_scores: list[float], n_scores: list[float]) -> float:
        wins = ties = 0
        for x in p_scores:
            for y in n_scores:
                if x > y:
                    wins += 1
                elif x == y:
                    ties += 1
        return (wins + 0.5 * ties) / (len(p_scores) * len(n_scores))

    al = candidates._aligner()

    def ident(pairs, w, mask=False):
        return [candidates.pct_identity(window(a, w, mask), window(b, w, mask), al)
                for a, b in pairs]

    print("\n" + "=" * 78)
    print("IDENTITY BY WINDOW HALF-WIDTH  (motif present, as the screen computes it)")
    print("=" * 78)
    print(f"{'w':>3} {'positives':>20} {'background':>20} {'same-gene':>14} {'AUC':>7}")
    for w in WIDTHS:
        ps, ns, cs = ident(pos, w), ident(bg, w), ident(ctl, w)
        a = auc(ps, ns)
        print(f"{w:3d} {st.mean(ps):8.1f} +-{st.stdev(ps):5.1f} "
              f"{st.mean(ns):8.1f} +-{st.stdev(ns):5.1f} "
              f"{st.mean(cs):8.1f}      {a:7.3f}")

    print("\n" + "=" * 78)
    print("SAME, WITH THE THREE MOTIF RESIDUES MASKED")
    print("(every junction carries N-x-(M/L/I/V) by construction, so those")
    print(" positions match for free and inflate identity in narrow windows)")
    print("=" * 78)
    print(f"{'w':>3} {'positives':>20} {'background':>20} {'AUC':>7}")
    for w in WIDTHS:
        ps, ns = ident(pos, w, True), ident(bg, w, True)
        print(f"{w:3d} {st.mean(ps):8.1f} +-{st.stdev(ps):5.1f} "
              f"{st.mean(ns):8.1f} +-{st.stdev(ns):5.1f} {auc(ps, ns):7.3f}")

    print("\n" + "=" * 78)
    print("CONTROL: can it separate same-gene from cross-gene at all?")
    print("=" * 78)
    for w in (10, 25):
        cs, ns = ident(ctl, w), ident(bg, w)
        print(f"  w={w:2d}  same-gene {st.mean(cs):5.1f}  cross-gene {st.mean(ns):5.1f}  "
              f"AUC {auc(cs, ns):.3f}")

    print("\n" + "=" * 78)
    print("DECOUPLING: is the junction window measuring AS-1 rather than sensor?")
    print("=" * 78)

    def sensor_tail(pid, n=100):
        return seqs[pid][:J[pid].junction - 1][-n:]

    sub = bg[:500]
    sens = [candidates.pct_identity(sensor_tail(a), sensor_tail(b), al) for a, b in sub]
    for w in (10, 25, 35):
        jun = ident(sub, w)
        mx, my = st.mean(jun), st.mean(sens)
        sx, sy = st.stdev(jun), st.stdev(sens)
        cov = sum((x - mx) * (y - my) for x, y in zip(jun, sens)) / (len(sub) - 1)
        print(f"  w={w:2d}  corr(junction identity, sensor identity) = {cov/(sx*sy):+.3f}")
    print("  (near 0 = the window is independent of sensor divergence, which is")
    print("   what restricting to the junction was supposed to achieve)")

    print("\n" + "=" * 78)
    print("ALL RANKING METRICS, WITH BOOTSTRAP 95% CI ON AUC")
    print("=" * 78)
    metrics: dict[str, tuple[list[float], list[float]]] = {}
    for w in (10, 25):
        metrics[f"junction_identity@w{w}"] = (ident(pos, w), ident(bg, w))
    metrics["motif_score"] = ([float(J[a].score + J[b].score) for a, b in pos],
                              [float(J[a].score + J[b].score) for a, b in bg])
    seam = lambda pr: [register.seam_character_match(
        seqs[a], J[a].junction, seqs[b], J[b].junction).fraction for a, b in pr]
    metrics["seam_fraction"] = (seam(pos), seam(bg))

    boot_rng = random.Random(11)
    print(f"{'metric':26s} {'AUC':>6} {'95% CI':>16}  verdict")
    for name, (P, N) in metrics.items():
        a = auc(P, N)
        boots = sorted(auc([P[boot_rng.randrange(len(P))] for _ in range(len(P))], N)
                       for _ in range(2000))
        lo, hi = boots[int(0.025 * len(boots))], boots[int(0.975 * len(boots))]
        verdict = ("above chance" if lo > 0.5 else
                   "below chance" if hi < 0.5 else
                   "NOT distinguishable from chance")
        print(f"{name:26s} {a:6.3f}  [{lo:.3f}, {hi:.3f}]  {verdict}")

    print("\nCaveats: labels are proxies (a narX homologue is not E. coli NarX);")
    print("the positive pairs derive from only three published chimeras, so they")
    print("are not independent and the CI understates biological uncertainty.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

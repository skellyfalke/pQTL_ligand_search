#!/usr/bin/env python3
"""Power analysis for the pQTL ligand-search design.

Three separate questions, with very different answers:
  A. per-variant trans-pQTL detection at the GEC thresholds (well powered)
  B. the pair-level success rate (23 pairs is thin)
  C. the conservation correlation (uninformative at 23 pairs)

Defaults match the deCODE analysis (Ferkingstad et al. 2021, N = 35,559).
"""
import math, argparse
from scipy import stats
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--n-individuals", type=int, default=35559)
ap.add_argument("--n-pairs", type=int, default=23)
ap.add_argument("--observed-successes", type=int, default=1)
ap.add_argument("--power", type=float, default=0.80)
a = ap.parse_args()

Z, N, NP, POW = stats.norm.ppf, a.n_individuals, a.n_pairs, a.power
zb = Z(POW)

print("=" * 76)
print(f"A. PER-VARIANT trans-pQTL DETECTION (N = {N:,})")
print("=" * 76)
print(f"{'threshold':>26} {'min R2':>10} {'beta (SD/allele) at MAF 0.05 / 0.25 / 0.50':>44}")
for label, alpha in [("0.05/100 (typical locus)", 0.05 / 100),
                     ("0.05/1000 (all loci)", 0.05 / 1000),
                     ("5e-8 (genome-wide)", 5e-8)]:
    r2 = (Z(1 - alpha / 2) + zb) ** 2 / N
    b = [math.sqrt(r2 / (2 * p * (1 - p))) for p in (0.05, 0.25, 0.50)]
    print(f"{label:>26} {r2:10.2e} {b[0]:14.3f} {b[1]:11.3f} {b[2]:11.3f}")

print()
print("=" * 76)
print(f"B. SUCCESS RATE (n = {NP} pairs, observed {a.observed_successes})")
print("=" * 76)
k = a.observed_successes
lo = stats.beta.ppf(0.025, k, NP - k + 1) if k > 0 else 0.0
hi = stats.beta.ppf(0.975, k + 1, NP - k)
print(f"observed {k}/{NP} = {100*k/NP:.1f}%   exact 95% CI {lo*100:.1f}% - {hi*100:.1f}%")
for p0 in (0.02, 0.05, 0.10, 0.15):
    print(f"   one-sided exact binomial vs {p0:.0%} background: p = {stats.binom.sf(k-1, NP, p0):.3f}")
print("\nminimum TRUE success rate detectable at 80% power (one-sided 0.05):")
for p0 in (0.05, 0.10, 0.20):
    crit = stats.binom.isf(0.05, NP, p0) + 1
    p1 = next((c for c in np.arange(p0, 1.0, 0.001)
               if stats.binom.sf(crit - 1, NP, c) >= POW), None)
    print(f"   vs p0 = {p0:.2f}: need >= {p1*100:.0f}%  (reject at >= {crit:.0f}/{NP})")
h = 2 * math.asin(math.sqrt(0.174)) - 2 * math.asin(math.sqrt(0.05))
print(f"\npairs needed to separate 17.4% from a 5% background: "
      f"{math.ceil(((Z(0.975)+zb)/h)**2)}")

print()
print("=" * 76)
print("C. CONSERVATION CORRELATION")
print("=" * 76)
def min_r(n):
    return math.tanh((Z(0.975) + zb) / math.sqrt(n - 3))
for n in (NP, 50, 100, 200, 270):
    print(f"   n = {n:>3}: minimum detectable |r| at 80% power = {min_r(n):.2f}")
print(f"\n   to detect r = 0.17 at 80% power: n = "
      f"{math.ceil(((Z(0.975)+zb)/math.atanh(0.17))**2 + 3)} pairs")
print(f"\n   GPCRdb catalogues 1022 ligand-receptor pairs; at the {23/12:.2f} pairs per")
print( "   receptor seen here, 47 pairs needs ~25 receptors on the proteomic panel")
print( "   and 270 pairs needs ~141.")

#!/usr/bin/env python3
"""Check immanc output against exact values computed by full enumeration.

Usage: exact_check.py DATAFILE OUTPUTFILE ALPHA REPLICATES

For small data sets the genotype distributions under each model can be
enumerated, giving exact ObsRatio, Alpha (P(LR <= observed) under the
sample's own population) and Power (P(LR <= alpha-quantile of the null)
under the immigrant model; when the quantile sits on an atom within Monte
Carlo error of alpha, the power at each such atom is accepted). ObsRatio must agree to 4 decimals; Alpha and
Power must agree within 4.5 Monte Carlo standard errors.
"""
import itertools
import math
import sys

datafile, outfile, alpha, reps = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])

# --- read data (same rules as immanc: first-appearance order) ---------------
inds, pops, marks, alleles, geno, indpop = [], [], [], {}, {}, {}
for line in open(datafile, encoding="utf-8"):
    t = line.split()
    if not t or t[0].startswith("%"):
        continue
    i, p, m, a1, a2 = t
    for lst, x in ((inds, i), (pops, p), (marks, m)):
        if x not in lst:
            lst.append(x)
    al = alleles.setdefault(m, [])
    for a in (a1, a2):
        if a not in al:
            al.append(a)
    geno[i, m] = (al.index(a1), al.index(a2))
    indpop[i] = p

count = {(p, m): [0] * len(alleles[m]) for p in pops for m in marks}
ntyped = {(p, m): 0 for p in pops for m in marks}
for (i, m), (a, b) in geno.items():
    count[indpop[i], m][a] += 1
    count[indpop[i], m][b] += 1
    ntyped[indpop[i], m] += 1


def p_own(g, c, n, k):
    a = 1.0 / k
    if g[0] == g[1]:
        return (c[g[0]] + a + 1) * (c[g[0]] + a) / ((2 * n + 2) * (2 * n + 1))
    return 2 * (c[g[0]] + a) * (c[g[1]] + a) / ((2 * n + 2) * (2 * n + 1))


def p_f1(g, c1, c2, n1, n2, k):
    f1 = [(x + 1.0 / k) / (2 * n1 + 1) for x in c1]
    f2 = [(x + 1.0 / k) / (2 * n2 + 1) for x in c2]
    if g[0] == g[1]:
        return f1[g[0]] * f2[g[0]]
    return f1[g[0]] * f2[g[1]] + f1[g[1]] * f2[g[0]]


def locus_table(g, gg, m, gen):
    """[(log-ratio, P under own pop g, P under alternative)] for each genotype."""
    k = len(alleles[m])
    c1, c2, n1, n2 = count[g, m], count[gg, m], ntyped[g, m], ntyped[gg, m]
    rows = []
    for a in range(k):
        for b in range(a, k):
            po = p_own((a, b), c1, n1, k)
            if gen == 0:
                palt_model = p_own((a, b), c2, n2, k)          # LR denominator
                palt_draw = palt_model                         # drawn from gg
            else:
                palt_model = po + 0.5 ** (gen - 1) * (p_f1((a, b), c1, c2, n1, n2, k) - po)
                palt_draw = palt_model                         # drawn from mixture
            rows.append((math.log(po) - math.log(palt_model), po, palt_draw))
    return rows


def lr_of(gt, g, gg, m, gen):
    k = len(alleles[m])
    c1, c2, n1, n2 = count[g, m], count[gg, m], ntyped[g, m], ntyped[gg, m]
    po = p_own(gt, c1, n1, k)
    if gen == 0:
        return math.log(po) - math.log(p_own(gt, c2, n2, k))
    return math.log(po) - math.log(po + 0.5 ** (gen - 1) * (p_f1(gt, c1, c2, n1, n2, k) - po))


def joint(g, gg, loci, gen):
    dist = [(0.0, 1.0, 1.0)]
    for m in loci:
        tab = locus_table(g, gg, m, gen)
        dist = [(l1 + l2, p1 * q1, p2 * q2) for (l1, p1, p2) in dist for (l2, q1, q2) in tab]
    return dist


def power_candidates(dist):
    """Exact power for each null atom the empirical alpha-quantile can land on.

    Power is a step function of the critical value. The program's critical
    value is the floor(n*alpha)-th smallest of n simulated ratios, so it can
    fall on any atom x whose null CDF straddles alpha within Monte Carlo
    error; the exact power is then P_alt(LR <= x).
    """
    dist = sorted(dist)
    tol = 4.5 * math.sqrt(alpha * (1 - alpha) / reps)
    cands, below, cum, cuma = [], 0.0, 0.0, 0.0
    i = 0
    while i < len(dist):
        j, x = i, dist[i][0]
        while j < len(dist) and dist[j][0] <= x + 1e-9 * (1 + abs(x)):
            cum += dist[j][1]
            cuma += dist[j][2]
            j += 1
        if below <= alpha + tol and cum >= alpha - tol:
            cands.append(cuma)
        below, i = cum, j
    return cands


def se(p):
    return math.sqrt(max(p * (1 - p), 1.0 / reps) / reps)


# --- parse program output --------------------------------------------------
text = open(outfile, encoding="utf-8").read().splitlines()
rows, matrix, gen = [], {}, None
for ln in text:
    t = ln.split()
    if ln.startswith(" Generation 0, (no mixture)"):
        gen = 0
    elif ln.startswith(" Mixture generation"):
        gen = int(t[2].rstrip(":"))
    elif ln.startswith(" Individual"):
        gen = None
    elif gen is not None and t and t[0] in pops and len(t) == len(pops) + 1:
        for gg, v in zip(pops, t[1:]):
            if v != "-":
                matrix[t[0], gg, gen] = float(v)
    elif len(t) >= 8 and t[0] in inds and t[1] in pops:
        rows.append((t[0], t[1], t[2], int(t[3]), float(t[4]), float(t[5]), float(t[6])))

bad = checked = 0
worst = 0.0


def check(label, got, exp, tol, mc=True):
    """mc: Monte Carlo estimate (tol = 4.5 SE); otherwise exact up to printing."""
    global bad, checked, worst
    checked += 1
    if mc:
        worst = max(worst, abs(got - exp) / tol * 4.5)
    if abs(got - exp) > tol:
        bad += 1
        print(f"  MISMATCH {label}: program {got:.4f}, exact {exp:.4f}")


def check_power(label, got, cands):
    best = min(cands, key=lambda pe: abs(got - pe) / (4.5 * se(pe)))
    check(label + (f" ({len(cands)} possible quantile atoms)" if len(cands) > 1 else ""),
          got, best, 4.5 * se(best))


for i, g, gg, gen, obs, a, pw in rows:
    loci = [m for m in marks if (i, m) in geno and ntyped[gg, m] > 0]
    lr = sum(lr_of(geno[i, m], g, gg, m, gen) for m in loci)
    dist = joint(g, gg, loci, gen)
    alpha_exact = sum(pn for l, pn, _ in dist if l <= lr + 1e-9)
    check(f"{i} vs {gg} gen {gen} ObsRatio", obs, lr, 5.01e-5, mc=False)
    check(f"{i} vs {gg} gen {gen} Alpha", a, alpha_exact, 4.5 * se(alpha_exact))
    check_power(f"{i} vs {gg} gen {gen} Power", pw, power_candidates(dist))

for (g, gg, gen), pw in matrix.items():
    loci = [m for m in marks if ntyped[g, m] > 0 and ntyped[gg, m] > 0]
    check_power(f"pair {g}->{gg} gen {gen} Power", pw, power_candidates(joint(g, gg, loci, gen)))

print(f"  {checked} values checked against exact enumeration, {bad} outside tolerance"
      f" (largest Monte Carlo deviation {worst:.1f} SE)")
sys.exit(1 if bad or not rows else 0)

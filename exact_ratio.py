"""Exact check of the explicit law in the paper "The approximation ratio of M-SERPT exceeds two".

Builds the finite-support law of the construction (scale v, K blocks, n atoms per block,
f = 10^-6 / v, eta = 10^-6, arrival rate lam = 1 - v^-K) as exact rational atoms and masses,
and computes from the atoms alone

    S(t) = P(X > t),  H(t) = E[(X - t)^+],  m = H / S,
    q(t) = 1 - lam E[min(X, t)],  tau(t) = (lam / 2) E[min(X, t)^2].

The mean response time of a band policy with cut points 0 = c_0 < ... < c_k = D is

    sum over bands (a, b] and atoms x in (a, b] of  P(X = x) (x / q(a) + tau(b) / (q(a) q(b)))

(SOAP formula, Scully, Harchol-Balter and Scheller-Wolf 2018, Theorem 5.5). M-SERPT is the band
policy whose cut points are the strict records of m; the comparison policy B cuts at the block starts.
Every term is computed exactly and rounded to a multiple of 10^-60, down for M-SERPT and up for B,
so the two printed sums are a lower bound for E[T_MSERPT] and an upper bound for E[T_B].

Usage: python exact_ratio.py [v] [KxN ...]      default: 13 200x200 (about ten minutes, standard library only)
"""
import sys
from fractions import Fraction

SCALE = 10 ** 60


def build(v, K, n, f, eta):
    h = Fraction(1, v)
    x = [1 - (1 - h) * Fraction(j, n) for j in range(n + 1)]
    s = [x[j] * (1 - eta * (1 - x[j])) for j in range(n)] + [f]
    atoms = []                      # (age, mass), ages increasing
    age = Fraction(0)
    block_starts = [Fraction(0)]
    for i in range(K):
        Hi, Si = h ** i, f ** i
        for j in range(n):
            age += Hi * (x[j] - x[j + 1]) / (Si * s[j])
            atoms.append((age, Si * s[j] - Si * s[j + 1]))
        block_starts.append(age)
    age += h ** K / f ** K
    atoms.append((age, f ** K))
    return atoms, block_starts, h


def tables(atoms, lam):
    N = len(atoms)
    ages = [a for a, _ in atoms]
    p = [m for _, m in atoms]
    sufP = [Fraction(0)] * (N + 1)
    sufPX = [Fraction(0)] * (N + 1)
    for k in range(N - 1, -1, -1):
        sufP[k] = sufP[k + 1] + p[k]
        sufPX[k] = sufPX[k + 1] + p[k] * ages[k]
    preX2 = [Fraction(0)] * (N + 1)
    for k in range(N):
        preX2[k + 1] = preX2[k] + p[k] * ages[k] ** 2

    def at(t, k):
        # values at age t, where exactly the first k atoms are <= t
        S = sufP[k]
        H = sufPX[k] - t * S
        tau = lam / 2 * (preX2[k] + t * t * S)
        return S, H, tau
    return ages, p, at


def rnd(z, up):
    if up is None:                  # exact, used only by the control
        return z
    q, r = divmod(z.numerator * SCALE, z.denominator)
    if up and r:
        q += 1
    return Fraction(q, SCALE)


def band_mean(ages, p, at, cuts, eps, lam, up):
    # cuts: increasing list of k (number of atoms <= cut age); age of cut k is 0 for k = 0, else ages[k-1]
    def qtau(k):
        t = Fraction(0) if k == 0 else ages[k - 1]
        _, H, tau = at(t, k)
        return eps + lam * H, tau
    T = Fraction(0)
    for ka, kb in zip(cuts[:-1], cuts[1:]):
        qa, _ = qtau(ka)
        qb, taub = qtau(kb)
        for k in range(ka, kb):
            T += rnd(p[k] * (ages[k] / qa + taub / (qa * qb)), up)
    return T


def run(v, K, n):
    f, eta = Fraction(1, 10 ** 6 * v), Fraction(1, 10 ** 6)
    atoms, block_starts, h = build(v, K, n, f, eta)
    eps = h ** K
    lam = 1 - eps
    ages, p, at = tables(atoms, lam)
    N = len(ages)
    tot = sum(p)
    mean = sum(a * m for a, m in zip(ages, p))
    assert tot == 1 and mean == 1, "mass or mean is not exactly 1"
    assert 1 - lam * mean == eps, "1 - rho is not exactly v^-K"
    assert ages[0] > 0 and all(ages[i] < ages[i + 1] for i in range(N - 1)), "ages not increasing"
    # control: one band is first-come first-served, mean E[X] + lam E[X^2] / (2 (1 - rho))
    EX2 = sum(a * a * m for a, m in zip(ages, p))
    pk = mean + lam * EX2 / (2 * (1 - lam * mean))
    assert band_mean(ages, p, at, [0, N], eps, lam, None) == pk, "band formula fails the control"
    # strict records of m among age 0 and the support points below the largest
    recs, best = [], Fraction(-1)
    for k in range(N):
        t = Fraction(0) if k == 0 else ages[k - 1]
        S, H, _ = at(t, k)
        if H / S > best:
            recs.append(k)
            best = H / S
    assert len(recs) == N, "not every candidate age is a strict record of m"
    pos = {a: i for i, a in enumerate(ages)}
    block_cuts = [0 if b == 0 else pos[b] + 1 for b in block_starts] + [N]
    T_ms = band_mean(ages, p, at, recs + [N], eps, lam, False)   # lower bound for E[T_MSERPT]
    T_b = band_mean(ages, p, at, block_cuts, eps, lam, True)      # upper bound for E[T_B]
    print("v=%d K=%d n=%d atoms=%d mass=1 mean=1 1-rho=v^-K  records=%d  blocks=%d" % (
        v, K, n, N, len(recs), len(block_cuts) - 1))
    print("  lower bound for E[T_MSERPT] ~ %.12f   upper bound for E[T_B] ~ %.12f   their ratio ~ %.10f" % (
        float(T_ms), float(T_b), float(T_ms / T_b)))
    print("  (decimals above are rounded floats; the exact comparisons follow)")
    print("  exact: E[T_MSERPT] > 2 E[T_B]: %s   E[T_MSERPT] > 2.0024 E[T_B]: %s   control: PASS" % (
        T_ms > 2 * T_b, 10000 * T_ms > 20024 * T_b))
    sys.stdout.flush()


if __name__ == "__main__":
    v = int(sys.argv[1]) if len(sys.argv) > 1 else 13
    sizes = sys.argv[2:] or ["200x200"]
    for arg in sizes:
        K, n = (int(z) for z in arg.split("x"))
        run(v, K, n)

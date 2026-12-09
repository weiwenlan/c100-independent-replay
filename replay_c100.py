"""Independent replay of finite-patch Fourier certificates for C_100
(density of planar sets avoiding a unit equilateral triangle).

Written from the mathematical statement in the certificate READMEs only,
without reusing the submitters' verification code.  Usage:

    python replay_c100.py CERT.json [CERT2.json ...]

Checks, for every certificate:
  1. exact arithmetic in Q(sqrt(-3), sqrt(-11)): unit triangles, pair radii;
  2. every congruence class (rotations, translations AND reflections) of
     subsets of size >= 3 has total weight 0;
  3. B = max of the weight polynomial over all triangle-free masks
     (subset-sum transform over all 2^n masks, plus a direct spot check);
  4. H(t) = sum_r w_r J0(r t) >= a on [0, T] by Arb ball arithmetic with
     an adaptive second-order remainder, and on [T, inf) via |J0(x)| <= x^-1/2;
  5. the exact rational density inequality at the claimed upper bound u.
"""
import json
import random
import sys
from fractions import Fraction as Q
from itertools import combinations

import numpy as np
from flint import arb, ctx

ctx.prec = 160

# ---------------------------------------------------------------------------
# Exact field K = Q(al, be), al = sqrt(-3), be = sqrt(-11), ga = al*be.
# Element = (c0, c_al, c_be, c_ga) with Fractions.  ga^2 = 33.
# ---------------------------------------------------------------------------


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def mul(x, y):
    a0, a1, a2, a3 = x
    b0, b1, b2, b3 = y
    # al^2=-3, be^2=-11, al*be=ga, al*ga=-3be, be*ga=-11al, ga^2=33
    c0 = a0 * b0 - 3 * a1 * b1 - 11 * a2 * b2 + 33 * a3 * b3
    c1 = a0 * b1 + a1 * b0 - 11 * (a2 * b3 + a3 * b2)
    c2 = a0 * b2 + a2 * b0 - 3 * (a1 * b3 + a3 * b1)
    c3 = a0 * b3 + a3 * b0 + a1 * b2 + a2 * b1
    return (c0, c1, c2, c3)


def s_al(x):  # al -> -al
    return (x[0], -x[1], x[2], -x[3])


def s_be(x):  # be -> -be
    return (x[0], x[1], -x[2], -x[3])


def conj(x):  # complex conjugation: al -> -al, be -> -be
    return (x[0], -x[1], -x[2], x[3])


def inv(x):
    rest = mul(mul(s_al(x), s_be(x)), conj(x))
    n = mul(x, rest)
    assert n[1] == n[2] == n[3] == 0 and n[0] != 0
    return tuple(c / n[0] for c in rest)


ONE = (Q(1), Q(0), Q(0), Q(0))
OMEGA = (Q(1, 2), Q(1, 2), Q(0), Q(0))      # (1 + sqrt(-3)) / 2
ETA = (Q(5, 6), Q(0), Q(1, 6), Q(0))        # (5 + sqrt(-11)) / 6
OMEGA_ETA = mul(OMEGA, ETA)


def point(a, b, c, e):
    terms = [(a, ONE), (b, OMEGA), (c, ETA), (e, OMEGA_ETA)]
    z = (Q(0),) * 4
    for k, v in terms:
        z = add(z, tuple(k * t for t in v))
    return z


def sqdist(p, q):
    d = sub(p, q)
    n = mul(d, conj(d))
    assert n[1] == n[2] == 0  # real: c0 + c_ga * ga, ga = -sqrt(33)
    return (n[0], n[3])


def radius_arb(d2):
    c0, cg = d2  # value = c0 + cg * ga, ga = al*be = -sqrt(33)
    v = arb(c0.numerator) / c0.denominator - arb(cg.numerator) / cg.denominator * arb(33).sqrt()
    assert v > 0
    return v.sqrt()


# ---------------------------------------------------------------------------


def bits(mask, n):
    return [i for i in range(n) if mask >> i & 1]


def geometry(pts):
    """Exact squared distances, unit triangles, and a congruence key.

    canon(S) = (d, min over frames) where d is a canonical pair distance of S
    (the lexicographically least exact representation, which depends only on
    the value) and frames are the ordered pairs (p, q) of S at distance d,
    each read in both orientations: sorted {(z-p)/(q-p)} or its conjugate.
    Equal keys <=> S, S' related by a rotation/reflection plus translation."""
    n = len(pts)
    D = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j:
                D[i][j] = sqdist(pts[i], pts[j])
    unit = (Q(1), Q(0))
    for i, j in combinations(range(n), 2):
        assert D[i][j] != (Q(0), Q(0)), "repeated point"
    tris = [(i, j, k) for i, j, k in combinations(range(n), 3)
            if D[i][j] == D[i][k] == D[j][k] == unit]
    R = {}
    for p in range(n):
        for q in range(n):
            if p != q:
                iv = inv(sub(pts[q], pts[p]))
                R[p, q] = [mul(sub(pts[z], pts[p]), iv) for z in range(n)]

    def canon(S):
        dmin = min(D[i][j] for i, j in combinations(S, 2))
        best = None
        for p in S:
            for q in S:
                if p != q and D[p][q] == dmin:
                    r = R[p, q]
                    for f in (lambda x: x, conj):
                        key = tuple(sorted(f(r[z]) for z in S))
                        if best is None or key < best:
                            best = key
        return (dmin, best)

    return D, tris, canon


def spectral_floor_ok(rad, a, T=512):
    """Certify H(t) = sum w J0(r t) >= a for all t >= 0.  rad: [(r_arb, w)].
    Every acceptance is a certain Arb comparison; uncertainty bisects, and
    exhausting the depth budget rejects.  Returns (intervals, min slack)."""
    M2 = sum((r * r) * abs(w) for r, w in rad) / 2          # |J0''| <= 1/2
    aa = arb(a.numerator) / a.denominator if isinstance(a, Q) else arb(a)

    def H(t):
        return sum((r * t).bessel_j(0) * w for r, w in rad)

    def dH(t):
        return -sum((r * t).bessel_j(1) * (r * w) for r, w in rad)

    stack = [(Q(0), Q(T))]
    count, worst = 0, None
    while stack:
        lo, hi = stack.pop()
        m, d = (lo + hi) / 2, (hi - lo) / 2
        ma, da = arb(m.numerator) / m.denominator, arb(d.numerator) / d.denominator
        hm = H(ma)
        lb = hm - abs(dH(ma)) * da - M2 * da * da / 2
        if lb >= aa:
            count += 1
            gap = (lb - aa).lower()
            worst = gap if worst is None or gap < worst else worst
        else:
            assert not (hm < aa), f"H({float(m)}) < a"
            assert d > Q(1, 2**40), "bisection too deep"
            stack += [(lo, m), (m, hi)]
    # tail: energy argument gives |J0(x)| <= x^-1/2 for x >= 1
    J0, J1 = arb(1).bessel_j(0), arb(1).bessel_j(1)
    energy = arb(5) / 4 * J0 * J0 + (J0 / 2 - J1) ** 2
    assert energy < 1
    assert all(r * T >= 1 for r, _ in rad)
    tail = sum(abs(w) / (r * T).sqrt() for r, w in rad)
    assert tail <= -aa, "tail bound fails"
    return count, worst, tail


def replay(path):
    cert = json.load(open(path))
    u = Q(cert["upper_bound"])
    a = int(cert["spectral_floor"])
    (patch,) = cert["patches"]
    pts = [point(*map(Q, p)) for p in patch["points"]]
    n = len(pts)
    terms = [(int(m), int(c)) for m, c in patch["terms"]]
    assert u > 0
    assert all(0 < m < 1 << n for m, c in terms if c), "empty or out-of-range subset"
    assert sum(abs(c) for _, c in terms) < 2**62, "int64 subset-sum could overflow"
    print(f"== {path}\n   patch {patch['name']}: n={n}, nonzero terms={sum(1 for _, c in terms if c)}")

    D, tris, canon = geometry(pts)
    print(f"   unit equilateral triangles: {len(tris)}")

    K = 0
    pair_w = {}
    classes = {}
    for m, c in terms:
        if not c:
            continue
        S = bits(m, n)
        if len(S) == 1:
            K += c
        elif len(S) == 2:
            pair_w[D[S[0]][S[1]]] = pair_w.get(D[S[0]][S[1]], 0) + c
        else:
            k = canon(S)
            classes[k] = classes.get(k, 0) + c
    bad = [k for k, v in classes.items() if v != 0]
    assert not bad, f"{len(bad)} congruence classes with nonzero total"
    H0 = sum(pair_w.values())
    print(f"   K={K}, H(0)={H0}, distinct pair radii={len(pair_w)}, "
          f"higher congruence classes={len(classes)} (all sum to 0)")

    # --- patch maximum over triangle-free masks -------------------------
    g = np.zeros(1 << n, dtype=np.int64)
    for m, c in terms:
        g[m] += c
    for i in range(n):
        g = g.reshape(-1, 2, 1 << i)
        g[:, 1, :] += g[:, 0, :]
        g = g.reshape(-1)
    idx = np.arange(1 << n, dtype=np.int64)
    ok = np.ones(1 << n, dtype=bool)
    for t in tris:
        tm = sum(1 << v for v in t)
        ok &= (idx & tm) != tm
    B = int(g[ok].max())
    rng = random.Random(0)
    adm = np.flatnonzero(ok)
    Mstar = int(adm[g[ok].argmax()])
    for M in [Mstar] + [int(x) for x in rng.sample(list(adm), 200)]:
        assert sum(c for m, c in terms if m & M == m) == g[M]
    print(f"   admissible masks={int(ok.sum())}, B={B}")

    # --- spectral floor -------------------------------------------------
    rad = [(radius_arb(d2), w) for d2, w in pair_w.items()]
    T = 512
    count, worst, tail = spectral_floor_ok(rad, a, T)
    print(f"   H(t) >= a={a} on [0,{T}] in {count} intervals (min slack {float(worst):.4g}); "
          f"tail sum|w|/sqrt(rT)={float(tail.mid()):.6g} <= {-a}")

    # --- exact density inequality ---------------------------------------
    assert H0 - a > 0 and K + a + u * (H0 - a) > 0
    margin = u * (K + a + u * (H0 - a)) - B
    assert margin >= 0
    print(f"   density margin at u={u}: {margin} (~{float(margin):.6f})  PASS")
    return dict(file=path, n=n, triangles=len(tris), K=K, H0=H0, a=a, B=B, argmax_mask=Mstar,
                radii=len(pair_w), classes=len(classes), intervals=count,
                u=str(u), margin=str(margin),
                pair_weights_144r2={f"{144 * d2[0]}{'+' if d2[1] <= 0 else '-'}{abs(144 * d2[1])}*sqrt33": w
                                    for d2, w in sorted(pair_w.items())},
                _pair_w=pair_w)


if __name__ == "__main__":
    out = [replay(p) for p in sys.argv[1:]]
    for o in out:
        o.pop("_pair_w")
    print(json.dumps(out, indent=1))

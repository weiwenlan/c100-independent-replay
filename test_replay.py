"""Controls for replay_c100.py (run: python test_replay.py CERT.json).

Each check fails loudly if the verifier would accept something it must not,
or reject something it must accept."""
import copy
import json
import math
import os
import random
import sys
import tempfile
from fractions import Fraction as Q
from itertools import combinations, permutations

from flint import arb

import replay_c100 as rc

CERT = json.load(open(sys.argv[1]))


def run(cert):
    fd, p = tempfile.mkstemp(suffix=".json")
    with os.fdopen(fd, "w") as f:
        json.dump(cert, f)
    try:
        return rc.replay(p)
    finally:
        os.remove(p)


def must_fail(name, cert):
    try:
        run(cert)
    except AssertionError as e:
        print(f"OK   reject {name} ({str(e)[:50]})")
    else:
        raise SystemExit(f"FAIL {name}: corrupted certificate accepted")


def must_pass(name, cert):
    run(cert)
    print(f"OK   accept {name}")


# 1. analytic calibration: inf J0 = J0(j_{1,1}) = -0.402759...
assert rc.spectral_floor_ok([(arb(1), 1)], Q(-40276, 100000))
try:
    rc.spectral_floor_ok([(arb(1), 1)], Q(-40275, 100000))
    raise SystemExit("FAIL calibration: accepted a above inf J0")
except AssertionError:
    print("OK   calibration: inf J0 in (-0.40276, -0.40275)")

# 2. congruence key vs brute-force bijections, invariance, and scaling
pts = [rc.point(*map(Q, p)) for p in CERT["patches"][0]["points"]]
n = len(pts)
D, _, canon = rc.geometry(pts)
rng = random.Random(1)
checked = agree = 0
for k in (3, 4, 5):
    groups = {}
    for S in combinations(range(n), k):
        groups.setdefault(tuple(sorted(D[i][j] for i, j in combinations(S, 2))), []).append(S)
    hard = [g for g in groups.values() if len(g) > 1]  # same distance multiset
    for _ in range(3000):
        S, T = rng.sample(rng.choice(hard), 2)
        brute = any(all(D[S[i]][S[j]] == D[T[pi[i]]][T[pi[j]]] for i, j in combinations(range(k), 2))
                    for pi in permutations(range(k)))
        assert brute == (canon(S) == canon(T)), (S, T)
        checked += 1
        agree += brute
print(f"OK   congruence key matches brute force on {checked} same-distance-multiset pairs "
      f"({agree} congruent, {checked - agree} not)")

S = rng.sample(range(n), 5)
img = {
    "rot omega": [rc.mul(pts[i], rc.OMEGA) for i in S],
    "rot eta + shift": [rc.add(rc.mul(pts[i], rc.ETA), rc.point(2, -1, 3, 0)) for i in S],
    "reflect": [rc.add(rc.conj(pts[i]), rc.point(0, 1, 0, 1)) for i in S],
}
for name, Z in img.items():
    _, _, c2 = rc.geometry([pts[i] for i in S] + Z)
    assert c2(list(range(5))) == c2(list(range(5, 10))), name
_, _, c2 = rc.geometry([pts[i] for i in S] + [rc.mul(pts[i], rc.add(rc.ONE, rc.OMEGA)) for i in S])
assert c2(list(range(5))) != c2(list(range(5, 10)))
print("OK   key invariant under rotation/translation/reflection, changes under scaling by 1+omega")

# 3. baseline and exact clearing threshold u*
base = run(CERT)
K, H0, a, B = base["K"], base["H0"], base["a"], base["B"]
ustar = (-(K + a) + math.sqrt((K + a) ** 2 + 4 * (H0 - a) * B)) / (2 * (H0 - a))
for delta, ok in ((2e-9, True), (-2e-9, False)):
    c = copy.deepcopy(CERT)
    c["upper_bound"] = str(Q(round((ustar + delta) * 10**12), 10**12))
    (must_pass if ok else must_fail)(f"u = u* {delta:+g}", c)

# 4. tamper that keeps every congruence class at zero but raises B
Mstar = base["argmax_mask"]
inside = [t for t in combinations(range(n), 3) if all(Mstar >> v & 1 for v in t)]
outside = [t for t in combinations(range(n), 3) if not all(Mstar >> v & 1 for v in t)]
side = lambda t: sorted(D[i][j] for i, j in combinations(t, 2))
s_in, s_out = next((s, t) for s in inside for t in outside if side(s) == side(t))
c = copy.deepcopy(CERT)
c["patches"][0]["terms"] += [[sum(1 << v for v in s_in), 10**6], [sum(1 << v for v in s_out), -10**6]]
must_fail("class-neutral weight shift into the maximiser", c)

# 5. geometry tampering, spectral floor, overflow
c = copy.deepcopy(CERT)
c["patches"][0]["points"][0][0] += 1
must_fail("point 0 translated by 1", c)

# spectral floor just above a grid value of H: must be rejected
rad = []
for d2, w in base["_pair_w"].items():
    rad.append((rc.radius_arb(d2), w))
grid = [(sum(float((r * arb(t)).bessel_j(0).mid()) * w for r, w in rad), t) for t in
        (j / 256 for j in range(0, 256 * 64))]
hmin, tmin = min(grid)
c = copy.deepcopy(CERT)
c["spectral_floor"] = str(math.ceil(hmin) + 1)
must_fail(f"spectral floor raised to H({tmin:.4f})+1 = {math.ceil(hmin) + 1}", c)
c = copy.deepcopy(CERT)
c["patches"][0]["terms"].append([1, 2**62])
must_fail("int64 overflow guard", c)
print("all controls passed")

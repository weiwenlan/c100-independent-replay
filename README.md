# Independent replay of the C₁₀₀ certificates

Second-party replay, written from scratch, of the four finite-patch Fourier certificates recorded or proposed for
[constant 100a](https://teorth.github.io/optimizationproblems/constants/100a.html): the density of planar sets
avoiding a unit equilateral triangle. The code was written from the mathematical statements in the submitters'
READMEs and papers. It reuses none of their verification code.

## Results

| Certificate (pinned) | SHA-256 | n | Triangles | Admissible | B | K | H(0) | a | Exact margin at u | Result |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| Röhrig, `certificate.json` @ [`73a83f7`](https://github.com/AndreRoehrig/optimization-constants-certificates/tree/73a83f74e7b908fce1d4e9a319edb1a24a1089ae/unit-equilateral-density), u = 554087/10⁶ | `9ed7610e…66e96a` | 18 | 13 | 88,830 | 55,408,608 | 107,284,231 | −7,284,233 | −7,284,494 | 26405356331509/10¹² | PASS |
| Pinho, `c100_p21_final.json` @ [`9fc6c4c`](https://github.com/rpinho/c100-triangle-certificate/tree/9fc6c4c26915cf9631688fccb841da9d5d659730), u = 276167/500000 | `d233ba0d…626af5` | 21 | 20 | 435,768 | 148,162,899 | 100,000,000 | 342,680,967 | −46,965,351 | 56574092087351/(1.25·10¹¹) | PASS |
| Eriksson, `cert_p21_deadcenter.json` @ [`1938400`](https://github.com/lluiseriksson/equilateral-triangle-density-c100/tree/19384005f81dc6a36a0f7da86d6a802f23c615f5), u = 552712/10⁶ | `4b2f81bd…f651a5` | 21 | 16 | 559,888 | 33,213,065 | 9,999,999 | 99,119,544 | −10,493,067 | 433794293731/(1.5625·10¹⁰) | PASS |
| Eriksson, `cert_p20_swap2.json` @ `1938400`, u = 5529/10⁴ | `4b11f49e…a56fd8d` | 20 | 13 | 325,224 | 34,022,942 | 10,000,000 | 101,516,860 | −10,273,070 | 814520113/10⁷ | PASS |

For the Eriksson certificates, `a = −w0`, and his `C = H(0) + w0` and `M_sum = B`. Every number above agrees exactly
with the value the submitter states. In the Röhrig case, all 20 rows of his `(144r², w_r)` table also match
(`check_embedding.py`).

## What is checked, and how it differs from the submitters' code

1. **Exact geometry** in `Q(√−3, √−11)`, using the basis `{1, √−3, √−11, √−3·√−11}`. Inverses are products of
   the three Galois conjugates. `|z|² = z·z̄`. The unit triangles are recomputed from the coordinates and never read
   from the certificate.
2. **Congruence classes with reflections** use a different invariant from both submitters. A subset `S` gets the key
   `(d, min over frames and orientations of sorted{(z−p)/(q−p)})`, taken over the ordered pairs `(p, q)` of `S` at a
   canonical distance `d`, with the complex conjugate as the second orientation. Equal keys hold exactly when the
   subsets differ by an element of `O(2) ⋉ R²`. Every class of size ≥ 3 must sum to 0. For Eriksson's files, his
   class grouping is discarded and all subsets are regrouped.
3. **Patch maximum B**: a subset-sum transform over all `2ⁿ` masks, maximised over triangle-free masks. It is then
   checked by direct summation at the maximiser and at 200 random admissible masks, and guarded against int64
   overflow.
4. **Spectral floor `H(t) = Σ w_r J₀(r t) ≥ a` for all t ≥ 0**. On `[0, 512]` the check bisects adaptively with
   160-bit Arb balls and the lower bound `H(m) − |H′(m)|δ − M₂δ²/2`, where `M₂ = Σ|w_r| r²/2` (from `|J₀″| ≤ 1/2`).
   Only certain comparisons are accepted. On `[512, ∞)` it uses `|J₀(x)| ≤ x^{−1/2}` for `x ≥ 1`, which follows from
   the energy argument for `√x J₀(x)` with an Arb check of `E(1) < 1`.
5. **The density inequality** `u(K + a + u(H(0) − a)) − B ≥ 0` is checked in exact rationals, together with
   `u > 0`, `H(0) − a > 0` and `K + a + u(H(0) − a) > 0`.

## Controls (`test_replay.py`)

These run on each certificate, and all of them pass:

- **Calibration of the analytic chain**: `H = J₀` gives `inf J₀ ∈ (−0.40276, −0.40275)`.
- **Congruence key against brute force**: 9,000 subset pairs of size 3–5 that share a distance multiset are compared
  with an exhaustive bijection search. The key is invariant under ω-rotation, η-rotation plus translation, and
  reflection. It changes under scaling by 1+ω.
- **Clearing threshold**: the certificate passes at `u* + 2·10⁻⁹` and is rejected at `u* − 2·10⁻⁹`.
- **The following tampered certificates are rejected**:
  - a weight shift that keeps every congruence class at zero but moves weight into the maximiser, so B rises;
  - one point translated;
  - the spectral floor raised to just above a sampled value of `H`;
  - weights that would overflow int64.

## Reproduce

```sh
pip install python-flint==0.9.0 numpy==2.4.6       # Python 3.11
python replay_c100.py roehrig/certificate.json pinho/c100_p21_final.json
python convert_eriksson.py cert_p21_deadcenter.json p21.json   # Eriksson format -> flat terms
python replay_c100.py p21.json
python test_replay.py roehrig/certificate.json
python check_embedding.py roehrig/certificate.json roehrig/README.md
```

A full replay of all four certificates takes about 30 s on a laptop. The output is in `results_log.txt`.

## AI disclosure

This replay was carried out with AI assistance: GitHub Copilot wrote the code and ran it, and Claude Fable 5.2
reviewed the argument and suggested the controls. It was prepared under the direction of the repository owner, who
reviewed it.

"""Convert an Eriksson-format C_100 certificate (singletons / pairs /
congruence_classes, w0) into the flat {points, terms} format consumed by
replay_c100.py.  The submitted congruence grouping is discarded: every
subset weight is emitted as a plain term and regrouped independently."""
import json
import sys

src = json.load(open(sys.argv[1]))
(pts,) = src["probes"]
terms = {}


def put(mask, w):
    terms[mask] = terms.get(mask, 0) + w


for probe, mask, w in src["singletons"]:
    assert probe == 0 and bin(mask).count("1") == 1
    put(mask, w)
for probe, mask, _dist, w in src["pairs"]:
    assert probe == 0 and bin(mask).count("1") == 2
    put(mask, w)
for cls in src["congruence_classes"]:
    for t in cls:
        assert t["probe"] == 0 and len(set(t["verts"])) == len(t["verts"]) >= 3
        put(sum(1 << v for v in t["verts"]), t["weight"])

out = {
    "upper_bound": f"{src['upper_bound_num']}/{src['upper_bound_den']}",
    "spectral_floor": str(-src["w0"]),
    "patches": [{"name": src["name"], "points": pts,
                 "terms": [[m, w] for m, w in sorted(terms.items()) if w]}],
}
json.dump(out, open(sys.argv[2], "w"))
print(f"{src['name']}: {len(out['patches'][0]['terms'])} terms, claimed M={src['M_sum']}, "
      f"K={src['K_sing']}, C={src['C']}")

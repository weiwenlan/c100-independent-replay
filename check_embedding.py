"""Cross-check the sqrt(33) embedding: compare our exact pair-radius table
with the (A, B, w_r) table printed in Roehrig's README (144 r^2 = A + B sqrt33)."""
import re
import sys

import replay_c100 as rc

cert, readme = sys.argv[1], sys.argv[2]
mine = rc.replay(cert)["pair_weights_144r2"]
rows = re.findall(r"^\| (\d+) \| (-?\d+) \| (-?\d+) \|$", open(readme, encoding="utf-8").read(), re.M)
theirs = {f"{A}{'+' if int(B) >= 0 else '-'}{abs(int(B))}*sqrt33": int(w) for A, B, w in rows}
assert len(rows) == 20 and mine == theirs, (mine, theirs)
print(f"OK   all {len(rows)} (radius, weight) rows match the published table")

"""Cross the two repeating receipt clocks with the symmetric price."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "rig.py"))
P, Y, G = RIG["P"], RIG["Y"], RIG["G"]
T, B, R, N, O, K = 33363973, 33363974, 32674305, 33358336, 32676864, 32676871
LINE = (T, B, P, Y, R)
CIRCUITS = {144: LINE, 368: (*LINE, N)}
BATCH = {P: (0, 1, 2, 3, 4, 413, 414, 415), Y: (0, 1, 7, 8, 9)}
HELD = {P: (0, 1, 30, 90, 180, 216, 217, 360), Y: (0, 1, 30, 90, 180, 360, 576, 577)}
EDGES = {u: G["PEERS"](u) for u in (*LINE, N, K)}
assert set(EDGES[K]).isdisjoint(CIRCUITS[368])
assert set(G["PEERS"](O)).intersection(EDGES) == {K, R}

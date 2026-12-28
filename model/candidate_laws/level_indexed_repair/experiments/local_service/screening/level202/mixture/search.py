"""Find a mixed 7 and 18 exposure reproducing the measured pair without funding 3."""

from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def walk(hands, edges, source, gates):
    u = source
    while u < len(hands) and u not in (0, 5):
        k = hands[u]
        hands[u] = (k + 1) % 3
        u = edges[u][k]
    if u in (0, 5):
        gates[int(u == 5)] += 1


def search(opening, edges, wanted, center):
    # Start below the harmonic estimate. Stabilizing one grant at a time also
    # permits reusing identical prefixes before testing nearby integer mixtures.
    x, y = map(round, center)
    lo, base = max(x - 65, 0), max(y - 130, 0)
    h = opening.copy()
    g = [0, 0]
    for _ in range(lo):
        walk(h, edges, 7, g)
    for _ in range(base):
        walk(h, edges, 18, g)
    hits = []
    for n in range(lo, x + 66):
        t = h.copy()
        out = g.copy()
        for k in range(base, y + 131):
            if out == wanted:
                hits.append([n, k])
            if out[0] > wanted[0] or out[1] > wanted[1]:
                break
            walk(t, edges, 18, out)
        walk(h, edges, 7, g)
    return sorted(hits, key=lambda z: (sum(z), z))


if __name__ == "__main__":
    import sys

    sys.path.insert(0, str(HERE.parent))
    from forecast import calibration

    data = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    raw = json.loads(gzip.decompress((HERE / "columns.json.gz").read_bytes()))
    edges = calibration()[1]
    a, b, c, d = [
        Fraction(col[s], raw["scale"]) for col in raw["columns"] for s in (7, 18)
    ]
    phase = next(
        t["phases"][0]
        for t in data["trials"]
        if t["source"] == 3 and t["dose"] and t["release"] == [0, 5]
    )
    wanted = [len(bytes.fromhex(phase["gateNeighbourBooks"][str(g)])) for g in (0, 5)]
    x, y = wanted
    hits = search(
        data["openingHand"],
        edges,
        wanted,
        [(d * x - b * y) / (a * d - b * c), (a * y - c * x) / (a * d - b * c)],
    )
    assert hits[0] == [15182, 1848]
    print("First match in the finite search window:", hits[0])

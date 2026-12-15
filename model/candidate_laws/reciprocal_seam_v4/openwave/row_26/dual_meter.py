"""Two local pass bits give the Fisher cost for shifting paired colour answers."""

from itertools import combinations
import json
from pathlib import Path

import sympy as s

from . import held_pressure, mirror_ranges

OUT = Path(__file__).with_suffix(".json")
SPOKES = (s.eye(6) - s.eye(6)[:, ::-1])[:3, :] / 2
REQUESTS = {str(k): s.Matrix([1, 0, k]) / 5 for k in (1, -1)}


def gram(rates):
    e = s.eye(6)
    for (i, j), r in zip(combinations(range(6), 2), rates, strict=True):
        e[i, j] = e[j, i] = s.Rational(r)
    return SPOKES * e * SPOKES.T


def encode(g):
    # Requested conditional shift of the normalized contrast is 2s/sqrt(3).
    assert min(g[:k, :k].det() for k in range(1, 4)) > 0
    rows = {}
    for name, request in REQUESTS.items():
        a = g.inv() * request
        assert sum(abs(x) for x in a) <= s.Rational(9, 10)
        joint = s.Rational(1, 4) + (request.dot(a)) / 3
        rows[name] = dict(lottery=list(map(str, a)), both_pass=str(joint))
    diff = s.Rational(rows["1"]["both_pass"]) - s.Rational(rows["-1"]["both_pass"])
    return dict(
        gram=[list(map(str, row)) for row in g.tolist()],
        requests=rows,
        difference=str(diff),
    )


def receipt():
    p = json.loads(held_pressure.OUT.read_bytes())
    m = json.loads(mirror_ranges.OUT.read_bytes())
    assert (
        p["pair_order"]
        == m["pair_order"]
        == [str(i) + str(j) for i, j in combinations(range(6), 2)]
    )
    assert p["holders"] == m["holders"]
    assert p["arms"][1]["equal"] == m["balanced"]["equal"]
    return {
        "holders": p["holders"],
        "requested_s": {name: list(map(str, q)) for name, q in REQUESTS.items()},
        "pressure_dial": {row["dial"]: encode(gram(row["equal"])) for row in p["arms"]},
        "steady_1/9": encode(gram(m["nearby"]["equal"])),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")

"""Mirror field readings at a common first contact on two catalogue paths."""

from hashlib import sha256
import json
from math import nextafter, inf
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as dyn

OUT = Path(__file__).with_suffix(".json")
V, U, L = 0, 4, 5
WORDS = {
    "original": (L, L, V, V),
    "LV": (L, L, V, U),
    "LU": (L, L, U, V),
    "UV": (L, U, V, L),
}
PAIRS = ((-2, -1), (-3, 0))


def contact(holders, f, arm):
    i, j, k, last = holders
    flux = [f + 3, 0, 3] if arm == "UV" else [f, 0, 0]
    return dyn.Sector(
        [(j, k), (i, j), (k, last)], dict(zip(holders, WORDS[arm], strict=True)), flux
    )


def read(s, lower=0.0, upper=0.0):
    assert s.layers == ((0,), (1, 2))
    if lower == upper == 0:
        v = s.evolve(1)
    else:
        # Synthetic sensitivity only. Raise placement prices at the receiver.
        right = s.owners.index(s.edges[0][1])
        prices = {L: lower, U: upper, V: 0.0}
        offset = np.diag([prices[w[right]] for w in s.words])
        v = expm(-1j * (s._generator((0,)) + offset)) @ s.launch()
    p = float(abs(v[s.swaps[0, 0]]) ** 2)
    odd = (1 - s.work(v, (0,))["swap_means"][0]) / 2
    return [p, odd, 2 * dyn.RATE * (0.5 - odd) / p]


def earlier_boxes(rows):
    # Only native first-crossing price bounds from the six-count inversion.
    a = {r["f"]: [end[0] for end in r["prices"]] for r in rows}
    boxes = [
        [
            nextafter((a[f][s] + a[g][s]) / 2, direction)
            for s, direction in enumerate((-inf, inf))
        ]
        for f, g in PAIRS
    ]
    return [max(b[0] for b in boxes), min(b[1] for b in boxes)]


def report():
    paths = json.loads(OUT.with_name("electric_inputs.json").read_bytes())
    prior = json.loads(OUT.with_name("occupancy_gap.json").read_bytes())["input"]
    assert paths["manifest"] == prior["manifest_sha256"]
    assert paths["dynamics"] == sha256(Path(dyn.__file__).read_bytes()).hexdigest()
    out = []
    for path in paths["arms"]:
        ids = path["holders"]
        assert path["ranks"][1] < min(path["ranks"][::2])
        rows = [
            r for r in prior["rows"] if r["holders"] == ids and r["kind"] == "native"
        ]
        followup = {}
        for f in range(-3, 1):
            cases = {a: contact(ids, f, a) for a in WORDS}
            assert len({s.exterior for s in cases.values()}) == 1
            followup[str(f)] = {
                a: dict(native=read(s), planted=read(s, 0.01, 0.004))
                for a, s in cases.items()
            }
        out.append(
            dict(holders=ids, occupancy_step=earlier_boxes(rows), followup=followup)
        )
    return dict(manifest=paths["manifest"], fields="central first", paths=out)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")

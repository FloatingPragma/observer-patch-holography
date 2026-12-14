"""Transfer a single two-order calibration to other domains without a refit."""

from hashlib import sha256
import json
from math import pi, sin
from pathlib import Path
from . import turn_scale as turns

OUT = Path(__file__).with_suffix(".json")
ROOT = OUT.parent.parent
UNIT = 10**12


def flip(g, r, d):
    h = turns.h(r, d)
    return (sin(g * h) / h) ** 2


def predictions(g, r):
    def span(d):
        lo, hi = (turns.h(x, d) for x in r)
        assert 0 < g[0] * lo <= g[1] * hi < pi / 2
        return (sin(g[0] * lo) / hi) ** 2, (sin(g[1] * hi) / lo) ** 2

    a, b = span(1)
    u, v = span(8)
    w, z = span(9)
    out = {"star": [(1 - b) ** 2 * u * w, (1 - a) ** 2 * v * z]}
    q, t = span(0)
    for arm, d in [("N", 1), ("P", -5)]:
        a, b = span(d)
        out[arm + "_pass"] = [a * q * q, b * t * t]
        out[arm + "_gap"] = [1 - b * b, 1 - a * a]
    return out


def read():
    inputs = {}

    def load(path):
        data = (ROOT / path).read_bytes()
        inputs[path] = sha256(data).hexdigest()
        return json.loads(data)

    training = load("row_23/turn_scale.json")
    inverse = turns.infer({k: training["rows"][k] for k in ("-3", "5")})
    intervals = predictions(inverse["g"], inverse["ratio"])
    # Only now read landing data. Retain every preparation in each inventory.
    star = load("row_04/star_gap.json")
    result = {"star": [star["isolation_and_connected_split"][3][1]]}
    tail = load("row_13/open_tail.json")
    assert training["manifest"] == tail["manifest"]
    for label in ("N", "P"):
        arm = tail[label]
        for key, x, y in (
            ("_pass", "arrival", "candidate"),
            ("_gap", "escape", "arrival"),
        ):
            result[label + key] = [a / b for a, b in zip(arm[x], arm[y], strict=True)]

    def pack(x):
        return round(x * UNIT)

    rows = {}
    for key, (a, b) in intervals.items():
        values = result[key]
        assert a < min(values) <= max(values) < b
        rows[key] = dict(
            predicted_outward=[pack(a) - 1, pack(b) + 1],
            measured=list(map(pack, values)),
        )
    return dict(inputs=inputs, unit=UNIT, results=rows)


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")

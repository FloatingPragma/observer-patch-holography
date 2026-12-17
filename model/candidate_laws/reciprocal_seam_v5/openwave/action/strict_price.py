"""Predict charged encounters on the v5 five-home route from two terminal rates."""

import json
from collections import defaultdict
from hashlib import sha256
from itertools import permutations
from math import asin, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ... import dynamics as law
from ..world.frames import admit

HERE = Path(__file__).resolve().parent
OUT = HERE / "strict_price.json"
ROUTE = (1597151115, 1597151113, 1597151118, 1597151119, 1597151117)
EDGES = tuple((i, i + 1) for i in range(4))
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
STOPS = (1, 2, 4, 8)


def registration():
    admit(ROUTE)
    base = HERE.parents[1] / "cloud/receipts/level202-r13952"
    manifest = (base / "manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == PIN
    run = json.loads(manifest)
    data = (base / "catalogue/central.json").read_bytes()
    key = run["run"] + "/catalogue/central.json"
    assert sha256(data).hexdigest() == run["files"][key]["sha256"]
    chosen = {
        frozenset(row["owners"]): row["depth"]
        for row in json.loads(data)
        if row["kind"] != "abstain"
    }
    depths = [chosen[frozenset((ROUTE[i], ROUTE[j]))] for i, j in EDGES]
    assert depths == [3, 6, 19, 20]
    return {"manifest": PIN, "route": ROUTE, "depths": depths}


def observe(labels, stop=1, initial=0, dephase=False):
    """Path indices stand for the registered owners in ROUTE order."""
    start = law.primary(labels, EDGES, (initial, 0, 0, 0))
    if dephase:
        start = {(w, e, t + (e,)): v for (w, e, t), v in start.items()}
    shots = law.distribution(law.release(start, EDGES, 4 * stop))
    rates = defaultdict(float)
    for (word, _links), p in shots.items():
        rates[word] += float(p)
    return rates


def far_lower(bins):
    return sum(p for w, p in bins.items() if w[0] == 5)


def decode(p, a):
    ratio = (a - 0.5) / p
    scale = hypot(1, ratio)
    omega = asin(sqrt(p) * scale)
    return omega / scale, 2 * ratio * omega / (9 * scale)


def jump(g, chi, square):
    omega = hypot(g, chi * square / 2)
    return (g * sin(omega) / omega) ** 2


def price(word, model):
    """Prefix electric changes from (4,5,1,4,4), with zero initial links."""
    costs = []
    for cut in range(4):
        neg = -3 * (int(word.index(5) <= cut) - int(1 <= cut))
        pos = int(word.index(1) <= cut) - int(2 <= cut)
        costs.append(neg**2 + pos**2 if model == "separate" else (neg + pos) ** 2)
    return costs


def predict(g, chi, model="joint"):
    """Independent two-order update, with no imported release matrix or gate constants."""
    ref = (4, 5, 1, 4, 4)
    words = sorted(set(permutations(ref)))
    prices = {w: price(w, model) for w in words}
    wave = dict.fromkeys(words, 0j)
    wave[ref], wave[(5, 4, 1, 4, 4)] = 1 / sqrt(2), -1 / sqrt(2)
    for stop in range(1, max(STOPS) + 1):
        for i, j in EDGES:
            out = {}
            for w, value in wave.items():
                v = w[:i] + (w[j], w[i]) + w[j + 1 :]
                e = chi * (prices[w][i] if model == "active" else sum(prices[w]))
                d = chi * (prices[v][i] - prices[w][i]) / 2
                if w == v:
                    out[w] = np.exp(-1j * e) * value
                else:
                    omega = hypot(g, d)
                    out[w] = np.exp(-1j * (e + d + g)) * (
                        cos(omega) * value
                        + 1j * sin(omega) / omega * (d * value + g * wave[v])
                    )
            wave = out
        if stop in STOPS:
            yield {w: float(abs(p) ** 2) for w, p in wave.items()}


def report():
    source = registration()
    p = far_lower(observe((4, 5, 4, 4, 4)))
    a = far_lower(observe((0, 6, 4, 4, 4)))
    g, chi = decode(p, a)
    panels = {k: predict(g, chi, k) for k in ("joint", "separate", "active")}
    held = {}
    for n in STOPS:
        measured = observe((0, 6, 1, 4, 4), n)
        trials = {k: next(panel) for k, panel in panels.items()}
        assert all(b.keys() == measured.keys() for b in trials.values())
        held[str(n)] = {
            "C_lower": {
                k: sum(v for w, v in rates.items() if w[2] == 5)
                for k, rates in {"measured": measured, **trials}.items()
            },
            "max_error": {
                k: max(abs(b[w] - v) for w, v in measured.items())
                for k, b in trials.items()
            },
            "joint": {"".join(map(str, w)): r for w, r in sorted(measured.items())},
        }
    second = observe((0, 6, 1, 4, 4))
    pair = sum(v for w, v in second.items() if w[:2] == (4, 1))
    alias = pi / hypot(g, 4.5 * chi) - 1
    return {
        "source": source,
        "calibration": {
            "sharp": p,
            "strict": a,
            "exchange": g,
            "electric": chi,
            "ratio": chi / g,
        },
        "controls": {
            "resonant": far_lower(observe((1, 5, 4, 4, 4), initial=2)),
            "alias_pair": (1 - a) * jump(g * alias, chi * alias, 16),
            "reversed": far_lower(observe((0, 6, 4, 4, 4), initial=3)),
            "dephased": far_lower(observe((0, 6, 4, 4, 4), dephase=True)),
        },
        "second_contact": {
            "both": pair,
            "joint": (1 - a) * jump(g, chi, 16),
            "separate": (1 - a) * jump(g, chi, 10),
            "only_charged_positive": a * jump(g, chi, 1),
            "positive_measured": sum(v for w, v in second.items() if w[:2] == (5, 1)),
        },
        "held": held,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

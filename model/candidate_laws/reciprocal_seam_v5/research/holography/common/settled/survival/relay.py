"""From fair marked comparisons to a radial record. No source equation in the relay."""

import json
from functools import cache
from math import cos, exp, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ..scatter import echo, radii
from ..scatter import redistribution as red
from ..sky import sky

HERE = Path(__file__).parent
K = echo.K
D = 1 / 16
SEED = 202612171349
SOURCE = 1 << 29
CAL = 1 << 29
X = 25
N = 24
PICKS = (4, 8, 12, 14, 18)
WEIGHT = 0.5
CHANNELS = {"transfer": (1, -1), "load": (1, 1)}


def registration():
    reg = red.d.check()
    sky.pulse_checks()
    fair = abs(sky.product((2,))[2:4, 2:4]) ** 2
    red.d.close(fair, 0.5)
    check = []
    for name in red.CELLS:
        seq = radii.BALANCED[name]
        estimate = red.projected(seq)
        v = echo.basis(echo.COMPLEMENT)
        p = echo.ph.gen((0,)) - echo.ph.E * echo.ph.I
        red.d.close(np.diag(p)[:2], K)
        red.d.close((v.conj().T @ p @ v).diagonal(), np.array([2 * K, 0.0, 0.0]))
        check.append([name, estimate.tolist()])
    return {**reg, "registered_means": check, "fair": fair.tolist()}


def completions(n, steps):
    # Integer counts of strings of two fair answers never touching 0,n.
    h = [0] + [1] * (n - 1) + [0]
    for _ in range(steps):
        h = [0] + [a + 2 * b + c for a, b, c in zip(h, h[1:], h[2:])]
        h.append(0)
    return h


@cache
def relay(n, reflect=False):
    assert n >= 6 and n % 6 == 0
    depth = 2 * n * n
    h = completions(n, depth)
    g = [0] + [a + 2 * b + c for a, b, c in zip(h, h[1:], h[2:])] + [0]
    q = np.zeros((n - 1, n - 1))
    for i in range(1, n):
        for step, factor in ((-1, 1), (0, 2), (1, 1)):
            j = i + step
            if reflect:
                q[i - 1, (j if j not in (0, n) else i) - 1] += factor / 4
            elif h[j]:
                q[i - 1, j - 1] = factor * h[j] / g[i]
    if reflect:
        bulk = np.full(n - 1, 1 / (n - 1))
    else:
        weights = [a * b for a, b in zip(h[1:-1], g[1:-1], strict=True)]
        bulk = np.array([x / sum(weights) for x in weights])
    stop = 5 * n // 6
    block = q[: stop - 1, : stop - 1]
    visits = np.linalg.solve(np.eye(len(block)) - block, np.eye(len(block)))
    loss = 1 - sum(g) / (4 * sum(h))
    live = sum(h) / ((n - 1) * (4**depth))
    middle = sum(a * b for a, b in zip(h, g, strict=True)) / (
        (n - 1) * (4 ** (2 * depth + 1))
    )
    return {
        "q": q,
        "bulk": bulk,
        "visits": visits,
        "loss": loss,
        "depth": depth,
        "stop": stop,
        "live": live,
        "middle": middle,
        "accept": np.array([x / (4 ** (depth + 1)) for x in g[1:-1]]),
    }


def coordinate(n, s):
    return sin(pi * s / (2 * n))


def polar(u):
    z = sky.response(1.0, [0.0, 0.0, u], sky.effects(False, "Z"))
    return float(z[0] - z[1])


def tune(rng):
    bank = relay(N)
    passed = int(rng.negative_binomial(CAL, bank["live"]))
    failed = int(rng.binomial(CAL, bank["loss"]))
    missed = int(rng.negative_binomial(CAL, bank["middle"]))
    centre = rng.multinomial(CAL, bank["bulk"]).tolist()
    measures = {}
    pulse = red.clock(rng, polar(0.0), 1.0)
    for s in PICKS:
        mean = polar(coordinate(N, s))
        tick = red.clock(rng, mean, 1.0)
        gate = tick["rate"] / pulse["rate"]
        assert 0 < gate < 1
        measures[s] = {
            "tick": tick,
            "gate": gate,
            "angular": red.signs(rng, mean, 1.0),
            "reference": round(2 * SOURCE * K * (centre[s - 1] / failed) / WEIGHT),
        }
    return {
        "prefix_failures": passed,
        "missed_midpoints": missed,
        "died_next": failed,
        "midpoints": centre,
        "origin": pulse,
        "station": measures,
    }


def visits(rng, G, start, site, p):
    # Count repeated visits of the same tagged trial. The waiting law
    # is determined solely by the killed fair walk.
    m = G[site - 1, site - 1]
    hit = G[start - 1, site - 1] / m
    assert 0 < hit <= 1 + 1e-10
    occupied = int(rng.binomial(SOURCE, p))
    first = int(rng.binomial(occupied, 0.5))
    trips = np.array([first, occupied - first, SOURCE - occupied])
    reached = rng.binomial(trips, min(hit, 1.0))
    assert (reached > 0).all()
    total = reached + rng.negative_binomial(reached, 1 / m)
    return {
        "launched": trips.tolist(),
        "reached": reached.tolist(),
        "visits": total.tolist(),
    }


def probe(rng, site, signs, direction, b):
    G = relay(N)["visits"]
    taps = [
        visits(rng, G, i, site, 0.5 + direction * D * orientation)
        for i, orientation in zip((1, N // 2), signs, strict=True)
    ]
    counts = np.sum([a["visits"] for a in taps], axis=0)
    sent = rng.binomial(counts, b["gate"])
    agreed = int(sent[:2].sum())
    ref = b["reference"]
    passed = int(rng.binomial(ref, 0.5))
    new = int(rng.binomial(int((counts - sent).sum()), 0.5))
    admitted = agreed + new + passed
    offered = int(ref + counts.sum())
    q = admitted / offered
    pos = int(rng.binomial(admitted, (1 + polar(coordinate(N, site))) / 2))
    slope = (admitted - offered / 2) / (ref * WEIGHT)
    return {
        "source": taps,
        "forwarded": sent.tolist(),
        "passed_reference": passed,
        "replacements": new,
        "answers": [pos, admitted - pos, offered - admitted],
        "admission": q,
        "weak": slope,
    }


def fraction_width(p, n):
    # A Bernstein bound in the known calibrated experiment.
    return (sqrt(2 * n * p * (1 - p) * X) + 2 * X / 3) / n


def read_station(rng, site, signs, b):
    lo, hi = [probe(rng, site, signs, d, b) for d in (-1, 1)]
    slope = (hi["weak"] - lo["weak"]) / (2 * D)
    # Independent admitted-pair ruler. Include blanks in the contrast.
    r = b["angular"]["observed"]
    a = sqrt(1 - r * r)
    z = (2 * r * r - 1) / (a * r)
    size = 0.0
    diag = relay(N)["visits"][site - 1, site - 1]
    for reading in (lo, hi):
        e = sqrt(sum(reading["answers"]) * X / 2)
        for tap in reading["source"]:
            # One hit per originating trial, followed by geometric returns.
            for h in (sum(tap["reached"][:2]), tap["reached"][2]):
                e += (
                    (b["gate"] / 2)
                    * diag
                    * (sqrt(SOURCE * X / 2) + sqrt(2 * h * X) + 2 * X + 2)
                )
        size += e
    raw = size / (2 * D * WEIGHT * b["reference"])
    # The radius and angular scale are independent measurements.
    r0 = coordinate(N, site)
    a0 = sqrt(1 - r0 * r0)
    z0 = (2 * r0 * r0 - 1) / (a0 * r0)
    # Change to nominal coordinate and nominal clock gate for comparison
    # with the parameter-free finite-chain prediction. Use the observed
    # reference ticket count including its rounding.
    mass = relay(N)["bulk"][site - 1]
    loss = relay(N)["loss"]
    shift = b["gate"] * 2 * SOURCE * K * mass / (WEIGHT * b["reference"] * loss)
    corrected = slope / shift
    return {
        "negative": lo,
        "positive": hi,
        "h": slope,
        "H": slope / a,
        "F": z,
        "corrected_H": corrected,
        "nominal_F": z0,
        "error_H": raw / shift,
        "error_h": raw,
    }


def fit(a, b):
    d = b["nominal_F"] - a["nominal_F"]
    est = (a["H"] - b["H"]) / (b["F"] - a["F"])
    cor = (a["corrected_H"] - b["corrected_H"]) / d
    bound = (a["error_H"] + b["error_H"]) / d
    return {
        "raw": est,
        "corrected": cor,
        "halfwidth": bound,
        "limits": [cor - bound, cor + bound],
    }


def profiles(n, labels, mode="primary"):
    # Solve for angular admission using the independent path law, including
    # the receiver at the upper boundary. No mass, entropy or area enters.
    d = relay(n, mode == "reflect")
    G = d["visits"]
    j = n // 2
    v = np.r_[0.5 * (labels[0] * G[0] + labels[1] * G[j - 1]), 0.0]
    r = np.sin(pi * np.arange(1, d["stop"] + 1) / (2 * n))
    a = np.sqrt(1 - r * r)
    factor = 1 if mode == "count" else K
    h = v * d["loss"] / d["bulk"][: len(v)] / factor
    if mode != "constant_clock":
        h *= a
    if mode == "reverse":
        h *= -1
    f = (2 * r * r - 1) / (r * a)
    m = -np.diff(h / a) / np.diff(f)
    return {"r": r, "h": h, "F": f, "m": m}


def forecast(rng, signs):
    recs = []
    for s in signs:
        raw = [red.price(rng, 0.5 + s * i * D) for i in (-1, 1)]
        est = (raw[1]["inferred"] - raw[0]["inferred"]) / (2 * D)
        recs.append({"plus_minus": raw, "slope": est})
    return {
        "independent": recs,
        "inside": recs[0]["slope"] / 2,
        "outside": sum(x["slope"] for x in recs) / 2,
        "width_per_label": 4 * sqrt(X / (2 * red.N)) / D,
    }


def settings(rng, cal, signs):
    source = forecast(rng, signs)
    rows = {s: read_station(rng, s, signs, b) for s, b in cal["station"].items()}
    modes = {}
    for mode in ("primary", "count", "constant_clock", "reflect", "reverse"):
        g = profiles(N, signs, mode)
        p = g["h"] / np.sqrt(1 - g["r"] ** 2)
        modes[mode] = [
            (p[i - 1] - p[j - 1]) / (g["F"][j - 1] - g["F"][i - 1])
            for i, j in ((4, 8), (14, 18))
        ]
    return {
        "source": source,
        "sites": rows,
        "inside": fit(rows[4], rows[8]),
        "outside": fit(rows[14], rows[18]),
        "controls": modes,
    }


def run():
    reg = registration()
    rng = np.random.default_rng(SEED)
    cal = tune(rng)
    channels = {k: settings(rng, cal, s) for k, s in CHANNELS.items()}
    summary = {}
    for n in (12, 24, 48):
        entry = relay(n)
        gain = sin(pi / n) / (pi / n)
        trial = profiles(n, (1, -1))
        both = profiles(n, (1, 1))
        summary[n] = {
            "exit": entry["loss"],
            "sinc": gain,
            "prefix": entry["live"],
            "midpoint": entry["middle"],
            "transfer": trial["m"].tolist(),
            "load": both["m"].tolist(),
            "finite_gap": abs(entry["loss"] - (1 - cos(pi / n)) / 2),
        }
    launches = len(CHANNELS) * 2 * 2 * (len(PICKS) * SOURCE + red.N)
    return {
        "registration": reg,
        "seed": SEED,
        "source_per_route": SOURCE,
        "opening_failures": int(
            rng.negative_binomial(launches, reg["opening_ready_first_pass"])
        ),
        "encoding_failures": int(rng.negative_binomial(launches, 0.5)),
        "calibration": CAL,
        "stations": N,
        "dilution": WEIGHT,
        "shift": D,
        "exception_bound": 1000 * exp(-X),
        "independent": cal,
        "channels": channels,
        "refinement": summary,
    }


if __name__ == "__main__":
    (HERE / "relay.json").write_text(json.dumps(run(), indent=2) + "\n")

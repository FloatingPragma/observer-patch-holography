"""A home echo from an active intervention, followed by a clock audit."""

import json

import numpy as np

from . import cut_clock as c
from .registration import HERE, digest

PATH = HERE / "cut_flight_signs.json"
BASE = HERE / "cut_clock.json"
N = np.arange(771)
CARRIER = np.array([1, 1j, -1, -1j])[N % 4]
ENVELOPE = np.maximum(0, 1 - ((N - 48) / 48) ** 2) ** 8
EPS = 1e-14


def complex_sign(rates):
    x, y = 2 * np.array(rates).T - 1
    return np.sqrt(2) * (x + 1j * y)


def trace(panel, dest):
    return (complex_sign(panel["idle"]) - complex_sign(panel[dest])) * (N + 1) / 2


def convolve(x, y):
    return np.convolve(x, y)[: len(N)]


def mean(w):
    return (N @ w / w.sum()).real


def echo(row):
    f = convolve(row * CARRIER, ENVELOPE)
    v = mean(f) - 48
    # Per-sign absolute error, two arms and the uniform tag appointment.
    err = convolve(4 * (N + 1) * EPS, ENVELOPE)
    t = N @ f / f.sum()
    dt = abs(N - t) @ err / (abs(f.sum()) - err.sum())
    return {
        "sweeps": v,
        "peak": int(np.argmax(abs(f))) - 48,
        "amplitude": float(abs(f.sum())),
        "response_error": dt,
        "no_carrier": mean(convolve(row, ENVELOPE)) - 48,
    }


def one_leg(data, order):
    x = 2 * np.array([r[order] for r in data]) - 1
    u = x[..., 0] + 1j * x[..., 1]
    e = u[:, :2, 0].sum(1) / np.sqrt(2)
    d = (u[:, :2, 1].sum(1) - u[:, 2:, 1].sum(1)) / 2
    return [mean(convolve(k * CARRIER, ENVELOPE)) - 48 for k in (e, d)]


def align(results):
    # Choose AD positive. Test the two positions left by A for
    # each remaining tap against the D records. Units are half echo times.
    def q(a, b):
        return results[a + b]["sweeps"] / 2

    extent = q("A", "D")
    x = {"A": 0.0, "D": extent}
    margins = {}
    for p in "BCFG":
        r, s = q("A", p), q("D", p)
        choices = sorted((abs(abs(extent - a) - s), a) for a in (r, -r))
        first, other = choices
        x[p] = first[1]
        margins[p] = [first[0], other[0]]
    return {
        "positions": x,
        "two_discrepancies": margins,
        "home_offset": q("D", "A") - extent,
    }


def marker_tests(data, ab, prior):
    # Compare arrival windows to an independent round trip using the same pilot.
    home = c.read(data, "AA")[0]
    pairs = prior["rows"][:10]
    assert [tuple(q["cuts"]) for q in pairs] == c.PAIRS
    scale = np.array([q["expected"] for q in pairs])
    trial, _ = c.windows(home, scale)
    h = trial["start"][:, 0]
    f = convolve(CARRIER * ab, ENVELOPE)
    t = np.arange(len(h)) + 0.5

    def stamp(u):
        return mean(convolve(f, u)) - mean(f) + 0.5

    marker = stamp(h)
    first, second = c.cross(data)[0]

    def old(u):
        return (second @ u) / (first @ u)

    idle = old(h)
    rows = []
    for q, y in zip(pairs, trial["both"].T, strict=True):
        x = q["expected"]
        ref = t / (c.L * x)
        ideal = np.sqrt(ref) * np.maximum(0, 1 - ref) ** 2
        tm = stamp(y)
        called = t @ y / y.sum()
        assert abs(old(y) / idle - q["remote"]["age_ratio"]) < 1e-8
        rows.append(
            {
                "cuts": q["cuts"],
                "ratio": x,
                "echo_ratio": tm / marker,
                "echo_marker": tm,
                "launch_marker": called,
                "ideal_launch": t @ ideal / ideal.sum(),
                "direct_remote": old(y),
                "ideal_remote": old(ideal),
                "shape_shift": old(y) - old(ideal),
                "remote_bias": old(ideal) - x * idle,
                "outside_mass_share": abs(y[ref >= 1]).sum() / abs(y).sum(),
            }
        )
    return {"echo_idle": marker, "remote_idle": idle, "rows": rows}


def make():
    raw = json.loads(PATH.read_bytes())
    signs = json.loads(c.INPUT.read_bytes())
    prior = json.loads(BASE.read_bytes())
    assert digest(c.MANIFEST) == raw["manifest_sha256"] == prior["manifest_sha256"]
    assert digest(c.INPUT) == prior["signs_sha256"]
    data = signs["probabilities"]
    traces = {
        s + d: trace(panel, d)
        for s, panel in raw["panels"].items()
        for d in panel
        if d != "idle"
    }
    responses = {p: echo(w) for p, w in traces.items()}
    line = align(responses)
    arms = {k: one_leg(data, k) for k in ("AB", "BA")}
    # Unblind pair addresses only for the physical speed check.
    ids = raw["first_taps"]
    errors = [
        abs((ids[p] - ids["A"]) / np.sqrt(2) - v) for p, v in line["positions"].items()
    ]
    return {
        **{
            k: raw[k]
            for k in ("manifest_sha256", "release", "run", "seed", "first_taps")
        },
        "source_sha256": {p.name: digest(p) for p in [c.INPUT, PATH, BASE]},
        "transmissions": arms,
        "echoes": responses,
        "line": line,
        "maximum_distance_error": max(errors),
        "timing": marker_tests(data, traces["AB"], prior),
        "precision": EPS,
        "scope": "Travel of this E burst in sweeps on ordered guides. The clock comparison uses field 0 and the 01234 frame. It has no absolute proper-time or light identification.",
    }


if __name__ == "__main__":
    print(json.dumps(c.clean(make()), indent=1))

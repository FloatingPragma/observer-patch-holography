"""Independent dual-graph arithmetic and event readers for the complete sphere."""

from fractions import Fraction as Q
from functools import lru_cache
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.measure import (
    HERE,
    Survey,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.charged_wave_ranging.clock_reader import (
    elapsed,
)

R = json.loads((HERE / "readings.json").read_text())
UNIT = R["scale"]
P = np.array(R["pilots"]) / UNIT


@lru_cache(maxsize=None)
def integer_pulse(drive):
    # 45^n clears the denominators of the two corner calibrations at each order.
    s = Survey(4)
    if drive == "swap":
        edge = s.full.index[512, 768]
        impulse = {f: 4 * z for f, z in s.full.sides[edge]}
    else:
        impulse = {f: -1 for f in s.dual[drive]}
        impulse[drive] = len(s.dual[drive])
    g = s.dual
    x = {i: -v * (90 // g.degree(i)) for i, v in impulse.items()}
    y = {}
    out = np.zeros_like(P, dtype=np.int64)
    for n in range(1, len(P)):
        for j, ports in enumerate(R["apertures"]):
            for k, f in enumerate(ports):
                out[n, j, k] = round(Q(int(x.get(f, 0)) * UNIT, 45**n))
        support = set(x) | set(y)
        support = support.union(*(g[f] for f in support))
        new = {}
        for f in support:
            value = x.get(f, 0)
            new[f] = (
                90 * value
                - 45**2 * y.get(f, 0)
                - (30 // g.degree(f)) * sum(value - x.get(i, 0) for i in g[f])
            )
        x, y = new, x
    return out


def signals(r):
    a, b, c, d = np.array(r["four_means"]).transpose(2, 0, 1)
    return np.array([a - b, c - d]) / (2 * UNIT)


def test_pilots_and_response():
    assert np.array_equal(integer_pulse("swap"), R["pilots"])
    D = (R["odd"][0] - R["odd"][1]) / UNIT
    assert 0.96208 < D < 0.96209
    for r in R["rows"]:
        i = int(r["sender"] == 429)
        H = integer_pulse(r["sender"])[:, 1 - i] / UNIT
        G = P[:, i, 0]

        def launched(x):
            y = r["loops"] * x
            y[1:] += r["echo"] * x[:-1]
            return y

        h = launched(H)
        current = -D * np.sin(launched(G) / 18)
        pair = signals(r)
        assert np.max(abs(pair.mean(axis=0) - h)) < 2e-13
        for n in range(len(P)):
            predicted = current[: n + 1] @ P[n::-1, 1 - i]
            assert (
                np.max(abs(predicted - R["gates"] * (pair[0, n] - pair[1, n])))
                < 1.2e-11
            )
        assert np.flatnonzero(h[:, 0] != 0)[0] == 6
        assert np.flatnonzero(pair[0, :, 0] - pair[1, :, 0])[0] == 9
        q = np.where((h[:-1, 0] > 0) & (h[1:, 0] < 0))[0][0]
        assert abs(r["threshold"]["level"] / UNIT - h[q, 0]) < 2e-13
        for beam, event in zip(pair, r["threshold"]["hits"]):
            start = np.flatnonzero(beam[:, 0] > 1e-7)[0]
            drop = (
                np.flatnonzero((beam[:-1, 0] > h[q, 0]) & (beam[1:, 0] < h[q, 0]))[0]
                + 1
            )
            assert event["start"] == start and event["stop"] == drop
            a, b = elapsed({"moved_and_quarter_turned": event["hand"]["banks"]}, 8192)
            lo, hi = event["hand"]["radians"]
            assert lo <= a <= drop - start <= b <= hi and b - a < 0.015
        a, b = r["threshold"]["hits"]
        assert a["stop"] == b["stop"] + 1
        assert a["hand"]["radians"][0] > b["hand"]["radians"][1]


def phase(v):
    # First downward crossing. Fit the constant and both components of
    # a linear arrival-time gradient to all seven channels with equal weight.
    t = []
    for x in v.T:
        j = np.flatnonzero((x[:-1] > 0) & (x[1:] < 0))[0]
        t.append(j + x[j] / (x[j] - x[j + 1]))
    u = np.exp(1j * np.arange(6) * np.pi / 3)
    _, a, b = np.linalg.lstsq(
        np.array([np.ones(7), np.r_[0, u.real], np.r_[0, u.imag]]).T, t, rcond=None
    )[0]
    return t[0], a + 1j * b


def test_delayed_and_inward():
    for r in R["rows"]:
        i = int(r["receiver"] == 429)
        (th, hi), (tl, lo) = map(phase, signals(r))
        assert abs(r["lag"][0] - (th - tl)) < 1e-10 and th > tl
        assert abs(r["turn"][0] - np.angle(hi / lo, deg=True)) < 1e-9
        # Toward the source means a larger directional cosine relative
        # to the negative gradient of the independent outward calibration.
        for pilot in [integer_pulse(0)[:, i] / UNIT, (-1) ** i * P[:, i]]:
            ref = -phase(pilot)[1]
            assert (hi / abs(hi) / ref).real > (lo / abs(lo) / ref).real
        # A rigid time translation preserves every interval between crossings.
        assert r["lag"][0] - r["lag"][2] > 6e-5
    for a, b, c in [R["rows"][:3], R["rows"][3:]]:
        assert a["lag"][0] - c["lag"][0] > 0.001
        assert a["lag"][0] - b["lag"][0] > 8e-8


def test_metric_separation():
    from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.static import (
        certificates,
    )

    data = certificates()
    assert json.loads(json.dumps(data)) == json.loads(
        (HERE / "weights.json").read_text()
    )
    D = Q(R["odd"][0] - R["odd"][1], UNIT)
    for kind in ["early", "late"]:
        w = data[kind]
        assert (w["rank"], w["rank_with_target"]) == (15, 16)
        norm = sum(abs(v) * 45**n for j, n, v in w["rows"])
        expect = -200 * D * w["response"] / norm
        obs = []
        for r in R["rows"][:2]:
            tot = 0
            for j, n, v in w["rows"]:
                i = R["apertures"][1].index(j)
                a, b, c, d = r["four_means"][n][i]
                tot += v * 45**n * (a - b - c + d)
            obs.append(Q(tot, 2 * norm * UNIT * r["loops"]))
        assert min(abs(x) for x in obs) > Q(60, UNIT)
        assert all(x * expect > 0 for x in obs)
        assert abs(float(obs[0] * 48 / expect) - 1) < 0.01

"""Recover two-ticket light normalization using colour readings alone."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .. import read as light

HERE = Path(__file__).resolve().parent
H, K, D, S, C = light.H, light.K, light.D, light.S, light.C
V = light.V
BASE = 64 * D * 16 / (4 * K * S)
G = np.array([1 / 3, 1, 1 / 27])
J = np.array([1, 2])
W = 4 * J
# Counts of +1, -1, +2, -2. Move four single tickets and one double.
TICKETS = {"original": [16, 0, 0, 16], "exchange": [12, 4, 1, 15]}


def shares(counts):
    x = np.asarray(counts).reshape(2, 2)
    return x.sum(axis=1) / x.sum(), (x[:, 0] - x[:, 1]) / x.sum()


def calibrations(p, d):
    """Launch a point loop m times. Then use only the red/blue sender."""
    b = p * V ** (W * W)
    point = (1 - np.cos(16 * np.outer(J, J) / 9)) @ b * (S * C / (D * H))
    pair = []
    for g in G:
        matrix = 1 - np.cos(np.outer(W, W) * g / K)
        pair.append(-(d @ matrix @ b) * C * S**2 / (D**2 * H))
    return point, np.array(pair)


def recover(point, first):
    """Two unsplit probes and two hand readings. No work, pilot or beam data."""
    xs = np.cos(16 * J / 9)
    b = np.linalg.solve(
        np.column_stack([1 - xs, 2 * (1 - xs**2)]), point * (D * H / (S * C))
    )
    assert min(b) > 0
    v16 = brentq(lambda x: b[0] * x**3 + b[1] - x**4, 0, 1, xtol=1e-16)
    vis = v16 ** (J**2)
    p = b / vis
    modes = []
    for g in G:
        y = np.cos(16 * J * g / K)
        modes.append([(1 - y) @ b, 2 * (1 - y * y) @ b])
    modes = -C * S**2 / (D**2 * H) * np.array(modes)
    d = np.linalg.solve(modes[:2], first)
    return dict(
        p=p.tolist(),
        d=d.tolist(),
        v=v16 ** (1 / 16),
        held=modes[2] @ d,
        ratio=BASE * ((d * J**4) @ vis) / ((p * J**2) @ vis),
    )


def slab(p, d, g, y, wt, wa, observer):
    """The original finite aperture with weighted independent draws at both ends."""
    end, mid, markers, scores = observer
    loss = np.zeros_like(g)
    chi = np.zeros_like(g)
    for probability, bias, w in zip(p, d, W, strict=True):
        a = 2 * np.sin(g * (2 * w / K)) ** 2
        total = -S * C / D * V ** (w * w) * (d[0] * a + d[1] * (4 * a - 2 * a**2))
        loss += probability * total * S / (D * H)
        chi += bias * w**2 * total / (2 * K)
    np.cumsum(loss, axis=0, out=loss)
    np.cumsum(chi, axis=0, out=chi)
    loss = loss[light.LEAD :]
    chi = chi[light.LEAD :]
    impulse = H**2 * (loss[0, markers] @ scores[:, 0]) / len(scores)
    correction = y @ np.r_[0.0, loss[:-1, end].cumsum()]
    endpoint = -np.sum(wt * chi) - correction
    angle = -np.sum(wa * chi)
    assert loss[0, mid] > loss[0, end] > 0 and impulse.max() < 0
    assert endpoint > 0 > angle
    return dict(
        launch_clock=[loss[0, end], loss[0, mid]],
        impulse=impulse.tolist(),
        endpoint=endpoint,
        angle=angle,
    )


def run():
    r = light.r
    points = light.stations()
    ids = {tuple(x): j for j, x in enumerate(points)}
    sites, _, scores = r.observer()
    markers = np.array(
        [[ids[tuple(z + [x, 0])] for z in sites] for x in (16, 32, 48, 64)]
    )
    observer = (ids[0, light.R], ids[light.R // 2, 0], markers, scores)
    g = r.tape(points, r.FLOWER, light.T + light.LEAD)
    np.testing.assert_allclose(
        [g[t, ids[x]] for t, x in [(1, (3, 0)), (1, (3, -1)), (2, (4, 0))]],
        G,
        atol=1e-15,
        rtol=0,
    )
    assert r.P.lap(r.FLOWER)[0, 0] == 6
    beam = light.weight(points)
    cases = {}
    for label, tickets in TICKETS.items():
        p, d = shares(tickets)
        point, hand = calibrations(p, d)
        infer = recover(point, hand[:2])
        for key, value in (("p", p), ("d", d), ("v", V), ("held", hand[2])):
            np.testing.assert_allclose(infer[key], value, atol=1e-9, rtol=0)
        actual = slab(p, d, g, *beam, observer)
        law = np.repeat([1, -1, 2, -2], tickets)
        far = light.constants(law, law)
        np.testing.assert_allclose(
            infer["ratio"], far["light_per_clock"], atol=1e-9, rtol=0
        )
        cases[label] = dict(
            tickets=tickets,
            point=point.tolist(),
            hand=hand.tolist(),
            inverse=infer,
            far=far,
            beam=actual,
        )
    ref = json.loads((light.HERE / "readings.json").read_text())["records"][
        "same_draw_law"
    ]
    for key, x in cases["original"]["beam"].items():
        r.check(x, ref[key])
    a, b = cases.values()
    for key in ("work", "clock", "impulse"):
        assert a["far"][key] == b["far"][key]
    gap = b["hand"][1] - a["hand"][1]
    assert gap > 0 and a["far"]["light_per_clock"] > b["far"]["light_per_clock"] > 2
    eps = 2 / BASE
    assert 0 < V < 0.82
    return dict(
        single_factor=BASE,
        visibility=V,
        required=eps,
        half_share_tolerance=(16 + 4 * eps) * V**48,
        hand_gap=gap,
        cases=cases,
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    record = run()
    path = HERE / "readings.json"
    if args.write:
        path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    light.r.check(record, json.loads(path.read_text()))
    print("Verified matched work, hand calibration and light response.")

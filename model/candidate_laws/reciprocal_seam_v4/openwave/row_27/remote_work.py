"""Weigh the stationary junction by pulsing one leaf and reading a different leaf."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..row_26 import visit_balance as source


OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9
DRAW = 10**12
TIMES = list(range(2, 21, 3))
RECIPES = [
    {
        0: 366585337378,
        2: 142693608839,
        5: 15067239746,
        7: 194678371069,
        9: 280975442968,
    },
    {0: 138700560253, 4: 340957633601, 8: 520341806146},
    {1: 406127307540, 2: 204580559610, 6: 389292132850},
    {
        0: 19548001654,
        2: 68055885529,
        3: 342948046710,
        4: 120250749003,
        5: 408790516510,
        9: 40406800594,
    },
]


def draws():
    assert all(sum(trial.values()) == DRAW for trial in RECIPES)
    return np.array([[trial.get(i, 0) for i in range(12)] for trial in RECIPES])


def delays(factors):
    """A product of three-point waiting distributions erases every off-diagonal."""
    dist = np.ones(1)
    for i, x in enumerate(factors):
        for y in factors[:i]:
            a = abs(np.angle(x * y.conjugate()))
            m = int(np.ceil(np.pi / a))
            assert m >= 2
            v = np.zeros(m + 1)
            v[[0, m - 1, m]] = [np.sin(a), -np.sin(m * a), np.sin((m - 1) * a)]
            assert min(v) >= 0
            dist = np.convolve(dist, v / v.sum())
    return dist


def signals(guide, h, q):
    """Returns both marked stock frequencies and all signs, no filtering."""
    words = np.array(guide.words)
    send = words[:, guide.owners.index(925)] == 4
    receive = words[:, guide.owners.index(950)]
    detector = np.array([receive == k for k in (1, 4)], float)
    v = np.stack([np.where(send, 1j * sgn, 1)[:, None] * q for sgn in (-1, 1)])
    turns = [expm(-1j * a) for a in h]
    traces = []
    for n in range(1, max(TIMES) + 1):
        v = turns[(n - 1) % 3] @ v
        if n in TIMES:
            traces.append(detector @ (abs(v) ** 2))
    return np.stack(traces)


def response(frequencies):
    return (frequencies[:, 1] - frequencies[:, 0]).reshape(-1, frequencies.shape[-1])


def instrument():
    g, h, frames, factors = source.basis()
    shots = signals(g, h, frames[0])
    z = response(shots)
    design = np.vstack([np.ones(len(g.words)), z[:-2]])
    _, meters, costs = source.records()
    forecast = np.vstack([costs.mean(0), costs[2] - costs[0], z[-2:]])
    return design, forecast, meters, shots, factors, frames, g


def store(values):
    return np.rint(values * UNIT).astype(np.int64).tolist()


def read():
    raw = source.OUT.read_bytes()
    design, forecast, meters, shots, factors, frames, g = instrument()
    line_weights = np.linalg.pinv(design)
    decoder = forecast @ line_weights
    observations = []
    words = np.array(g.words)
    priors = draws()
    for w in priors:
        modes = (abs(frames[0]) ** 2).T @ (w / DRAW)
        terminal = shots @ modes
        local = np.array(
            [
                np.array([words.T == k for k in (1, 4)], float) @ (abs(v) ** 2 @ modes)
                for v in frames
            ]
        )
        observations.append(
            dict(
                local=store(local),
                receiver=store(terminal),
                direct=store(meters @ modes),
                work_switch_and_held=store(forecast @ modes),
            )
        )
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        recipe_unit=DRAW,
        sites=list(g.owners),
        words=words.tolist(),
        recipes=priors.tolist(),
        wait_support=len(delays(factors)) - 1,
        times=TIMES,
        signs=[-1, 1],
        stocks=[1, 4],
        settings=observations,
        rows=["price_per_count", "switch_to_donor", "held_colour", "held_upper"],
        decoder=store(decoder),
        inferred_mass=None,
    )


def verify(report):
    target = json.loads(OUT.read_text())
    for key in ("decoder", "settings"):
        for a, b in zip(report.pop(key), target.pop(key), strict=True):
            if key == "decoder":
                assert np.max(abs(np.array(a) - b)) <= 1
            else:
                assert a.keys() == b.keys()
                for name in a:
                    assert np.max(abs(np.array(a[name]) - b[name])) <= 1
    assert report == target


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    out = read()
    if cli.parse_args().write:
        OUT.write_text(json.dumps(out, indent=2) + "\n")
    print([row["work_switch_and_held"] for row in out["settings"]])
    verify(out)

"""Local momentum, wall impulses and ordered action on the registered colour guide."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from . import regional as r
from . import score_clock

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
pack = score_clock.pack
MIRROR = np.arange(243).reshape((3,) * 5).T.ravel()


def step(q, prob, layer):
    """q has a site axis, prob a link axis. Remaining axes can be operator indices."""
    n = len(q)
    assert n == len(prob) + 1 and n >= 2
    shape = (n + 1,) + q.shape[1:]
    energy = np.zeros(shape, dtype=q.dtype)
    force = np.zeros_like(energy)
    active = np.zeros_like(q)
    direction = np.where(np.arange(n) % 2 == layer, -1, 1).reshape(
        (n,) + (1,) * (q.ndim - 1)
    )
    for a in range(layer, n - 1, 2):
        active[a : a + 2] = prob[a]
        force[a + 1] = -2 * prob[a]
    for b in range(1 - layer, n - 1, 2):
        left, right = q[b : b + 2] - active[b : b + 2]
        energy[b + 1] = left - right
        force[b + 1] = left + right
    force[0] = 2 * active[0]
    force[-1] = 2 * active[-1]
    return direction * q, energy, force, active


def readouts(rho, layers, parity):
    """Recover q from first signals and p from one-contact colour repeats."""
    st = r.f.st
    # At the B origin reflect the experiment, including sender and receiver.
    sample = rho[np.ix_(MIRROR, MIRROR)] if parity else rho
    table = r.f.probes(sample, layers, ages=3)
    q = r.f.decode(table)[0][:: (-1 if parity else 1)]
    rep = st.src.repeat_effect(False)
    # For a link outside the matching use only a separate isolated analyser.
    repeat = np.array([np.vdot(rep, st.src.o.region(rho, i, 2)).real for i in range(4)])
    return table, repeat, q, 3 - 4 * repeat, r.channels(sample)


def run(rho, layers):
    data = []
    for i in range(3):
        data.append(readouts(rho, layers, i % 2))
        g = layers[i % 2]
        rho = g @ rho @ g.conj().T
    table, rep, q, p, hist = map(np.array, zip(*data, strict=True))
    m, j, k, d = map(
        np.array, zip(*(step(q[t], p[t], t % 2) for t in range(3)), strict=True)
    )
    assert abs(np.diff(q, axis=0) + np.diff(j[:2], axis=1)).max() < 1e-11
    assert abs(np.diff(m, axis=0) + np.diff(k[:2], axis=1)).max() < 1e-11
    e = (q[:2] + q[1:]) / 2
    f = (m[:2] + m[1:]) / 2
    s = (k[:2, :-1] + k[:2, 1:]) / 2
    assert abs(2 * f - j[:2, :-1] - j[:2, 1:]).max() < 1e-11
    assert abs(e - s - 2 * d[:2]).max() < 1e-11
    action_trace = 2 * d[:2].sum(axis=1)
    wall = 2.5 * (k[:2, 0] + k[:2, -1])
    shift = np.diff(m @ np.arange(-2, 3))
    assert abs(action_trace + wall + shift - q[0].sum()).max() < 1e-11
    return (
        dict(
            first=pack(table),
            repeat=pack(rep),
            q=pack(q),
            momentum=pack(m),
            flow=pack(j[:2]),
            force=pack(k[:2]),
            energy=pack(e),
            flux=pack(f),
            pressure=pack(s),
            trace=pack(action_trace),
            wall=pack(wall),
            moment_change=pack(shift),
            total=pack(q[0].sum()),
        ),
        hist,
        q,
        m,
        k,
    )


def trials():
    states, layers = r.f.st.src.inputs()
    u, x, y = score_clock.launches()

    def pure(a):
        return np.outer(a, a) / (a @ a)

    launches = {
        "reference": states["reference"],
        "X": pure(x),
        "Y": pure(y),
        "mix": (pure(x) + pure(y)) / 2,
        "fringe": pure(u + x),
        **r.f.st.arrivals(),
    }
    return launches, layers


# The first layer alone. Columns label each of the eight regional analysers.
PICK = np.array([0, 1, 3, 5, 7])
CROSS = np.array([0, 2, 4, 6, 7])
OTHER = np.array([0, 2, 1, 4, 3])
SPEED = np.array([0, 0.6, -0.6])


def tickets(v):
    a = np.eye(8)[PICK]
    a[-1] = 0
    x = np.eye(8)[CROSS]
    x[0] /= 2
    sense = np.array([-1, 1, -1, 1, -1])
    d = (1 - sense * v) / (1 + sense * v)
    return r.TICKETS @ (a + d[:, None] * x + x[OTHER] / d[:, None])


def read():
    launches, layers = trials()
    base = json.loads(r.OUT.read_bytes())
    assert base["chart"] == r.f.st.src.shared_relays.preparation(4)
    reference = r.channels(launches["reference"])
    p = reference[0, -3:].sum()
    s = np.log((1 - p) / (2 * p))
    budget = 600
    rows = {}
    for name, rho in launches.items():
        row, hist, q, m, k = run(rho, layers)
        # Predict three directions and three nested settings from two independent instruments.
        predicted = []
        measured = []
        odd_slope = (-(hist[0] - reference) * np.log(reference)).sum(axis=1)
        for v in SPEED:
            u = tickets(v)
            assert u.min() >= 0 and u.sum(axis=1).max() <= budget
            measured.append(u @ odd_slope / budget)
            e = (q[0] + q[1]) / 2
            f = (m[0] + m[1]) / 2
            stress = (k[0, 1:] + k[0, :-1]) / 2
            contraction = (e - 2 * v * f + v * v * stress) / (1 - v * v)
            predicted.append(s * (r.TICKETS @ contraction - p * u.sum(axis=1)) / budget)
        assert abs(np.array(predicted) - measured).max() < 1e-11
        rows[name] = dict(
            **row,
            channel=pack(hist[0]),
            slope=pack(measured),
            prediction=pack(predicted),
        )
    return dict(
        chart=base["chart"],
        unit=UNIT,
        inputs={
            a.name: sha256(a.read_bytes()).hexdigest() for a in (r.OUT, score_clock.OUT)
        },
        speed=pack(SPEED),
        budget=budget,
        cases=rows,
        calibrated_metric=None,
        proper_pressure=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))

"""Predict a stationary beat by three visit distributions and one cyclic phase."""

from hashlib import sha256
from itertools import product
import json
from math import asin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from ..threshold_readout import twins

PAIR = (5, 6)
SHARP = 1
SWEEPS = 16
EPS = 1e-5
SIGNS = (1, -1, 1j, -1j)


def joint(s, layer, g, chi):
    """Return complete joint energy meter rows. Park the common exterior."""
    n = len(s.words)
    done = set()
    costs = []
    rows = []
    for i in range(n):
        if i in done:
            continue
        live = [j for j in layer if s.swaps[j, i] != i]
        group = []
        for bits in product((0, 1), repeat=len(live)):
            x = i
            for j, b in zip(live, bits, strict=True):
                if b:
                    x = s.swaps[j, x]
            group.append(x)
        assert not done.intersection(group)
        done.update(group)
        # Inactive fields and fixed words on active edges give scalar prices.
        e = np.array(
            [chi * sum(f * f for j, f in enumerate(s.fluxes[i]) if j not in live)]
        )
        q = np.ones((1, 1))
        for j in live:
            f = s.fluxes[i][j]
            h = s.fluxes[s.swaps[j, i]][j]
            energies, basis = np.linalg.eigh(
                chi * np.diag([f * f, h * h]) + g * np.array([[1, -1], [-1, 1]])
            )
            e = (e[:, None] + energies).ravel()
            q = np.kron(q, basis.T)
        costs.extend(e)
        block = np.zeros((len(group), n))
        block[:, group] = q
        rows.extend(block)
    assert len(done) == n
    return np.array(costs), np.array(rows)


def cyclic(prefix):
    """Plus and minus-i ports for (0,1,2) against (1,2,0), complete writes."""
    x = np.einsum("i,j,k->ijk", *prefix)
    y = x.transpose(1, 2, 0)
    return [float(np.linalg.norm(x + t * y) ** 2 / 4) for t in (1, -1j)]


def moment(records):
    return np.exp(-1j * np.array(records["energy"])) @ records["probability"]


def closure(records):
    m = np.prod([moment(row) for row in records["visits"]])
    p, q = records["cyclic_ports"]
    b = complex(2 * p - 1, 2 * q - 1)
    if min(abs(m), abs(b)) < 0.32:
        raise ValueError("Require a resolved cyclic product")
    return m / b, m / abs(m), b


def local_row(v, u):
    """Reconstruct the single conditional row from two-word probabilities."""
    a = SHARP
    p = float(abs(v[a]) ** 2)
    assert p > 0.069
    records = []
    value = u[a, a] * p
    for b in np.flatnonzero(abs(u[a]) > 1e-13):
        if a == b:
            continue
        ports = [float(abs(v[a] + np.conj(t) * v[b]) ** 2 / 2) for t in SIGNS]
        y = complex(ports[0] - ports[1], ports[2] - ports[3]) / 2
        value += u[a, b] * y
        records.append(dict(other=int(b), ports=ports))
    assert abs(value) > 0.069
    return dict(sharp=p, interferences=records), value / p


def sample(mode, steps, meters, turns):
    prefix = [t @ mode for t in steps[:3]]
    trials = []
    z = 1
    for v, (energy, rows), u in zip(prefix, meters, turns, strict=True):
        probs = abs(rows @ v) ** 2
        one, ratio = local_row(v, u)
        z *= ratio
        trials.append(
            dict(energy=energy.tolist(), probability=probs.tolist(), conditional=one)
        )
    rec = dict(visits=trials, cyclic_ports=cyclic(prefix))
    lam, omitted, b = closure(rec)
    assert min(abs(moment(r)) for r in trials) > 0.52
    assert abs(lam - z) < 1e-12 and abs(abs(lam) - 1) < 1e-12
    rec.update(
        phase=float(-np.angle(lam)),
        cyclic_phase=float(np.angle(b)),
        visibility=float(abs(b)),
        without_cycle=float(-np.angle(omitted)),
        conditional_phase=float(-np.angle(z)),
    )
    return rec


def predict(runs, initial, n, omit=False):
    a, b = [closure(r)[int(omit)] for r in runs]
    delta = -np.angle(b / a)
    x, y, r, t = initial
    cross = complex(x - y, t - r) / 2
    return dict(
        difference=float(delta),
        lower=float((x + y) / 2 + (cross * np.exp(-1j * n * delta)).real),
    )


def errors(cal):
    def uncertainty(k):
        return max(abs(v - cal[k]) for v in cal[k + "_interval"])

    price = 4 * uncertainty("g") + 64 * uncertainty("chi")
    assert price < 2.1e-7
    visit = asin((15 * EPS + price) / 0.52)
    triangle = asin(2 * sqrt(2) * EPS / 0.32)
    conditional = asin((sqrt(7) * EPS + price) / 0.069)

    def held(delta):
        return (2 + sqrt(2)) * EPS + 0.5 * SWEEPS * delta

    return dict(
        price=price,
        phase=6 * visit + 2 * triangle,
        held=held(6 * visit + 2 * triangle),
        omitted=held(6 * visit),
        conditional=held(6 * conditional),
    )


def read(mounted=False):
    raw = Path(twins.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(raw)
    chart = twins.d.wiring(mounted)
    assert chart == prior["chart"]
    cal = prior["calibration"]
    s, _ = twins.d.sector(chart, twins.ZERO)
    steps, v, _, right, _ = twins.spectrum(chart)
    assert max(sum(f * f for f in row) for row in s.fluxes) == 64
    assert [k for k, i in zip(s.owners, s.words[SHARP], strict=True) if i == 5] == [
        14,
        73,
    ]
    meters = [joint(s, layer, cal["g"], cal["chi"]) for layer in s.layers]
    turns = [expm(-1j * ((q.T * e) @ q)) for e, q in meters]
    runs = [sample(v[:, k], steps, meters, turns) for k in PAIR]
    first, second = v[:, PAIR].T
    initial = [float(right @ abs(first + t * second) ** 2 / 2) for t in SIGNS]
    good = predict(runs, initial, SWEEPS)
    bad = predict(runs, initial, SWEEPS, True)
    # New copies. Neither this terminal result nor an inter-sweep
    # interference measurement supplies any phase to the prediction.
    observed = float(right @ abs(s.evolve(3 * SWEEPS, (first + second) / sqrt(2))) ** 2)
    assert abs(good["lower"] - observed) < 1e-12
    assert abs(bad["lower"] - observed) > 0.17
    return dict(
        twins_sha256=sha256(raw).hexdigest(),
        chart=chart,
        owners=list(s.owners),
        words=[list(w) for w in s.words],
        modes=list(PAIR),
        runs=runs,
        initial=initial,
        sweeps=SWEEPS,
        predicted=good,
        omitted=bad,
        terminal=observed,
        probability_error=EPS,
        budget=errors(cal),
    )


if __name__ == "__main__":
    cli(read, __file__)

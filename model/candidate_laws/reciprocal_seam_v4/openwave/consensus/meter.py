"""Joint entropy and an independent energy comparison on the two true bridges."""

from cmath import exp
from math import asin, atan2, cos, hypot, log, pi, sin, sqrt

import numpy as np

from ...dynamics import Sector
from ...research.free_records.box import cli
from ...research.observer_clock.action import source
from ..local_energy import branch

ORDER = (0, 16, 12)
SETTINGS = (0, pi, pi / 2, -pi / 2)


def release(background):
    # With one marker at 12. Moving its colour to 0 or 16 changes
    # only the two enrolled internal electric readings.
    assert background in (0, 1)
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    charges = {12: 1, 16: 1, 0: 1, 3: -3} if background else {12: 1, 3: 1, 4: 1, 5: -3}
    e = source.potential_field(chart, charges)
    flux = (chart.reading(e, 16, 12), chart.reading(e, 0, 16))
    assert flux == (-1, -1 - background)
    flux = tuple(map(int, flux))
    sectors = []
    for marker in (2, 3):
        s = Sector(
            ((16, 12), (0, 16)), {0: background, 16: background, 12: marker}, flux
        )
        words = [w.index(marker) for w in s.words]
        idx = [words.index(s.owners.index(o)) for o in ORDER]
        assert [s.fluxes[i] for i in idx] == (
            [(-1, -2)] * 3 if background else [(0, 0), (0, -1), (-1, -1)]
        )
        sectors.append((s, idx))
    return sectors


def matrices(sectors, n):
    # Rows index the marker colour. These columns include all free phases.
    banks = []
    for sector, idx in sectors:
        u = np.eye(3, dtype=complex)
        banks.append(np.column_stack([sector.evolve(n, u[:, i])[idx] for i in idx]))
    return np.array(banks)


def propagate(u, wave):
    return np.einsum("kij,kj->ki", u, wave)


def contrast(g, chi):
    d = chi / 2
    w = hypot(g, d)
    return cos(w), d * sin(w) / w, g * sin(w) / w


def prepare(t, c, d):
    # The delivered phase balances the two reciprocal transfer arms.
    col = np.array([cos(t) / sqrt(2), sin(t) * exp(1j * atan2(d, c)), cos(t) / sqrt(2)])
    return np.tile(col / sqrt(2), (2, 1))


def position(v):
    return np.sum(abs(v) ** 2, axis=0)


def energy(sectors, v, active):
    total = 0.0
    for (s, idx), values in zip(sectors, v, strict=True):
        prob = float(np.vdot(values, values).real)
        if prob > 0:
            u = np.zeros(3, complex)
            u[idx] = values / sqrt(prob)
            total += prob * s.work(u, (active,))["total"] / 6
    return total


def scan(u, initial, c, d, b):
    home = []
    for phase in SETTINGS:
        x = initial.copy()
        x[:, 0] *= exp(1j * phase)
        home.append(float(position(propagate(u, x))[0]))
    # Mean of the two inputs on the active pair from terminal positions.
    out = position(propagate(u, initial))
    diff0 = (home[0] - home[1]) / (4 * b)
    diff1 = (home[2] - home[3]) / (4 * b)
    re = (d * diff0 + c * diff1) / (d * d + c * c)
    return home, float((1 - out[2]) / 2 - re)


def h(probs):
    return -sum(p * log(p) for p in probs if p > 0)


def trial(sectors, steps, g, chi, background, t):
    f = chi * (1 - background)
    c, d, b = contrast(g, f)
    middle = prepare(t, c, d)
    first = propagate(steps[1].conj().transpose(0, 2, 1), middle)
    copies = [propagate(u, first) for u in steps]
    np.testing.assert_allclose(copies[1], middle, atol=1e-13, rtol=0)
    # Physical B parity at the end of the first contact, not a trajectory label.
    x, y, z = copies[1].T
    joint = [
        float(sum(abs(x - y) ** 2) / 2),
        float(sum(abs(x + y) ** 2) / 2),
        *map(float, abs(z) ** 2),
    ]
    p = joint[0]
    prices = [[energy(sectors, v, j) for j in range(2)] for v in copies]
    phase_reads, reconstructed = scan(steps[2], first, c, d, b)
    fixed = chi * (5 if background else 1)
    want = fixed + 2 * g * p
    np.testing.assert_allclose(reconstructed, p, atol=1e-13, rtol=0)
    np.testing.assert_allclose(
        [prices[0][0], *prices[1], prices[2][1]], want, atol=1e-13, rtol=0
    )
    return dict(
        t=t,
        locations=[position(v).tolist() for v in copies],
        prices=prices,
        second_switch=prices[2][0] - prices[2][1],
        joint=joint,
        odd_from_0=reconstructed,
        home=phase_reads,
        binary=h([p, 1 - p]),
        mean_log_completions=(1 - p) * log(3),
        deficit=log(4) - h([p, 1 - p]) - (1 - p) * log(3),
        conditional=h(joint) - h([p, 1 - p]),
    )


def read(mounted=False):
    data = branch.read(mounted)
    g, chi = data["g"], data["chi"]
    cases = []
    for background in (1, 0):
        sectors = release(background)
        steps = [matrices(sectors, n) for n in range(3)]
        t = asin(1 / 3)

        def record(angle):
            return trial(sectors, steps, g, chi, background, angle)

        zero, plus, minus = [record(a) for a in (0, t, -t)]
        np.testing.assert_allclose(zero["joint"], 0.25, atol=1e-13, rtol=0)
        np.testing.assert_allclose(
            plus["locations"], minus["locations"], atol=1e-13, rtol=0
        )
        c, d, _ = contrast(g, chi * (1 - background))
        slope = -cos(atan2(d, c)) / sqrt(2)
        epsilon = 1e-5
        high, low = record(epsilon), record(-epsilon)
        slopes = [
            (high["binary"] - low["binary"]) / (2 * epsilon),
            (high["mean_log_completions"] - low["mean_log_completions"])
            / (2 * epsilon),
            (high["prices"][0][0] - low["prices"][0][0]) / (2 * epsilon),
        ]
        np.testing.assert_allclose(
            slopes, np.array([log(3), -log(3), 2 * g]) * slope, atol=5e-9, rtol=0
        )
        control = prepare(0, c, d)
        control[:, 0] = 0
        control *= sqrt(2)
        imbalance = energy(sectors, control, 1) - energy(sectors, control, 0)
        assert abs(imbalance + g) < 1e-13
        cases.append(
            dict(
                background=background,
                angle=atan2(d, c),
                reference=zero,
                positive=plus,
                negative=minus,
                odd_slope=slope,
                slopes=slopes,
                first_switch_imbalance=imbalance,
                initial_contrast=minus["prices"][0][0] - plus["prices"][0][0],
            )
        )
    return dict(
        manifest=data["manifest"],
        order=list(ORDER),
        settings=list(SETTINGS),
        calibrated_g=g,
        calibrated_chi=chi,
        entropy_per_phase=log(3) / (2 * g),
        cases=cases,
    )


if __name__ == "__main__":
    cli(read, __file__)

"""One marker on a three-holder arm, recorded on a specified parity cut."""

from math import log

import numpy as np

from ...research.free_records.box import cli
from ...dynamics import Sector
from ...research.observer_clock.action import source
from ..local_energy import branch
from . import cut, meter

ID = np.eye(3)
S = np.ones((3, 3)) / 3


def projector(i, j):
    u = ID[i] - ID[j]
    return np.outer(u, u) / 2


PA, PB, PC = projector(1, 2), projector(0, 1), projector(0, 2)


def mean(obs, rho):
    w = np.trace(obs @ rho)
    assert abs(w.imag) < 1e-12
    return float(w.real)


def step(a, rho):
    return a @ rho @ a.conj().T


def tangent(period, charged):
    if not charged:
        return ID - 3 * S, None
    # Projection onto the period commutant without choosing eigenvectors.
    m = period - ID * np.trace(period) / 3
    x, y = (m + m.conj().T) / 2, (m - m.conj().T) / (2j)
    z = mean(PA - PB, y) * x - mean(PA - PB, x) * y
    k = mean(PB, z)
    if abs(k) < 1e-6:
        raise ValueError("Singular parity calibration")
    return z / k, k


def arm(charge):
    if charge in (0, 1):
        return meter.release(int(charge == 0))
    assert charge == -3
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    voltage = source.potential_field(chart, {12: -3, 3: 1, 4: 1, 5: 1})
    assert (chart.reading(voltage, 16, 12), chart.reading(voltage, 0, 16)) == (3, 3)
    sec = Sector(((16, 12), (0, 16)), {0: 0, 16: 0, 12: 5}, (3, 3))
    idx = [
        next(j for j, w in enumerate(sec.words) if w[sec.owners.index(i)] == 5)
        for i in meter.ORDER
    ]
    assert [sec.fluxes[j] for j in idx] == [(0, 0), (0, 3), (3, 3)]
    return [(sec, idx)]


def terminals(a, b, g, delta):
    # Count-one and count-two local reconstructions pulled back to launch.
    c, d, h = meter.contrast(g, delta)
    u = complex(c, d)
    arms = [b @ np.diag([1j * j * u.conjugate() / abs(u), 1, 1]) @ a for j in (1, -1)]

    def effect(row):
        return np.outer(row.conj(), row)

    for i in (0, 1):
        x = effect(a[i])
        plus, minus = [effect(q[i]) for q in arms]
        y = ((plus + minus) / 2 - abs(u) ** 2 * x) / h**2
        yield (x + y) / 2 - (-1) ** i * (plus - minus) / (4 * h * abs(u))


def read_case(charge, g, chi):
    charged = charge != 0
    sec = arm(charge)
    a = meter.matrices(sec, 1)[0]
    b = meter.matrices(sec, 2)[0] @ a.conj().T
    period = a @ b
    z, k = tangent(period, charged)
    rates = np.linalg.eigvalsh(z)
    assert abs(rates).max() < 3
    field = chi * (charge**2 * np.diag([0, 1, 2]) if charged else 5 * ID)
    ha, hb = field + 2 * g * PA, field + 2 * g * PB
    records = []
    effect = list(terminals(a, b, g, chi * charge**2))
    if charge in (0, 1):
        np.testing.assert_allclose(effect, cut.charts(charged), atol=1e-12, rtol=0)
    np.testing.assert_allclose(effect, [a.conj().T @ PB @ a] * 2, atol=1e-12, rtol=0)
    for t in (-0.1, 0.0, 0.1):
        m = ID / 3 + t * z
        f = step(b, m)
        np.testing.assert_allclose(step(a, f), m, atol=1e-13, rtol=0)
        np.testing.assert_allclose(m.T, f, atol=1e-13, rtol=0)
        p = 1 / 3 + t
        local = [mean(o, f) for o in effect]
        np.testing.assert_allclose(local, [p, p], atol=1e-13, rtol=0)
        readings = []
        for rho in (m, f):
            prices = [mean(h, rho) for h in (ha, hb)]
            np.testing.assert_allclose(
                prices, [mean(field, m) + 2 * g * p] * 2, rtol=0, atol=1e-13
            )
            signs = [mean(op, rho) for op in (PA, PB, PC)]
            square = mean((hb - ha) @ (hb - ha), rho)
            assert abs(square - 2 * g * g * sum(signs)) < 1e-12
            readings.append(dict(prices=prices, odd=signs, square=square))
        outside = float(m[2, 2].real)
        joint = [p, 1 - p - outside, outside]
        assert min(joint) > 0
        binary = meter.h([p, 1 - p])
        records.append(
            dict(
                t=t,
                start_eigenvalues=np.linalg.eigvalsh(f).tolist(),
                positions=m.diagonal().real.tolist(),
                monitored_motion=float((1 - outside) * abs(b[0, 1]) ** 2),
                imaginary_change=float((m - f)[0, 1].imag),
                switches=readings,
                B_odd_local=local,
                B_register=joint,
                binary=binary,
                mean_log_completions=(1 - p) * log(2),
                deficit=log(3) - binary - (1 - p) * log(2),
            )
        )

    def overlap(u):
        return float(abs(np.trace(S @ u)))

    lower = [3 * g * g * (1 - overlap(u)) for u in (a, b)] if charged else [0.0, 0.0]
    derivative = mean(field, z)
    return dict(
        marker_charge_difference=charge,
        normalizer=k,
        tangent_real=z.real.tolist(),
        tangent_imag=z.imag.tolist(),
        tangent_eigenvalues=rates.tolist(),
        electric_slope=derivative,
        total_slope=2 * g + derivative,
        entropy_per_total_phase=log(2) / (2 * g + derivative),
        squared_sum_floor=lower,
        records=records,
    )


def read(mounted=False):
    calib = branch.read(mounted)
    return dict(
        manifest=calib["manifest"],
        cases=[read_case(flag, calib["g"], calib["chi"]) for flag in (0, 1, -3)],
    )


if __name__ == "__main__":
    cli(read, __file__)

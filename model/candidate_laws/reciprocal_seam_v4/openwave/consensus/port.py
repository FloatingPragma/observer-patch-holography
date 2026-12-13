"""Balanced delivery and a separate two-pulse test of the price reference."""

from math import pi

import numpy as np

from ....reciprocal_seam.coupled.electric_audit import operator_state_tables
from ... import cell, charts, delivery
from ...dynamics import Sector
from ...research.free_records.box import cli
from ...source import check_chart

EDGE = (16, 12)
PROBE = 1 / 18  # phase offset per count, a sensitivity control


def balanced():
    """All chart-30 blade probabilities, joint with an unfiltered arrival."""
    basis, trials = operator_state_tables()
    chart = basis[delivery.CHART]
    raw = trials @ chart
    arms = [raw, chart.conj().T @ raw]
    blades = np.array([np.array(b, complex) for _, b in cell.probe_blades()])
    stay, arrived = cell.route(2, EDGE)
    active = np.array([int(i == 4) for i in cell.LABELS])
    held = np.array([cell.reference(i)[0].count(4) for i in cell.LABELS])
    assert np.all(active + held == 1)

    def bank(a, r):
        d = arrived * np.exp(-2j * (active * a + held * r))
        return np.stack([delivery.detect(t, d, blades) for t in arms])

    base = bank(0, 0)
    shifted = bank(PROBE, PROBE)
    isolated = bank(PROBE, 0)
    np.testing.assert_allclose(base, shifted, atol=1e-13, rtol=0)
    yes = float(np.mean(abs(arrived) ** 2))
    no = float(np.mean(abs(stay) ** 2))
    assert abs(yes + no - 1) < 1e-13
    assert min(base.min(), isolated.min(), yes - base.max(), yes - isolated.max()) >= 0
    return dict(
        chart=delivery.CHART,
        joint_probabilities=int(base.size),
        arrival=yes,
        absence=no,
        portable_max_change=float(abs(base - shifted).max()),
        active_only_max_change=float(abs(base - isolated).max()),
        corrected_idle_blade_3=[float(t[1, 0, 3]) for t in (base, shifted, isolated)],
    )


def flight(n):
    # The extra local store at 16 compensates the lower with +3 in thirds.
    cols = []
    for i in (4, 5):
        s = Sector((EDGE,), {16: i, 12: 0}, (0,))
        assert s.fluxes == ((0,), (-cell.Q[i - 1],))
        cols.append(s.evolve(n))
    return np.array(cols).T


def ramsey(n, a=0, r=0, marked=False):
    """Stronger apparatus control. No launch or arrival is discarded."""
    first = charts.pulse(0, pi / 6)[3:, 3:][:, 0]
    stay, arrival = flight(n) * first
    final = np.array([charts.pulse(j, -pi / 6)[3:, 3:] for j in (0, 1)])
    paths = final * stay
    amps = paths * np.exp(-1j * n * np.array([a, r]))
    local = (abs(amps) ** 2).sum(axis=2) if marked else abs(amps.sum(axis=2)) ** 2
    clicks = np.hstack([local, np.tile(abs(arrival) ** 2, (2, 1))])
    np.testing.assert_allclose(clicks.sum(axis=1), 1, atol=1e-13, rtol=0)
    cross = paths[:, 0, 0] * paths[:, 0, 1].conj()
    matrix = 2 * np.column_stack([cross.real, -cross.imag])
    floor = float(np.linalg.svd(matrix, compute_uv=False)[-1])
    centre = (abs(paths[:, 0]) ** 2).sum(axis=1)
    z = np.linalg.solve(matrix, clicks[:, 0] - centre) if floor > 1e-10 else None
    return dict(
        reports=clicks.tolist(),
        singular_min=floor,
        recovered=None if z is None else z.tolist(),
    )


def read(mounted=False):
    source = check_chart(mounted)
    assert tuple(source["contacts"][0]["edge"]) == EDGE
    records = []
    for n in (0, 1, 2, 4):
        base = ramsey(n)
        shifted = ramsey(n, PROBE, PROBE)
        np.testing.assert_allclose(
            base["reports"], shifted["reports"], atol=1e-13, rtol=0
        )
        records.append(
            dict(
                count=n,
                base=base,
                matched=shifted,
                active_only=ramsey(n, PROBE),
                marked=ramsey(n, marked=True),
            )
        )
    return dict(
        release=source["release"],
        manifest_sha256=source["manifest_sha256"],
        edge=list(EDGE),
        probe=PROBE,
        booked=balanced(),
        extra_ramsey=records,
    )


if __name__ == "__main__":
    cli(read, __file__)

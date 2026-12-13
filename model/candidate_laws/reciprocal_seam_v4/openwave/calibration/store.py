"""Calibrate a weak exchange against two vacancy transfers on the same bridge."""

from scipy.linalg import expm
import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import RATE, Sector
from ...research.free_records.box import cli
from ...research.observer_clock.action import source
from ...source import check_chart


def launch(chart, spectator, pair):
    labels = {3: 1, 4: 1, 5: 2, 6: 2, 7: 3, 8: 3, 9: 5, 10: 0, 11: 4, 12: 0}
    labels[0], labels[16], labels[10] = pair
    other = {0: 12, 5: 9, 1: 3}[spectator]
    labels[12], labels[other] = labels[other], labels[12]
    assert sorted(v for v in labels.values() if v) == [1, 1, 2, 2, 3, 3, 4, 4, 5, 5]
    charges = {k: CHARGE_THIRDS[v] for k, v in labels.items() if CHARGE_THIRDS[v]}
    field = source.potential_field(chart, charges)
    f = -CHARGE_THIRDS[spectator]
    assert chart.reading(field, 0, 16) == chart.reading(field, 16, 12) == f
    s = Sector(((0, 16),), {i: labels[i] for i in (0, 16)}, (f,))
    for word, (flux,) in zip(s.words, s.fluxes, strict=True):
        field[chart.index[0, 16]] = flux
        labels[0], labels[16] = word
        assert all(not sum(field[j] * a for j, a in col.items()) for col in chart.curl)
        assert {k: v for k, v in chart.divergence(field).items() if v} == {
            k: CHARGE_THIRDS[v] for k, v in labels.items() if CHARGE_THIRDS[v]
        }
    return s


def observe(s, *, at_zero=0, portable=0, quartic=0):
    if at_zero or portable or quartic:
        offset = [
            at_zero * (a == 4) + portable * ((a == 4) + (b == 4)) + quartic * f**4
            for (a, b), (f,) in zip(s.words, s.fluxes, strict=True)
        ]
        v = expm(-1j * (s.hamiltonian + np.diag(offset))) @ s.launch()
    else:
        v = s.evolve(1)
    transfer = float(abs(v[1]) ** 2)
    odd = float(abs(v[0] - v[1]) ** 2 / 2)
    return dict(transfer=transfer, odd=odd, gap=RATE * (1 - 2 * odd) / transfer)


def trial(sectors, **changes):
    swap, lower, upper = [observe(s, **changes) for s in sectors]
    indirect = swap["gap"] - lower["gap"]
    np.testing.assert_allclose(indirect, upper["gap"], atol=1e-13, rtol=0)
    return dict(swap=swap, lower=lower, upper=upper, indirect=indirect)


def read(mounted=False):
    info = check_chart(mounted)
    assert info["contacts"][1]["edge"] == [0, 16]
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    rows = []
    for spectator in (0, 5, 1):
        sectors = [
            launch(chart, spectator, pair) for pair in ((5, 4, 0), (5, 0, 4), (0, 4, 5))
        ]
        rows.append(
            dict(
                spectator=spectator,
                f=-CHARGE_THIRDS[spectator],
                registered=trial(sectors),
                local=trial(sectors, at_zero=1 / 18),
                portable=trial(sectors, portable=1 / 18),
                quartic=trial(sectors, quartic=1 / 10000),
            )
        )
    forecast = {}
    for case in ("registered", "local", "portable", "quartic"):
        x, y, z = [r[case]["lower"]["gap"] for r in rows]
        slope = (y - x) / 18
        forecast[case] = dict(coefficient=slope, predicted=x - 6 * slope, observed=z)
    return dict(source=info, trials=rows, held_colour=forecast)


if __name__ == "__main__":
    cli(read, __file__)

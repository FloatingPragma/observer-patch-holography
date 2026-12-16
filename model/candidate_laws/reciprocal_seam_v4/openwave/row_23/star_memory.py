"""Return of the charge imbalance in the silent AD pair. Terminal P bins only."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from ..row_26 import star_price as stars

OUT = Path(__file__).with_suffix(".json")
ORDER = ("AD", "AC", "BD", "BC", "AB", "CD")


def apparatus():
    h, registered, graph, tap = stars.chart()
    labels, field = stars.prepare("AD", h, registered)
    tickets = {
        e: t[-1]
        for e, t in zip(registered, stars.rail_work.survey()[1]["edges"], strict=True)
    }
    path = sorted(("AB", "BC", "CD"), key=tickets.get)
    assert path == ["BC", "AB", "CD"]
    edges = [(h[u], h[v]) for u, v in path]
    sector = stars.Sector(
        edges, {h[x]: labels[h[x]] for x in "ABCD"}, [int(field[k]) for k in edges]
    )
    assert sector.layers == ((0,), (1, 2))
    words = [
        "".join(x for x in "ABCD" if w[sector.owners.index(h[x])] == 5)
        for w in sector.words
    ]
    order = [words.index(w) for w in ORDER]
    codes = []
    for j in order:
        e = field.copy()
        for k, v in zip(edges, sector.fluxes[j], strict=True):
            stars.face_balance.add(e, k, v - e[k])
        z = [Fraction()] * len(graph.area)
        for _ in range(2):
            e, z = stars.face_balance.step(graph, (e, z))
        code = 162 * e[tap]
        assert code.denominator == 1
        codes.append(int(code))
    return sector, order, codes


def calibration():
    record = json.loads(stars.OUT.read_text())
    prices = stars.infer(*record["means_1_2_marked_3"]["AD"][:3])
    return prices["exchange"], prices["detuning"] / 4


def contact(g, d):
    w = np.hypot(g, d)
    return np.exp(-1j * (g + d)) * (
        np.cos(w) * np.eye(2) + 1j * np.sin(w) / w * np.array([[d, g], [g, -d]])
    )


def blocks(g, chi):
    v = contact(g, 4 * chi)
    w = np.exp(-8j * chi) * contact(g, 8 * chi)
    return np.kron(v, v), w, np.exp(-16j * chi), np.exp(-24j * chi)


def action(g, chi):
    outer, w, t, gamma = blocks(g, chi)
    mid = np.diag([1, 0, 0, t, 0, 0])
    for pair in ([1, 4], [2, 5]):
        mid[np.ix_(pair, pair)] = w
    end = np.diag([0, 0, 0, 0, gamma, gamma])
    end[:4, :4] = outer
    return end @ mid


def witness(u):
    two = u @ u[:, 0]
    a = (u[:, :4] @ two[:4])[[0, 3]]
    b = (u[:, 4:] @ two[4:])[[0, 3]]
    ph = a.conj() * b
    linear = 2 * np.column_stack([ph.real, -ph.imag])
    row = np.linalg.inv(linear)[0]
    return abs(a + b) ** 2, row, row @ abs(b) ** 2


def projected(g, chi, periods):
    """Retain two balanced halves. Sum every delayed excursion analytically."""
    outer, w, t, gamma = blocks(g, chi)
    a, b, c = w[0, 0], w[0, 1], w[1, 1]
    history = [np.array([1, 0, 0, 0], complex)]
    for n in range(periods):
        prompt = history[n] * [1, a, a, t]
        for k in range(1, n + 1):
            prompt[1:3] += gamma * b * b * (gamma * c) ** (k - 1) * history[n - k][1:3]
        history.append(outer @ prompt)
    return np.array(history)


def factor(g, chi, z):
    _, w, t, gamma = blocks(g, chi)
    a, b, c = w[0, 0], w[0, 1], w[1, 1]
    r = a + z * gamma * b * b / (1 - z * gamma * c)
    return r * r / t, abs(r - a)


def second_launch(sector, order):
    """Sharp AC with the CD flux transported. The same exterior stays parked."""
    start = sector.swaps[2, order[0]]
    assert start == order[1]
    labels = dict(zip(sector.owners, sector.words[start], strict=True))
    fresh = stars.Sector(sector.edges, labels, sector.fluxes[start])
    assert fresh.exterior == sector.exterior
    offset = [fresh.words.index(sector.words[k]) for k in order]
    one = fresh.evolve(2)[offset]
    two = fresh.evolve(4)[offset]
    # Counterfactual S swaps AB and CD after every outer turn.
    altered = fresh.evolve(2)
    ab, cd = offset[4:]
    altered[[ab, cd]] = altered[[cd, ab]]
    return dict(
        flux_BC_AB_CD=fresh.fluxes[0],
        period_1=(abs(one) ** 2).tolist(),
        period_1_CD_swap=abs(altered[cd]) ** 2,
        period_2_AC_BD=(abs(two[1:3]) ** 2).tolist(),
        period_2_AC_BD_swap=(abs(fresh.evolve(2, altered)[offset[1:3]]) ** 2).tolist(),
    )


def report():
    sector, order, codes = apparatus()
    g, chi = calibration()
    u = action(g, chi)
    expected, row, v = witness(u)
    flip = u.copy()
    flip[4:] *= -1
    raw = [abs(sector.evolve(2 * n)[order]) ** 2 for n in range(1, 9)]
    pred = projected(g, chi, len(raw))
    np.testing.assert_allclose(
        abs(pred[1:]) ** 2, np.array(raw)[:, :4], rtol=0, atol=1e-12
    )
    np.testing.assert_allclose(expected, raw[2][[0, 3]], rtol=0, atol=1e-12)

    def scales(z):
        r, departure = factor(g, chi, z)
        return dict(connected=[r.real, r.imag], memory_amplitude=departure)

    return dict(
        placement=ORDER,
        P_times_162=codes,
        exchange=g,
        electric_coefficient=chi,
        periods_1_to_8=[p.tolist() for p in raw],
        period_2_AD_negative_price=abs((action(g, -chi) @ action(g, -chi))[0, 0]) ** 2,
        period_3_AD_BC_inverted_hidden=(
            abs(np.linalg.matrix_power(flip, 3)[[0, 3], 0]) ** 2
        ).tolist(),
        weights=row.tolist(),
        norm_penalty=v,
        AC=second_launch(sector, order),
        zero=scales(1),
        pi=scales(-1),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))

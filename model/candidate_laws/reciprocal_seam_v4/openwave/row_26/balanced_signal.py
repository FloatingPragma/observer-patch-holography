"""Recover the common field and exchange price through sharp scheduled releases."""

from fractions import Fraction as F
import json
from math import hypot, sin
from pathlib import Path

from ..row_27 import passive_wake as pw
from . import free_return as fr

OUT = Path(__file__).with_suffix(".json")
# A dart selects a face, with turns a+b*t+c*u. All three columns are preparation data.
TURNS = [
    [4080, 4083, 0, 1, 3],
    [4080, 4592, 5, -1, 1],
    [4081, 4083, 2, -1, -2],
    [4082, 6961, 2, 0, -1],
    [4400, 4403, -1, 1, -1],
    [4400, 4592, 3, -2, 0],
    [4401, 4403, 7, -2, -1],
    [4404, 7416, 0, 1, 2],
    [4405, 4407, 3, -3, -1],
    [6960, 7728, 0, 2, 3],
    [6962, 7729, 4, 2, 3],
    [6965, 6967, 1, 0, -1],
    [6968, 7732, 3, -1, -1],
    [6969, 6971, -1, -1, 0],
    [6993, 6995, 1, -1, -1],
    [6997, 7005, 0, 0, -1],
    [7001, 7003, 0, 0, -1],
    [7017, 7019, 1, -1, -2],
    [7408, 7411, -2, -1, 0],
    [7409, 7420, -3, 0, -1],
    [7412, 7415, -2, 2, 0],
    [7412, 7456, -8, 0, 0],
    [7413, 7415, -3, -3, -4],
    [7413, 7421, 2, -3, -3],
    [7424, 7427, 5, 0, 0],
    [7424, 7760, 6, -3, -3],
    [7425, 7427, -3, 0, 2],
    [7425, 7436, 4, 1, -1],
    [7428, 7431, -6, -1, 1],
    [7428, 7560, 7, 0, -4],
    [7432, 7435, -6, 1, 2],
    [7432, 7456, -4, -1, 0],
    [7732, 7735, 0, 0, -3],
    [7733, 7735, -1, -3, -2],
    [7736, 7784, -7, 0, 0],
    [7737, 7739, -2, 0, -1],
    [7745, 7756, 6, 3, 1],
    [7748, 7751, -1, -2, -1],
    [7748, 7780, -1, -2, -1],
    [7749, 7757, -3, -1, -2],
    [7760, 7808, 3, -1, 0],
    [7761, 7763, 4, 1, 2],
    [7762, 7809, -1, -2, -1],
    [7764, 7767, -5, 1, 2],
    [7765, 7767, -2, -2, 2],
    [7765, 7773, -4, -1, 3],
    [7768, 7780, 2, 0, 2],
    [7781, 7783, -1, 0, 1],
    [7812, 7815, -1, -1, -1],
    [7813, 7815, -2, -1, 1],
]


def prepare(t, u=0):
    p, labels, e, pairs, bk = pw.prepare(False)
    for i, j, n in pw.LAUNCH:
        for edge in p.chart.boundary[p.chart.index[pw.iw.wave.link(i, j)]]:
            fr.outside.add(e, edge, -n)
    for i, j, a, b, c in TURNS:
        for edge in p.chart.boundary[p.chart.index[pw.iw.wave.link(i, j)]]:
            fr.outside.add(e, edge, a + b * t + c * u)
    fr.check_charges(e, labels)
    return p, labels, e, pairs, bk


def price_change(g, edge, e, z, j):
    """Subtract before and after using both incident faces independently."""
    new = e.copy()
    fr.outside.add(new, edge, j)
    return fr.pw.CHI * sum(
        fr.balance.density(g, i, (new, z)) - fr.balance.density(g, i, (e, z))
        for i in [g.index[edge], g.index[edge[::-1]]]
    )


def launch(p, labels, e, z, pairs):
    payments = []
    jumps = {}
    for edge in pairs:
        before = e.copy()
        j = fr.release(p, edge, e, labels)
        payments.append(price_change(p.chart, edge, before, z, j))
        jumps[edge] = j
        fr.check_charges(e, labels)
    return list(map(str, payments)), jumps


def calibration():
    """Use only the first two DL records of the independent contact trial."""
    from . import contact_transfer as ct

    source = json.loads(ct.INPUT.read_text())
    first, second = source["trials"][:2]
    r, g, _ = ct.read(first["hop"], first["odd"])
    s, g2, _ = ct.read(second["hop"], second["odd"])
    assert abs(g - g2) < 1e-12
    return g, g * (r - s) / 4


def trial(t, u, active):
    p, labels, e, pairs, bk = prepare(t, u)
    g = p.chart
    z = [F()] * len(g.area)
    stock = labels.copy()
    costs = []
    source = []
    flux = []
    initial = pw.iw.meter(p, bk, labels, e)[:2]
    faces = [g.index[bk], g.index[bk[::-1]]]

    def listen():
        source.append([str(e[d]) for d in pairs])

    listen()
    if active:
        costs, jumps = launch(p, labels, e, z, pairs)
        assert list(jumps.values()) == [4, -4, 4]
        listen()
    history = [e[bk]]
    for _ in range(3):
        e, z = fr.balance.step(g, (e, z))
        history.append(e[bk])
        flux.append([str(3 * g.area[i] * z[i]) for i in faces])
        listen()
    if active:
        pay, reverse = launch(p, labels, e, z, pairs)
        assert all(reverse[d] == -j for d, j in jumps.items())
        costs.extend(pay)
        listen()
    assert stock == labels and history[-1] == e[bk]
    fr.check_charges(e, labels)
    chi = fr.pw.CHI
    charge = fr.pw.CHARGE_THIRDS
    j = charge[labels[bk[1]]] - charge[labels[bk[0]]]
    assert j == -1
    last = history[-1] - history[-2]
    assert last == z[g.index[bk]] - z[g.index[bk[::-1]]]
    delta = price_change(g, bk, e, z, j)
    electric = chi * j * (2 * e[bk] + j)
    hop, odd, two = pw.iw.meter(p, bk, labels, e)
    angle, unit = calibration()
    # Independent measurements on identically prepared copies.
    field = float(delta) * hop
    exchange = 2 * angle * (odd - 0.5)
    expected = -unit * j * float(last) * hop
    assert abs(field + exchange - expected) < 1e-12
    return dict(
        initial_hop_odd=initial,
        raw_face_pairs=flux,
        source_E=source,
        source_cost=costs,
        BK=list(map(str, history)),
        last=str(last),
        electric=str(electric),
        field_if_moved=str(delta),
        hop=hop,
        odd=odd,
        two=two,
        field=field,
        exchange=exchange,
        sum_changes=field + exchange,
        from_last_two=expected,
    )


def inverse_weights(record):
    """Infer two magnetic coefficients using only the first two free writes."""
    e, f, h = map(F, record["BK"][:3])
    (a, b), (c, d) = [list(map(F, pair)) for pair in record["raw_face_pairs"][:2]]
    det = b * c - a * d
    if not det:
        raise ValueError("dependent pilots")
    return 3 * (b * (h - f) - d * (f - e)) / det, 3 * (a * (h - f) - c * (f - e)) / det


def forecast(raw, initial, weights):
    """No terminal electric, material, timing or launch label in the predictor."""
    g, unit = calibration()
    p, o = initial
    left, right = weights
    writes = [(left * F(a) - right * F(b)) / 3 for a, b in raw]
    d = g * (0.5 - o) / p - unit * float(sum(writes))
    w = hypot(g, d)
    hop = (g * sin(w) / w) ** 2
    return dict(
        hop=hop, odd=0.5 - hop * d / g, sum_changes=unit * float(writes[-1]) * hop
    )


def incidence_witness(g, edge):
    """Three darts on one face with three different opposite faces (RailWork.lean)."""
    i = g.index[edge]
    selected = {g.index[edge[::-1]]: edge}
    for d in g.boundary[i]:
        if len(selected) == 3:
            break
        selected.setdefault(g.index[d[::-1]], d)
    assert len(selected) == 3 and i not in selected
    return [list(d) for d in selected.values()]


def contrast(on, off):
    """Work on the difference field from source-port readings only."""
    jumps = [
        F(a) - F(b) for a, b in zip(on["source_E"][1], off["source_E"][0], strict=True)
    ]
    before = [
        [
            F(x) - F(y)
            for x, y in zip(on["source_E"][i + 1], off["source_E"][i], strict=True)
        ]
        for i in (2, 3)
    ]
    return fr.pw.CHI * sum(
        j * (2 * j - x - y) for j, x, y in zip(jumps, *before, strict=True)
    )


def report():
    p, _, _, pairs, bk = prepare(0)
    angle, unit = calibration()
    trials = [
        dict(t=t, u=u, active=trial(t, u, True), parked=trial(t, u, False))
        for t, u in [(0, 0), (1, 0), (-1, 0), (2, 0), (0, -2), (0, 2)]
    ]
    weights = inverse_weights(trials[0]["active"])
    differences = {contrast(t["active"], t["parked"]) for t in trials}
    assert len(differences) == 1
    for row in trials:
        for name in ["active", "parked"]:
            data = row[name]
            held = forecast(data["raw_face_pairs"], data["initial_hop_odd"], weights)
            assert all(abs(v - data[k]) < 1e-12 for k, v in held.items())
            data["predicted"] = held
    return dict(
        manifest=p.faces["runs"]["level202-r3000"],
        source_contacts=list(pw.PAIRS),
        incidence_triplets=[incidence_witness(p.chart, d) for d in pairs + [bk]],
        exchange_angle=angle,
        price_unit=unit,
        difference_energy=str(differences.pop()),
        inverse_weights=list(map(str, weights)),
        trials=trials,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

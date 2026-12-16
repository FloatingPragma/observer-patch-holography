"""Two isolated v4 releases transfer both charges and bring them back with certainty."""

from fractions import Fraction as F
import json
from pathlib import Path

from . import (
    exterior_zero,
    face_balance as balance,
    hidden_face as outside,
    paired_work as pw,
)

OUT = Path(__file__).with_suffix(".json")
TYPES = tuple(1 if x in "ACHJDK" else 5 if x in "BL" else 0 for x in pw.ORDER)


def loops(t):
    """Integer circulations on the matched Level 202 chart."""
    return [
        (1597170000 + a, 1597170000 + b, n)
        for a, b, n in (
            (7432, 7435, 9 + 3 * t),
            (7764, 7767, 2 - t),
            (7765, 7773, 11),
            (7412, 7456, 9 + t),
            (7409, 7420, 8),
            (7733, 7735, 12),
            (7408, 7411, -6),
            (7768, 7780, -12 * t),
            (7412, 7415, 12),
            (7736, 7784, 1),
            (6968, 7732, t),
            (7749, 7757, 11 + t),
            (7425, 7427, -12 * t),
            (7761, 7763, -11 * t),
        )
    ]


def launch(t, extra=()):
    p = outside.Panel()
    g = p.chart
    E = outside.launch(p, TYPES, loops(t) + list(extra))
    for tap in (*outside.LINKS, *p.pairs):
        list(g.series(tap, 2))
    return p, (E, [F()] * len(g.area))


def check_charges(E, labels):
    out = {}
    for (a, _), v in E.items():
        out[a] = out.get(a, 0) + v
    assert all(out.get(a, 0) == pw.CHARGE_THIRDS[x] for a, x in labels.items())
    assert all(a in labels or not v for a, v in out.items())


def release(p, edge, E, labels):
    """Hand off a sharp word only when the two electric prices are equal."""
    a, b = edge
    old = E[edge]
    if old.denominator != 1:
        raise ValueError("nonintegral handoff")
    model = pw.Sector([edge], {a: labels[a], b: labels[b]}, [int(old)])
    assert model.exterior == tuple(
        sum(E[x, y] for y in p.chart.rows[x] if y > 0 and y not in edge)
        for x in model.owners
    )
    target = int(model.swaps[0, 0])
    (new,) = model.fluxes[target]
    if target == 0 or old**2 != new**2:
        raise ValueError("two visits do not give a certain transfer")
    # With g=π/4 the two-visit result is S up to the common electric phase.
    v = model.evolve(2)
    assert abs(abs(v[target]) ** 2 - 1) < 1e-13
    labels.update(zip(model.owners, model.words[target], strict=True))
    outside.add(E, edge, new - old)
    return new - old


# Reverse the negative terms so that the six exterior readings simply add.
SIX = tuple(
    (1597170000 + x, 1597170000 + y)
    for x, y in (
        (7767, 7765),
        (7743, 7742),
        (7432, 7764),
        (7737, 7414),
        (7786, 7789),
        (7733, 7741),
    )
)


def six_readings(panel, electric):
    """Work from one absolute exterior stop given the registered charges and both resonances."""
    home = panel.faces["homes"]
    phi = {home[k]: w for k, w in zip("ABDEKL", (1, 2, -2, -1, -2, 2), strict=True)}
    phi.update({1597177786: -1, 1597177741: 1})
    weights = {}

    def add(edge, w):
        weights[edge] = weights.get(edge, 0) + w
        weights[edge[::-1]] = weights.get(edge[::-1], 0) - w

    for i, w in ((panel.left, 1), (panel.right, 1), (panel.hidden, -2)):
        for edge in panel.chart.boundary[i]:
            add(edge, w)
    for x, v in phi.items():
        for y in panel.chart.rows[x]:
            if y > 0:
                add((x, y), -v)
    assert set().union(*SIX).isdisjoint(set().union(*panel.pairs))
    for edge in SIX:
        add(edge, -1)
    add(panel.pairs[0], 7)
    add(panel.pairs[1], -7)
    assert not any(weights.values())
    charge = sum(
        phi.get(home[x], 0) * pw.CHARGE_THIRDS[k]
        for x, k in zip(pw.ORDER, TYPES, strict=True)
    )
    assert charge == -15
    return pw.CHI * 4 * (sum(electric[edge] for edge in SIX) + charge + 4) / 9


def from_resonance(panel, electric, charges, y1, y2, j):
    """Known opposite currents and certain transfers in both directions."""
    return (
        pw.CHI
        * j
        * (
            exterior_zero.first_score(panel, electric, charges)
            + F(8 * j, 9)
            + 14 * (y2 - y1)
        )
    )


def run(t):
    p, state = launch(t)
    g = p.chart
    trace = [state]
    home = p.faces["homes"]
    E0 = state[0]
    labels = {home[x]: k for x, k in zip(pw.ORDER, TYPES, strict=True)}
    start = labels.copy()
    check_charges(E0, labels)
    early = [
        pw.rates(link, tuple(labels[v] for v in link), E0[link]) for link in p.pairs
    ]
    rows = []
    inputs = []
    payments = []
    for _ in range(2):
        before, z = balance.step(g, trace[-1])
        trace.append((before, z))
        check_charges(before, labels)
        after = before.copy()
        inputs.append([before[link] for link in p.pairs])
        work = F()
        for link in p.pairs:
            j = release(p, link, after, labels)
            dz = z[g.face(*link)] - z[g.face(*link[::-1])]
            work += pw.CHI * j * (2 * before[link] + j - dz)
            check_charges(after, labels)
        trace.append((after, z))
        payments.append(work)
        rows.append([after[link] - trace[-3][0][link] for link in outside.LINKS])
    assert labels == start
    inferred = p.infer(rows)
    work, pulse = outside.prices(inferred)
    core = {p.left, p.hidden, p.right}
    cut = balance.cut(g, core, trace)
    assert work == pw.CHI * cut[-1] == sum(payments)
    taps, phi = exterior_zero.ports(p)
    q = {v: pw.CHARGE_THIRDS[start[v]] if v in start else 0 for v in phi}
    external = {link: trace[1][0][link] for link in taps}
    y1, y2 = (row[outside.YX] for row in rows)
    assert from_resonance(p, external, q, y1, y2, 4) == work
    six = {edge: trace[1][0][edge] for edge in SIX}
    assert six_readings(p, six) == work
    assert payments[-1] == 0
    assert [E0[k] for k in p.pairs] == [t - 2, 2]
    assert inputs == [[-2, 2], [2, -2]]
    assert inferred == (4, -4, t, 0)
    return dict(
        t=t,
        circulations=loops(t),
        launch=[str(E0[k]) for k in p.pairs],
        early=early,
        inputs=[list(map(str, v)) for v in inputs],
        increments=[list(map(str, row)) for row in rows],
        outside=list(map(str, inferred)),
        six=[str(six[e]) for e in SIX],
        exterior_first=[[a, b, str(val)] for (a, b), val in external.items()],
        YX_changes=[str(y1), str(y2)],
        cut_over_chi=list(map(str, cut)),
        payments=list(map(str, payments)),
        work=str(work),
        pulse=str(pulse),
    )


def report():
    local = json.loads(pw.blind_gap.OUT.read_text())["measured"]
    g = pw.blind_gap.decode(local[0][:2], local[1][:2])["exchange"]
    rows = [run(t) for t in (-1, 0, 1)]
    for row in rows:
        estimate = g * sum((0.5 - odd) / p for p, odd, _ in row["early"])
        assert abs(estimate - float(F(row["work"]))) < 1e-13
        row["early_prediction"] = estimate
    launches = json.loads(outside.OUT.read_text())
    return dict(
        release=launches["release"],
        manifests=launches["manifests"],
        order=pw.ORDER,
        types=TYPES,
        contacts=pw.PAIRS,
        links=outside.LINKS,
        six_links=SIX,
        early_columns=["hop", "odd", "second_hop"],
        cut_columns=["storage", "out1", "out2", "sum"],
        cases=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

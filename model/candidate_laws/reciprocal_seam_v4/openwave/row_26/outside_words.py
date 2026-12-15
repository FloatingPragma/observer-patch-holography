"""Recover the three-colour comparisons from one observer's terminal answers."""

from itertools import permutations
import json
from pathlib import Path

from flint import acb, arb, arb_mat, ctx

from ..row_27 import joined_light as light
from . import return_clock as rc

OUT = Path(__file__).with_suffix(".json")
n = rc.matched.n
ORDERS = tuple(permutations(range(3)))
TIMES = (6, 9, 12, 15, 18)
# Identity, GH, GI, HI, real and imaginary parts of GH GI in the I G H order.
BASE = (1, 3, 3, 3, 9, 1)


def history(last):
    """One column of the regular representation, holding the exterior fixed."""
    ii = acb(0, 1)
    g = arb.pi() / 4
    d = arb(1) / 216
    w = (g * g + d * d).sqrt()
    z = (-2 * ii * d).exp()
    u = {(v, p): acb(int(v == 3 and p == ORDERS[0])) for v in range(4) for p in ORDERS}
    for j in range(last):
        edge = j % 3
        vout = dict.fromkeys(u, acb(0))
        for (v, p), amplitude in u.items():
            if v in (edge, edge + 1):
                sign = 1 if v == edge + 1 else -1
                scale = amplitude * z ** (2 - edge) * (-ii * (g + d)).exp()
                vout[v, p] += scale * (w.cos() + ii * sign * d * w.sin() / w)
                vout[v - sign, p] += scale * ii * g * w.sin() / w
            else:
                m = edge - int(v < edge)
                q = list(p)
                q[m], q[m + 1] = q[m + 1], q[m]
                scale = amplitude * z ** (3 - v) / (1 + ii)
                vout[v, p] += scale
                vout[v, tuple(q)] += ii * scale
        u = vout
        yield u


def trace_row(u, v, r):
    """Tr(M_v rho M_r*) as an affine form on permutation means."""
    x = dict.fromkeys(ORDERS, acb(0))
    for p in ORDERS:
        for q in ORDERS:
            key = tuple(p[q.index(k)] for k in range(3))
            x[key] += u[v, p] * u[r, q].conjugate()
    a, b, c, f, h, e = (x[t] for t in ORDERS)
    return [a, b, c, e, f + h, acb(0, 1) * (f - h)]


def instruments():
    shots = list(history(21))
    vacancy = []
    for j in (*TIMES, 21):
        row = trace_row(shots[j - 1], 3, 3)
        assert all(x.imag.contains(0) for x in row)
        vacancy.append([x.real for x in row])
    u = shots[6]
    a = trace_row(u, 1, 1)
    b = trace_row(u, 2, 2)
    c = trace_row(u, 1, 2)
    triple = arb_mat(
        [
            [(x - y).real for x, y in zip(a, b, strict=True)],
            [x.real for x in c],
            [x.imag for x in c],
        ]
    )
    return vacancy, triple


def handoff():
    """Incidence at the one far port from three oriented electric writes."""
    weight, _, s, receivers, seams, h = light.chart()
    # GH and GI in the joined tree. The four-holder path takes IG instead.
    assert seams[:, 4] == s and seams[:, 2] == -s
    assert light.d.EDGES[-1] == (light.d.H, light.d.V)
    tap = receivers["P0"].T * weight
    values = [(tap * drive)[0] / 3 for drive in (2 * s + h, s + h, h, 0 * h)]
    assert [9 * x for x in values] == [3, 2, 1, 0]
    shots = list(history(12))
    rows = []
    for j, slots in [(9, [1, 2]), (12, [0, 1, 2])]:
        for slot in slots:
            rows.append([v.real for v in trace_row(shots[j - 1], slot, slot)])
    return rows


def frame():
    """Columns mapping centred steady changes of the nine to the local means."""
    real, imag = n.powers()
    x, y, z = (n.swap(k) for k in ("GH", "GI", "HI"))
    indices = [1, 2, 4, 6]
    arrays = [(real, x), (real, y), (real, z), (real, x @ y), (imag, x @ y)]
    rows = []
    for table, op in arrays:
        mean = n.traces(table, n.EYE)
        values = n.traces(table, op)
        assert 42 * values[0] == mean[0] * int(op.trace())
        rows.append(
            [(42 * a - b * int(op.trace())) for a, b in zip(values, mean, strict=True)]
        )
    # The five local changes obey one exact linear relation at all 48 settings.
    assert all(a - 2 * b + c + 2 * t == 0 for a, b, c, _, t in zip(*rows, strict=True))
    return arb_mat(
        [[arb(int(row[j])) / (42**2 * n.DEN) for j in indices] for row in rows]
    )


def target():
    a = arb(2).log() / 3 + arb(3).log() / 10
    k = 3 * arb(3).log() / 10
    return arb_mat([[a / 2, a / 2, a / 2, -k / 2, 0]])


def flatten(x):
    return [a for r in x.tolist() for a in r]


def vector(x):
    assert all(a.rad() < arb("1e-25") for a in flatten(x))
    return [round(float(a), 12) + 0.0 for a in flatten(x)]


def readback(survey, goal, hold):
    assert abs(survey.det()) > arb("1e-13")
    lift = survey.inv()
    assert abs(arb_mat(survey.tolist()[:-1] + goal.tolist()).det()) > arb("1e-13")
    gain = goal * lift
    pred = hold * lift
    return dict(
        determinant_times_1e12=vector(arb_mat([[survey.det() * 10**12]]))[0],
        dZ_per_rate=vector(gain),
        rate_21_change_per_rate=vector(pred),
        dZ_error_multiplier_ceiling=int(
            sum(map(abs, flatten(gain))).ceil().unique_fmpz()
        ),
        rate_21_error_multiplier_ceiling=int(
            sum(map(abs, flatten(pred))).ceil().unique_fmpz()
        ),
    )


def report():
    homes, _, priorities = rc.registration()
    with ctx.workprec(192):
        vacancy, triple = instruments()
        basis = frame()
        full = arb_mat([r[1:] for r in vacancy[:-1]])
        hold = arb_mat([vacancy[-1][1:]])
        label = target()
        steady = arb_mat(full.tolist()[:4]) * basis
        pilot = arb_mat([r[1:] for r in triple.tolist()]) * basis
        assert abs(arb_mat(pilot.tolist() + (label * basis).tolist()).det()) > arb(
            "4e-10"
        )
        assert abs(arb_mat(pilot.tolist() + [steady.tolist()[1]]).det()) > arb("2e-11")
        # Cofactors solve the three null equations exactly. Signs and gains
        # are certified for the exact solution, without rounding its weights.
        cof = [
            (-1) ** i * arb_mat([a[:i] + a[i + 1 :] for a in pilot.tolist()]).det()
            for i in range(4)
        ]
        hidden = arb_mat([[v / sum(map(abs, cof))] for v in cof])
        if (label * basis * hidden)[0, 0] < 0:
            hidden = -hidden
        assert all(x.contains(0) for x in flatten(pilot * hidden))
        assert (label * basis * hidden)[0, 0] > arb(".00697")
        gap = arb_mat([r[1:] for r in vacancy]) * basis * hidden / 8
        assert gap[0, 0].contains(0) and gap[1, 0] > arb(".0000503")
        blank = arb_mat([[arb(int(i != 5)) / b] for i, b in enumerate(BASE)])
        ports = arb_mat(handoff())
        rays = arb_mat([r[1:] for r in ports.tolist()])
        assert abs(rays.det()) > arb("1e-10")
        return dict(
            release=n.reg.RELEASE,
            manifest_sha256=n.reg.DIGEST,
            homes=dict(zip("IGHV", homes, strict=True)),
            reciprocal_priorities=priorities,
            scope="Transferred triple, no intermediate inspection. Simulated rates on V's writes.",
            marks=[*TIMES, 21],
            blank_rates=vector(arb_mat(vacancy) * blank),
            all_triples=readback(full, label, hold),
            steady_four=readback(steady, label * basis, hold * basis),
            receiver=dict(
                port=list(light.PORTS["P0"]),
                readout_times_9_in_IGHV_order=[3, 2, 1, 0],
                trial_stops_and_bins=[[9, 2], [9, 1], [12, 3], [12, 2], [12, 1]],
                blank_rates=vector(ports * blank),
                forecast=readback(rays, label, hold),
            ),
            invisible_at_GH=dict(
                cosine1_sine123=vector(hidden),
                dZ=vector(label * basis * hidden)[0],
                difference_at_V_plus_minus_one_sixteenth=vector(gap),
            ),
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

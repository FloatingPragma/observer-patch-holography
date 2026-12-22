"""A paid retrace as a test of a direction-odd relative phase."""

import json

from flint import acb, acb_mat, arb, ctx

from ... import candidate as law
from . import bounds, memory, one_tick, transit

CELLS = tuple((i, j) for i in range(9) for j in range(9))
DELTA = "0.01"


def perturb(projectors, angle):
    return bounds.channel(projectors[1] + projectors[0] * acb(0, angle).exp())


def panels(geo, route, sign):
    """Address-corrected tables in the same preparation and readout frame."""
    trace, start, pulses, rates = geo
    (axes, prefixes), (other, suffixes) = transit.names(route)
    assert axes == other
    d, e = transit.upper(9), transit.upper(8)
    ready = rates[9]["R"]
    hold = {c: pulses[k, sign] * ready * d for c, k in axes.items()}
    letters = rates[9] | hold
    columns = [memory.after(word, start, letters) for word in prefixes]
    prep = acb_mat([[col[i, 0] for col in columns] for i in range(9)])
    rows = []
    for word in suffixes:
        row = trace * ready * d
        for c in reversed(word):
            row = row * letters[c]
        rows.append([row[0, i] for i in range(9)])
    read = acb_mat(rows)
    axis = transit.port(0, route[1])
    tables = {"I": read * prep, "P": read * pulses[axis, sign] * ready * d * prep}
    tables.update({c: read * op * prep for c, op in rates[9].items()})
    # Immediate outward payment and refund, retaining tag 4 on departure.
    turn = pulses[axis, -sign]
    tables["M"] = transit.tables(geo, route, sign)({})
    _, _, _, proj = bounds.geometric()

    for key, t in [("+", arb(DELTA)), ("-", -arb(DELTA))]:
        first = turn * ready * perturb(proj, t)
        second = turn * rates[8]["R"] * perturb(proj, -t)
        tables[key] = read * second * first * prep * (d * e / 2)
    data = {key: transit.measured(tables.get, key) for key in tables}

    # Two additional vectors of experiments with no middle insertion.
    def rounded(x):
        return arb(memory.decimal(memory.value(x), 70), "1e-70")

    row, col = trace * ready * d * prep, read * start
    data["row"] = acb_mat([[rounded(row[0, j]) for j in range(9)]])
    data["col"] = acb_mat([[rounded(col[i, 0])] for i in range(9)])
    return data


def echo(ready, inverse, moving):
    """Strip off the calibrated turns and the common response scale."""
    raw = inverse * moving * inverse
    det = memory.value(raw.det())
    assert det > 0
    scale = (det.log() / 9).exp()
    normalized = raw * (1 / scale)
    return one_tick.trace(normalized), one_tick.trace(
        ready * normalized
    ) / one_tick.trace(ready)


def solve(data):
    base = data["I"]
    assert abs(base.det()) > 0
    inv = base.inv()
    low, high, theta, projector = transit.clock(inv, data)
    ready, hold = data["R"] * inv, data["P"] * inv
    turn = hold * ready.inv()
    h = one_tick.trace(projector * turn * projector * turn.inv()).sqrt()
    step = turn.inv() * ready
    predicted = step * step * base
    scale = memory.value(data["M"][0, 0] / predicted[0, 0])
    held = 0
    for i, j in CELLS[1:]:
        error = abs(predicted[i, j] * scale - data["M"][i, j])
        assert error < arb("1e-19"), error
        held += 1
    assert abs(scale - (transit.upper(9) * transit.upper(8)) ** 2 / 2) < arb("1e-18")
    inverse = step.inv()
    trace, signed = echo(ready, inverse, data["M"] * inv)
    assert abs(trace - 9) < arb("1e-14") and abs(signed - 1) < arb("1e-14")
    r = (low / high).sqrt() * acb(0, theta).exp()
    denom = abs(2 + r) ** 2
    slope = 6 * (1 - h) * r.imag / denom
    controls = {}
    for key, t in [("+", arb(DELTA)), ("-", -arb(DELTA))]:
        tr, s = echo(ready, inverse, data[key] * inv)
        z = acb(0, t).exp()
        expected = 2 + r + (1 - h) * (z - 1 + r * (z.conjugate() - 1))
        assert abs(tr - (3 - 2 * (1 - h) * (1 - t.cos())) ** 2) < arb("1e-14")
        assert abs(s - abs(expected) ** 2 / denom) < arb("1e-14")
        controls[key] = dict(trace=float(tr), signed=float(s))
    return dict(
        trace=float(trace),
        signed=float(signed),
        h=float(h),
        held=held,
        slope=float(slope),
        phase=float(theta),
        scale=float(scale),
        control=controls,
    ), {
        key: memory.value((data["row"] * inv * predicted * scale * inv * state)[0, 0])
        for key, state in [
            ("direct", data["col"]),
            ("wait", data["W"] * inv * data["col"]),
        ]
    }


def records(data, route, sign, graph):
    """Full address exposure for each retrace. Replay one cell per native table."""
    (_, inputs), (_, outputs) = transit.names(route)
    raw = {}
    for i, j in CELLS:
        steps = transit.protocol(route, sign, inputs[j], outputs[i], {})
        raw[i, j] = transit.exposure(steps) * float(memory.value(data["M"][i, j]))
    assert min(raw.values()) > 0
    # Common preparation and analysis. Replace only the two retrace steps.
    i, j = 1, 2
    steps = transit.protocol(route, sign, inputs[j], outputs[i], {})
    k = len(inputs[j])
    _, op, tag = steps[k]
    assert tag == "tag"
    hold = law.Opportunity("load", op.index, 1 - op.choice)
    face = law.Opportunity("face", transit.FACES[0], 0)
    tests = {"I": [], "P": [(0, hold, "hold")], "M": steps[k : k + 2]}
    tests.update({c: [(0, face, c)] for c in "RW"})
    for name, insertion in tests.items():
        observed, _, bills = transit.native(
            steps[:k] + insertion + steps[k + 2 :], sign, graph
        )
        assert bills == ([1, -1, 1] if name == "M" else [1])
        assert abs(observed - float(memory.value(data[name][i, j]))) < 1e-11 * observed
    example = {name: float(memory.value(data[name][i, j])) for name in ("M", "+", "-")}
    difference = abs(example["+"] - example["-"])
    assert difference < 1e-16 if route[1] == 1 else difference > 9e-8
    return dict(minimum=min(raw.values()), example=example, probability=raw[i, j])


def short(forecast, route, sign, graph, geo):
    """One prior wait at 0, outward move, refund and an onward move."""
    trace, start, pulses, rates = geo
    axis = transit.port(0, route[1])
    turn = pulses[axis, -sign]
    ready = rates[9]["R"]
    d, e = transit.upper(9), transit.upper(8)
    _, _, _, proj = bounds.geometric()
    results = {}
    for name, marks in [("wait", "W"), ("direct", "")]:
        steps = transit.protocol(route, sign, "", "", {0: marks})
        joint, prior, bills = transit.native(steps, sign, graph)
        assert bills == [1, -1, 1]
        assert abs(float(forecast[name]) - joint) < 1e-11 * joint
        probe = memory.after(marks, start, rates[9])
        cases = {}
        for key, t in [("M", arb(0)), ("+", arb(DELTA)), ("-", -arb(DELTA))]:
            first = turn * ready * perturb(proj, t)
            second = turn * rates[8]["R"] * perturb(proj, -t)
            arrival = second * first * probe * (d * e / 2)
            p = memory.value((trace * arrival)[0, 0])
            assert abs(float(p) - prior) < 1e-12
            cases[key] = float(memory.value((trace * ready * d * arrival)[0, 0]) / p)
        assert abs(cases["M"] - joint / prior) < 1e-12
        diff = (cases["+"] - cases["-"]) * sign
        if marks and axis != 1:
            assert diff > 3e-7
        else:
            assert abs(diff) < 1e-16
        results[name] = dict(
            approval=cases, probability=float(joint * transit.exposure(steps))
        )
    return results


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    rows = {}
    with ctx.workprec(480):
        geo = transit.geometry()
        for sign in (1, -1):
            cases = {}
            for peer in (1, 4, 6):
                route = (0, peer, 0)
                data = panels(geo, route, sign)
                row, forecast = solve(data)
                row["short"] = short(forecast, route, sign, graph, geo)
                row.update(records(data, route, sign, graph))
                plus, minus = row["control"]["+"], row["control"]["-"]
                if peer == 1:
                    assert row["h"] == 1 and plus == minus
                    assert plus["trace"] == 9 and plus["signed"] == 1
                else:
                    assert (
                        0.93569 < row["h"] < 0.93570
                        and 0.00265 < row["slope"] < 0.00266
                    )
                    assert (
                        minus["signed"] < 1 < plus["signed"] and plus["trace"] < 8.99997
                    )
                cases[str(peer)] = row
            rows[str(sign)] = cases
    return dict(
        rows=rows,
        perturbation=float(DELTA),
        short_held=12,
        held=sum(r["held"] for panel in rows.values() for r in panel.values()),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))

"""Transfer one lower with fixed suppliers and no final transverse displacement."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess

from .. import measure as t
from ......electric import repair_terms

OUT = Path(__file__).with_name("readings.json")
CHART = t.phase.FieldChart(range(12), t.EDGES, [[(i, 1) for i in range(6)]], [1])
GROUND = t.phase.Vacuum(CHART)
PROGRAMS = {"return": [0, 1, 2, -1, 2, 1, 0, 5, -1, 5, 0, 1], "direct": [0, 1]}


def stationary(site, leaves):
    leaf = [int(j in leaves) for j in range(6)]
    net = [v - 3 * (j == site) for j, v in enumerate(leaf)]
    e = [sum(net[: j + 1]) for j in range(6)]
    return tuple(x - F(sum(e), 6) for x in e) + tuple(-x for x in leaf)


def transfer(stocks, initial, program):
    labels = list(stocks)
    e, b = initial, [F(0)]
    trace, ops = [], []
    current = [0] * 12
    age = 1
    peak = t.cost(e, b[0])

    def record():
        assert t.tags(e) == tuple(t.Q[x] for x in labels)
        trace.append(
            dict(links=list(map(str, e)), B=str(b[0]), lower=t.SITES[labels.index(5)])
        )

    record()
    for j in program:
        if j < 0:
            e, b = CHART.step(e, b)
            age += 1
        else:
            x, y = t.EDGES[j]
            assert {labels[x], labels[y]} == {stocks[1], 5}
            term = t.swap_term(labels[x], labels[y])
            labels[x], labels[y] = term.left, term.right
            current[j] += term.flux
            w = tuple(term.flux * int(k == j) for k in range(12))
            ops.append((w, age))
            e = tuple(a + v for a, v in zip(e, w, strict=True))
        peak = max(peak, t.cost(e, b[0]))
        record()
    assert labels.index(5) == 2 and labels[6:] == stocks[6:]
    assert current == [3, 3] + [0] * 10
    return trace, ops, e, b[0], peak


def compare(initial, ops, n):
    late = [(w, age + n) for w, age in ops]
    v = GROUND.visibility(CHART, late, ops, 18)
    rates = {}
    for j in (-3, 0, 3):
        bias = tuple(x + j * c for x, c in zip(initial, t.FACE, strict=True))
        angle = t.phase.phase_kappa(CHART, bias, late, ops)
        assert angle == t.phase.phase_kappa_from_records(CHART, bias, late, ops)
        angle /= 18
        x, y = t.phase.reading(v, float(angle))
        rates[str(j)] = dict(
            phase=str(angle), visibility=round(v, 12), X=round(x, 12), Y=round(y, 12)
        )
    return rates


def run(collider=None):
    if collider:
        t.archive(collider)
    cases = {}
    for key in ("024", "015", "123"):
        leaves = list(map(int, key))
        stocks = [5] + [4] * 5 + [1 if j in leaves else 4 for j in range(6)]
        initial = stationary(0, leaves)
        final = stationary(2, leaves)
        start, end = t.cost(initial, F(0)), t.cost(final, F(0))
        assert all(F(x).denominator == 1 for x in initial)
        blank = [5] + [0] * 5 + stocks[6:]
        traces, tests, paths = [], {}, {}
        for name, program in PROGRAMS.items():
            trace, ops, e, b, peak = transfer(stocks, initial, program)
            assert transfer(blank, initial, program) == (trace, ops, e, b, peak)
            traces.append(trace)
            rates = {str(n): compare(initial, ops, n) for n in (1, 9)}
            if name == "return":
                assert e == final and b == 0
                for n, readings in rates.items():
                    for r in readings.values():
                        assert F(r["phase"]) == (start - end) * int(n) / 3
                        assert r["visibility"] == 1.0
            else:
                assert sum(e[:6]) == 6 and t.cost(e, b) == end + F(1, 6)
                for readings in rates.values():
                    assert len({r["phase"] for r in readings.values()}) == 3
                    assert all(0 < r["visibility"] < 1 for r in readings.values())
            tests[name] = rates
            paths[name] = dict(
                program=program,
                peak=str(peak),
                final=trace[-1],
                field_work=str(t.cost(e, b) - start),
            )
        cases[key] = dict(
            stocks=stocks,
            vacancy_control=blank,
            initial=list(map(str, initial)),
            opening=str(start),
            arrival=str(end),
            stationary_work=str(end - start),
            paths=paths,
            tests=tests,
        )
        if collider:
            data = dict(
                sites=t.SITES,
                initial=list(map(int, initial)),
                stocks=stocks,
                vacancy_control=blank,
                edges=[[t.SITES[x], t.SITES[y]] for x, y in t.EDGES],
                programs=list(PROGRAMS.values()),
            )
            actual = json.loads(
                subprocess.check_output(
                    ["node", t.HERE / "meter.mjs", collider],
                    input=json.dumps(data).encode(),
                )
            )
            assert actual == traces
            data["stocks"] = blank
            assert (
                json.loads(
                    subprocess.check_output(
                        ["node", t.HERE / "meter.mjs", collider],
                        input=json.dumps(data).encode(),
                    )
                )
                == traces
            )
    # Compare a lower and a double against a vacant port on separate copies.
    assert len(repair_terms(5, 0)) == 1 and all(
        r.collar and {r.left, r.right} == {4, 5} for r in repair_terms(6, 0)
    )

    # On the vacancy arm, compare the actual owner at every free record.
    def exposures(program):
        owner = 0
        occupancy = [0] * 6
        for j in program:
            if j < 0:
                occupancy[owner] += 1
            else:
                a, b = t.EDGES[j]
                assert owner in (a, b)
                owner = b if a == owner else a
        assert owner == 2
        return occupancy

    idle = [-1] * 9
    early = exposures(PROGRAMS["return"] + idle)
    late = exposures(idle + PROGRAMS["return"])
    delta = [a - b for a, b in zip(early, late, strict=True)]
    assert delta == [-9, 0, 9, 0, 0, 0]
    sensitivity = dict(early_minus_delayed=delta)
    for name, per_site in [
        ("field_only", [0] * 6),
        ("receiver_only", [0, 0, 1, 0, 0, 0]),
        ("all_sites", [1] * 6),
    ]:
        angle = -F(sum(a * b for a, b in zip(per_site, delta, strict=True)), 36)
        x, y = t.phase.reading(1, float(angle))
        sensitivity[name] = dict(phase=str(angle), X=round(x, 12), Y=round(y, 12))
    return dict(
        vacancy_delay_nine=sensitivity,
        release="20261203-electric-seams-v1",
        run="level202-r7904",
        manifest_sha256=t.native.MANIFEST,
        sites=t.SITES,
        cases=cases,
        rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.write:
        OUT.write_text(body)
    assert OUT.read_text() == body
    print(
        "Checked twelve routes, all signed exchanges and 36 early and delayed comparisons."
    )

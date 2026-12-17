"""Independent scheduling, coherent evolution, clock and field checks."""

import json
from itertools import combinations
from math import atanh, pi, sqrt

import networkx as nx
import numpy as np
import pytest
from scipy.linalg import expm

from . import (
    phase_minimum,
    phase_order,
    phase_price,
    phase_score,
    phase_time,
    wave_source,
)
from .home_clock import LOCAL
from .test_motion import same, saved


def test_archive_and_replay():
    chart = saved("phase_chart")
    assert chart["manifest_sha256"] == wave_source.read()["manifest_sha256"]
    rebuilt, owners = wave_source.build(wave_source.fork.cached(chart["ports"]), 6)
    assert chart["support"] == rebuilt and set(chart["ports"]) == set(map(str, owners))
    assert rebuilt["upto"] == [6, 19, 44, 94, 143, 202]
    assert len(rebuilt["field"]) == 921
    for mod in (phase_order, phase_price, phase_score, phase_time, phase_minimum):
        same(json.loads(json.dumps(mod.make())), saved(mod.__name__.split(".")[-1]))


def extensions(frame):
    # Independent enumeration by linear extensions and all choices of
    # adjacent ties. Keep exactly the schedules that preserve strict order.
    order = nx.DiGraph(frame["order"])
    result = set()
    edges = sorted(order)
    for word in nx.all_topological_sorts(order):
        for breaks in range(1 << (len(word) - 1)):
            t = {
                e: 1 + (breaks & ((1 << i) - 1)).bit_count() for i, e in enumerate(word)
            }
            if all(t[u] < t[v] for u, v in order.edges):
                result.add(tuple(t[e] for e in edges))
    return [dict(zip(edges, p, strict=True)) for p in sorted(result)]


def test_minimal_contacts_and_wait_absence():
    for lab, frame in saved("wave_map")["receivers"].items():
        tags = extensions(frame)
        proof = saved("phase_minimum")["receivers"][lab]
        assert len(tags) == 151
        assert [sum(max(d.values()) == n for d in tags) for n in range(5, 9)] == [
            5,
            36,
            70,
            40,
        ]
        assert len({tuple(x[k] for k in proof["variable"]) for x in tags}) == 151
        for e, (a, b) in proof["witnesses"].items():
            assert a in tags and b in tags and max(a.values()) == max(b.values())
            assert {k for k in a if a[k] != b[k]} == {e}
        assert len(proof["witnesses"]) == 6
        scan = saved("phase_order")["receivers"][lab]
        target = scan["counts"]["times"]["b"]
        assert all("records" not in r for r in scan["counts"]["control"].values())
        assert [proof["target"][t]["size"] for t in "abc"] == [2, 3, 4]
        row = phase_minimum.waits(target)
        alternatives = [phase_minimum.waits(t) for t in tags if t != target]
        assert all(
            any(d[i] == row[i] and d[j] == row[j] for d in alternatives)
            for i, j in combinations(row, 2)
        )
        for triple in proof["target"]["b"]["choices"]:
            assert not any(all(d[e] == row[e] for e in triple) for d in alternatives)


def test_all_151_coherent_sweeps():
    frame = saved("wave_map")["receivers"]["A"]
    tags = extensions(frame)
    s = saved("phase_order")["receivers"]["A"]["counts"]
    tree = nx.Graph([tuple(e) for e in s["edges"]])
    depth = nx.single_source_shortest_path_length(tree, s["outlet"])
    E = np.diag([depth[i] / 108 for i in LOCAL])
    # An independent generator on the position basis. No response
    # phases or interference data are used to calculate these blocks.
    delta = {}
    for e in s["edges"]:
        a, b = np.eye(9)[list(map(LOCAL.index, e))]
        delta[e] = np.outer(a - b, a - b) * pi / 4
    gates = {}

    def group(row):
        if row not in gates:
            gates[row] = expm(-1j * (E + sum(delta[k] for k in row)))
        return gates[row]

    def sweep(times):
        f = np.eye(9)
        for n in range(1, max(times.values()) + 1):
            f = group(tuple(sorted(k for k, v in times.items() if v == n))) @ f
        return f

    base = {}
    for times in tags:
        u = sweep(times)
        assert abs(abs(u) ** 2 - np.array(frame["transfer"])).max() < 2e-6
        n = max(times.values())
        first = base.setdefault(n, u)
        for power in [1, 2, 7, 23]:
            assert (
                abs(
                    abs(np.linalg.matrix_power(u, power)) ** 2
                    - abs(np.linalg.matrix_power(first, power)) ** 2
                ).max()
                < 5e-14
            )
        # Check both sides of each fringe against the true group counts,
        # even for all the schedules absent from the receipts.
        for e, rec in s["edges"].items():
            i, j = map(LOCAL.index, e)
            a = group((e,))

            def c(b, d, i=i, j=j):
                return np.conj(d[i, i] * b[i, i]) * d[i, j] * b[j, i]

            z = np.exp(-1j * (E[j, j] - E[i, i]))
            norm = c(a, a)
            assert abs(z - np.exp(-1j * rec["price"])) < rec["price_error"]
            for side, v in enumerate([c(a, u), c(u, a)]):
                earlier = side == 0
                prediction = z ** (times[e] - 1 if earlier else n - times[e])
                for edge in times:
                    if edge == e or (times[edge] < times[e]) != earlier:
                        continue
                    if set(e) & set(edge):
                        prediction *= c(group((edge,)) @ a, a) / (norm * z)
                ratio = v / (norm * prediction)
                assert ratio.real > 0 and abs(ratio.imag) < 3e-14


def test_clock_reference_and_frequency_control():
    d = 1 / 216
    g = pi / 4
    omega = sqrt(g * g + d * d)
    h = d / omega
    u = expm(1j * np.array([[d, g], [g, -d]]))
    c = np.cos(2 * omega)
    q = np.diag([1, 0])
    rho = (q - 2 * c * u @ q @ u.conj().T + u @ u @ q @ u.conj().T @ u.conj().T) / (
        2 - 2 * c
    )
    pinched = np.diag(rho.diagonal().real)
    assert abs(pinched[0, 0] - pinched[1, 1] - h * h) < 1e-14
    tau = d / atanh(h * h)
    assert 1.00001158 < tau / (omega / atanh(h)) < 1.00001159
    r = saved("phase_time")
    assert r["largest_drift"] < 5e-8 and r["min_active_control"] > 3.47e-5
    for lab in r["observers"].values():
        for m in lab.values():
            lo, hi = m["idle_bounds"]
            assert (
                lo < tau < hi and abs(m["polarization"] - h * h) < 2 * phase_order.EPS
            )
    with pytest.raises(ValueError, match="disappearing"):
        x = saved("phase_lapse")["receivers"]["A"]["on"]["ab"]
        x["blank"][1] = [0] * 4
        phase_order.measure("ab", x, [], True)


def test_displaced_field_against_rational_step():
    # Compare with the earlier direct propagation using exact rational
    # arithmetic. No Gaussian integrals or new prices occur in that reader.
    data = saved("phase_checks")
    prior = saved("wave_stops")["tests"]["6"]
    exact = dict(zip(prior["opened"], prior["reports"], strict=True))
    scoring = saved("phase_score")["reports"]
    assert saved("phase_price")["failure_bound"] < 1.56e-13
    for i, t in enumerate("AB"):
        assert len(set(data["cases"])) == len(exact) == 162
        for tag, row in zip(data["cases"], data["meter"][t]["challenge"], strict=True):
            y, mod = phase_score.angle(row, 10**13)
            assert mod > 0.997
            assert abs(y * 54 * 1e6 - exact[tag][i]) < 0.5001
        a = scoring[t]
        assert a["counts"]["resolved"] == a["precision"]["resolved"] == 162
        assert a["counts"]["changed_rejected"] == [161, 158][i]
        assert a["precision"]["changed_rejected"] == 162
        assert a["counts"]["changed_correct"] == [1, 2][i]
        assert a["counts"]["field_to_idle"][0] < 1 < a["counts"]["field_to_idle"][1]
        assert sum(b["histograms"] for b in a["checks"].values()) == 144
    with pytest.raises(ValueError, match="calibrated"):
        phase_score.angle([[1, 1], [1, 1]], 2)
    with pytest.raises(ValueError, match="overlap"):
        phase_score.tag(0.1, {"a": 0.101, "b": 0.099}, 0.002)

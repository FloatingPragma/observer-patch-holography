"""Independent checks of receipts and scope of the observer comparisons."""

import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import camera, geometry, colour, spheres
from .test_records import receipt


def test_sphere_replay():
    r = spheres.read()
    check(r, receipt(spheres))
    assert sum(row["strict"] for row in r["levels"]) == 302
    assert sum(row["eligible"] for row in r["levels"]) == 91
    assert sum(row["paths"] for row in r["levels"]) == 103
    for level in r["levels"]:
        for item in level["cases"]:
            arm = r["predictions"][item["setting"]]
            launch = item["sampled_lower"]
            d = (
                np.array(arm["with_upper"])[:, launch]
                - np.array(arm["erased"])[:, launch]
            )
            assert np.max(abs(d[:3])) < 1e-12
            assert 0.04428 < np.max(abs(d[4])) < 0.05
            np.testing.assert_allclose(
                np.max(abs(d), axis=1),
                np.array(arm["difference_tv"])[:, launch],
                atol=1e-12,
            )


def test_tree_sparse():
    # Explicit sparse transitions from the actual two weak alternatives. Build
    # the local exponentials from the changed charge on each oriented link.
    import networkx as nx
    from collections import defaultdict
    from ...dynamics import RATE
    from ..tie_code.study import Q

    for row, result in zip(
        receipt(geometry)["layouts"], receipt(camera)["layouts"], strict=True
    ):
        tree = nx.Graph(row["edges"])

        def flux(w, a, b):
            t = tree.copy()
            t.remove_edge(a, b)
            return sum(Q[w[i]] for i in nx.node_connected_component(t, a))

        dist = np.asarray(row["distances"])
        v = {}
        for x in (4, 5):
            labels = list(row["colours"])
            labels[0], labels[3], labels[6], labels[9] = 5, x, 9 - x, 4
            v[tuple(labels)] = (-1) ** x / np.sqrt(2)
        for i, layer in enumerate(row["layers"][:2], 1):
            idle = [e for j, e in enumerate(row["edges"]) if j not in layer]
            v = {
                w: z * np.exp(-1j * sum(flux(w, *e) ** 2 for e in idle) / 108)
                for w, z in v.items()
            }
            for edge in layer:
                a, b = row["edges"][edge]
                out = defaultdict(complex)
                for w, z in v.items():
                    u = list(w)
                    u[a], u[b] = u[b], u[a]
                    h = np.diag(
                        [flux(w, a, b) ** 2, flux(u, a, b) ** 2]
                    ) / 108 + RATE * np.array([[1, -1], [-1, 1]])
                    stay, move = expm(-1j * h)[:, 0]
                    out[w] += stay * z
                    out[tuple(u)] += move * z
                v = out
            enclosed = sum(
                abs(z) ** 2
                * np.array(
                    [
                        sum(Q[w[k]] for k in np.flatnonzero(dist <= r)) / 3
                        for r in range(4)
                    ]
                )
                for w, z in v.items()
            )
            np.testing.assert_allclose(
                enclosed, result["readings"][i]["N"]["enclosed"], atol=1e-12, rtol=0
            )
        assert result["readings"][-1]["N"]["matched_enclosed"][0] < 0


def test_cross_sign_direct():
    # Compare the five-column calculation with direct operations in 90 orders.
    words, b = colour.products()
    projections, swaps = colour.reduced()
    s = receipt(colour)
    vec = (b[:, 0] + 1j * b[:, 1]) / np.sqrt(72)
    compressed = (projections[0] + 1j * projections[1]) / np.sqrt(2)
    response = colour.responses(
        np.outer(compressed.conj(), compressed), swaps, s["even"], s["odd"]
    )
    for (i, j, k), values in zip(s["triples"], response["one_three"], strict=True):
        ij = colour.action(words, i, j)
        jk = colour.action(words, j, k)
        for sign, expected in zip((1, -1), values, strict=True):
            z = (vec + 1j * sign * vec[ij]) / np.sqrt(2)
            p = float(np.linalg.norm(z - z[jk]) ** 2) / 4
            assert abs(expected - (s["even"] + p * (s["odd"] - s["even"]))) < 1e-12
    assert response["peak"] > 0.01


def test_changing_when_motion_starts():
    from pathlib import Path
    import json
    from ..continuous_repair.law import Record, build
    from . import boundary

    r = boundary.read()
    check(r, receipt(boundary))
    np.testing.assert_allclose(
        [x["strict"] for x in [r["registered"], *r["changed_order"]]],
        [1, 0.5, 0],
        rtol=0,
        atol=2e-14,
    )
    start = Record((6, 0, 4), (0, 0), (0, 0))
    rows, _, _, h = build(start, ((0, 1), (1, 2)))
    pilot = json.loads(Path(__file__).with_name("pilot.json").read_text())
    assert r["owners"][:3] == pilot["sites"] and r["manifest_sha256"] == pilot["level1"]
    for entry in pilot["readings"]:
        prob = (
            abs(expm(-1j * entry["exposure"] * h.toarray())[:, rows.index(start)]) ** 2
        )
        for idx, key in enumerate(("mark25_66", "mark66_67")):
            read = sum(p for p, w in zip(prob, rows, strict=True) if w.collars[idx])
            assert abs(read - entry[key]) < 2e-12
        singles = sum(
            p for p, w in zip(prob, rows, strict=True) if all(0 < t < 6 for t in w.tags)
        )
        assert abs(singles - entry["allSingles"]) < 2e-12


def test_handoff_counterfactuals():
    from collections import Counter
    from ...source import RUNS
    import json
    from . import handoff

    r = handoff.read()
    check(r, receipt(handoff))
    # Force the exchange branch at a single mixed visit, then execute the
    # entire remaining history or stop at the first different strict decision.
    info = json.loads((RUNS / "manifest.json").read_text())["runs"]
    for x, y in zip(info, r["levels"], strict=True):
        with np.load(RUNS / x["archive"]) as data:
            events, start = handoff.contacts(
                data["primary_rows"], data["neighbors"], data["reverse"]
            )
        history, _ = handoff.replay(events, start)
        count = Counter()
        for i, (_, a, b, u, v) in enumerate(history):
            start[a], start[b] = u, v
            if sorted((u, v)) != [0, 1]:
                continue
            trial = start.copy()
            trial[a], trial[b] = v, u
            key = "mixed_done"
            for _, c, d, before_c, before_d, old in events[i + 1 :]:
                if trial[c] != before_c or trial[d] != before_d:
                    key = "mixed_changes_load_only"
                if int(abs(trial[c] - trial[d]) == 2) != old:
                    key = "mixed_changes_guard"
                    break
                if old:
                    trial[c] = trial[d] = 1
            count[key] += 1
        for k, v in count.items():
            assert v == y["counts"][k]


def test_schedule():
    from ...dynamics import Sector
    from . import schedule

    r = schedule.read()
    check(r, receipt(schedule))
    # Four-site algebra control, including a disjoint layer.
    s = Sector(((0, 1), (2, 3), (1, 2)), {0: 5, 1: 0, 2: 4, 3: 0}, (2, -1, 0))
    assert s.layers == ((0, 1), (2,))
    for n in (1, 2, 3, 9):
        answer = schedule.compile_visits(s, n, reverse=True)
        expected = np.column_stack([s.evolve(n, x) for x in np.eye(len(s.words))])
        np.testing.assert_allclose(answer, expected, atol=3e-13, rtol=0)
    assert any(abs(x["home"] - x["no_idle_phase"]) > 0.01 for x in r["readings"])

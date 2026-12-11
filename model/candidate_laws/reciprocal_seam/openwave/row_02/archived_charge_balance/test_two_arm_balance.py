"""Reconstruct the native nearby electric and charge comparisons over rational incidences."""
import json
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
REPLAY = json.loads((HERE / "two-arm-balance.json").read_text())
CHART = json.loads((HERE.parents[1] / "row_30/collective-wiring.json").read_bytes())


def test_native_two_arm_charge_and_work():
    assert [level["winding"] for level in REPLAY["panel"]] == [-1, 0, 1]
    track, bridge, rim = CHART["faces"]
    join, peer, home, right, fourth, fifth = track
    for level in REPLAY["panel"]:
        winding = level["winding"]
        assert sorted((run["clockwise"], run["changed"]) for run in level["releases"]) == [
            (False, False), (False, True), (True, False), (True, True)
        ]
        assert [tip["tip"] for tip in level["tipControls"]] == [peer, right]
        assert sorted((c, s, a) for c, _, s, a in level["heralds"]) == [
            (0, 4, 1), (0, 5, -1), (1, 4, 1), (1, 5, -1)
        ]
        edges = [(e["a"], e["b"]) for e in CHART["edges"]]
        fields = dict.fromkeys(edges, Fraction(0))
        def sense(u, v):
            return (u, v) if u < v else (v, u)
        def sign(u, v):
            return 1 if u < v else -1
        def read(u, v):
            return fields[sense(u, v)] * sign(u, v)
        def add(u, v, value):
            fields[sense(u, v)] += sign(u, v) * value

        # After the birth, the two routes from home to join each carry half the charge.
        for route in ([home, peer, join], [home, right, fourth, fifth, join]):
            for u, v in zip(route, route[1:]):
                add(u, v, Fraction(-3, 2))
        drain = [join, bridge[5], bridge[4], bridge[3], *rim[2:5]]
        for (u, v), value in zip(zip(drain, drain[1:]), [-3, -3, -3, -3, -2, -1]):
            add(u, v, value)
        circuit = [home, right, fourth, fifth, join, peer, home]
        for u, v in zip(circuit, circuit[1:]):
            add(u, v, 3 * winding)

        for tip in level["tipControls"]:
            f = read(home, tip["tip"])
            assert Fraction(tip["prior_thirds"]) == f
            assert Fraction(tip["after_thirds"]) == f + 3
            assert Fraction(tip["forced_work_c4"]) == ((f + 3)**2 - f**2) / 36
            assert tip["received"][track.index(tip["tip"])] == [1, "-3"]
        before = fields.copy()
        for run in level["releases"]:
            assert len(run["advanced"]) == 3
            fields = before.copy()
            route = run["route"]
            cyclic = track if run["clockwise"] else track[::-1]
            i = cyclic.index(home)
            assert route == (cyclic[i:] + cyclic[:i])
            holder = home
            assert run["before"] == [[int(s == home), str(-3 * int(s == home))] for s in track]
            currents = []
            for u, v in zip(route, route[1:]):
                moved = run["changed"] and holder == u
                currents.append(3 if moved else 0)
                if moved:
                    add(u, v, 3)
                    holder = v
            assert run["primary_current_thirds"] == currents
            expected = [[int(s == holder), str(-3 * int(s == holder))] for s in track]
            assert run["arrivals"] == expected

            magnetic = [Fraction(0) for _ in CHART["faces"]]
            for mark in run["advanced"]:
                for j, face in enumerate(CHART["faces"]):
                    sides = list(zip(face, face[1:] + face[:1]))
                    magnetic[j] -= sum(read(u, v) for u, v in sides) / 3
                for face, b in zip(CHART["faces"], magnetic):
                    for u, v in zip(face, face[1:] + face[:1]):
                        add(u, v, b / 3)
                assert Fraction(mark["remote"]) == read(*REPLAY["field_reader"])
                assert mark["reading"] == expected

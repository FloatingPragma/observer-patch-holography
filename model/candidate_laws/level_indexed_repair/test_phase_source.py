"""Source inference and the finite clock-rate bound on level-indexed repair v0.1."""

from itertools import product
from pathlib import Path
from runpy import run_path

SOURCE = (Path(__file__).parent / "experiments" / "source_cone_geometry" / "arrivals"
          / "reciprocity" / "replies" / "pulses" / "source")


def test_unknown_start_and_controls():
    read = run_path(str(SOURCE / "read.py"))
    assert read["check"]() == {"correct": 5376, 8: 896, 3: 896, "reject": 896,
                                "alias": 896, "paired": 256}


def test_one_bit_or_six_time_bins():
    pair = run_path(str(SOURCE / "pair.py"))
    assert pair["check"]() == {
        "commissioned": 24192, "commissioned_late_ties": 6912,
        "commissioned_remaining": 0, "control": 24192,
        "control_late_ties": 6912, "control_remaining": 6912,
    }


def test_prefix_bound_and_two_nonoverlapping_periods():
    assert run_path(str(SOURCE / "rates.py"))["check"]() == {
        "predictions": 48384, "shifted": 320, "prefixes": 115200,
    }


def test_transients_and_integer_bounds():
    pair = run_path(str(SOURCE / "pair.py"))
    path = pair["G"]["PATHS"][-1]
    model = pair["R"]["P"]
    orbit = model["cycle"](path, 144)
    latest = 0
    assert len(pair["MENU"]) == len(set(pair["MENU"].values())) == 21
    for extra in pair["MENU"]:
        counts = tuple(extra.count(v) for v in path)
        z = {v: 1 + int(extra.count(v) == 2 and v in path[1:-1]) for v in path}
        for v in path:
            assert 3*z[v] >= extra.count(v) + sum(z.get(u, 0) for u in model["DOORS"][v])
        for hand in product(range(3), repeat=len(path)):
            state = hand, counts
            phase = -model["coordinate"](path, state, 144)
            for i in range(63):
                if state == orbit[(phase+i) % 144][0]:
                    latest = max(latest, i)
                    break
                state = model["step"](path, state)[0]
            else:
                raise AssertionError((extra, hand))
    assert latest == 62


def test_fringe_rates_and_false_agreement():
    r = run_path(str(SOURCE / "fringes.py"))
    assert r["check"]() == {"correct": 24192, "repeat": 168, "caught": 152, "alias": 8}
    for bins, bound, shifts in [((55, 21), 0.00950691704433, (55, 89)),
                                ((55, 21, 18, 48), 0.9863302539371, (63, 81))]:
        loss, places = r["losses"](bins)
        assert abs(loss-bound) < 1e-12 and places == shifts


def test_three_paths_on_complete_spheres():
    r = run_path(str(SOURCE / "three.py"))
    assert r["check"]() == {"joint": 7285, "withheld_bits": 4250304, "alias": 94, "paired": 92}


def test_three_paths_on_every_initial_hand():
    from itertools import combinations_with_replacement

    r = run_path(str(SOURCE / "three.py"))
    model = r["R"]["P"]
    contacts = r["load"]()[0]["contacts"]
    doors = r["tagged"]({int(h): pair[0] for h, pair in contacts.items()})
    for path in r["ARMS"]:
        model["WEIGHT"].update(zip(path, r["G"]["WEIGHTS"]))
        orbit = model["cycle"](path, 144, doors)
        latest = 0
        for hand in product(range(3), repeat=5):
            for pair in combinations_with_replacement(range(6), 2):
                state = hand, tuple(pair.count(i+1) for i in range(5))
                phase = -model["coordinate"](path, state, 144, doors)
                for t in range(63):
                    if state == orbit[(phase+t) % 144][0]:
                        latest = max(t, latest)
                        break
                    state = model["step"](path, state, doors)[0]
                else:
                    raise AssertionError((path, hand, pair))
        assert latest == 62


def test_the_unknown_appointment_over_its_full_range():
    r = run_path(str(SOURCE / "three.py"))
    lookup = r["table"]()
    for k in range(144):
        for s in r["G"]["MENU"]:
            phases = tuple((k-w) % 144 for w in r["delays"](s))
            assert r["decode"](phases, lookup) == (k, s)
        assert r["decode"]((k, k, k), lookup) == (k, ())


def test_local_readings_and_affine_transfer():
    local = run_path(str(SOURCE / "local.py"))
    raw = []
    assert local["check"](raw) == ({
        "correct": 67824, "repeat": 471, "bits": 5463600, "near_tie": 0,
        "shifted_errors": 2124676, "far_tie": 48846, "linked": 21352,
    }, {0: 231922, 1: 41258})
    shape = run_path(str(SOURCE / "shape.py"))
    assert shape["audit"](raw) == (4, ((329,), (527,), (356,)), 18904, 272)


def test_local_dial_for_both_orders_at_every_site():
    local = run_path(str(SOURCE / "local.py"))
    contacts = local["T"]["load"]()[0]["contacts"]
    doors = local["T"]["tagged"]({int(h): pair[0] for h, pair in contacts.items()})
    for path in local["ARMS"]:
        for order in product((1, -1), repeat=5):
            layout = {u: doors[u][::i] for u, i in zip(path, order)}
            dial, _ = local["dial"](path, layout)
            assert set(dial.values()) == set(range(144))
            # Dropping even one reading must leave an ambiguous pair.
            for i in range(5):
                assert len({w[:i]+w[i+1:] for w in dial}) < len(dial)


def test_same_total_between_separate_preparations():
    changes = run_path(str(SOURCE / "changes.py"))
    assert changes["check"]() == {"same": 7379, "changed": 158766, "alias": 46}

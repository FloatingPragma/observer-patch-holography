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

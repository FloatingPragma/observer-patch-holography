"""Audit the calibration bound, withheld comparisons and five-source timing exclusion."""

from pathlib import Path
import runpy

EXPERIMENTS = Path(__file__).parent / "experiments"
WIDTHS = EXPERIMENTS / "collective_current/flight_clocks/contact_clocks/widths"
ARRIVALS = EXPERIMENTS / "source_cone_geometry/arrivals"


def test_identified_delay_space():
    audit = runpy.run_path(str(WIDTHS / "clocks.py"))
    assert audit["calibration"]() == [
        (108, 87, 97), (108, 87, 152), (108, 87, 146), (378, 312, 152)
    ]


def test_separate_receivers():
    check = runpy.run_path(str(WIDTHS / "predict.py"))
    counts, pairs, examples = check["score"]()
    assert pairs == {(3, 11): 3510, (3, 5): 3530, (11, 5): 3532}
    assert counts == {
        "arms": 768, "short": 34, "queries": 17262, "fixed": 10572,
        "unlinked": 1106, "offset": 5584, "shift": 8930, "payer": 20,
        "credit": 1888, "blocks": 26, "different": 12, "all_new": 0,
    }
    settings, pair, ordinal, a, b = examples["different"]
    assert (settings, pair, ordinal) == ((31000, 3, False), (3, 11), 13)
    assert a[:4] == (16, True, 38, 15) and b[:4] == (16, True, 39, 16)
    settings, pair, ordinal, a, b = examples["payer"]
    assert (settings, pair, ordinal) == ((31001, 2, False), (3, 5), 2)
    assert a[0] == b[0] == 2
    assert a[4:6] == ((0, 12), (0, 6)) and b[4:6] == ((0, 16), (0, 16))


def test_error_certificate_requires_positive_definiteness():
    positive = runpy.run_path(str(ARRIVALS / "error.py"))["positive"]
    assert positive([[2], [1, 4]])
    assert not positive([[2], [2, 2]])
    assert not positive([[2], [-3, 4]])


def test_arrival_dates_and_controls():
    audit = runpy.run_path(str(ARRIVALS / "check.py"))
    assert audit["audit"]() == [
        ((1477, 1, False), 5181, (2545, 32, 210, [3, 12, 3, 12, 12]),
         (2336, 32, 210, [2, 4, 1, 5, 5]), {0: 2289, -1: 36, 1: 11}),
        ((1477, 1, True), 5181, (2545, 32, 210, [5, 8, 3, 12, 13]),
         (2336, 32, 210, [2, 4, 1, 5, 5]), {0: 2289, -1: 36, 1: 11}),
        ((31091, 1, False), 5138, (2545, 32, 210, [3, 12, 3, 12, 12]),
         (2328, 32, 210, [2, 4, 1, 5, 5]), {0: 2264, -1: 3, 1: 61}),
        ((31091, 2, False), 5138, (2545, 30, 210, [14, 13, 3, 5, 4]),
         (2339, 30, 210, [6, 6, 1, 2, 2]), {0: 2275, -1: 57, 1: 7}),
    ]

"""Check the clock conversion solver in the original two-weight coordinates."""

from fractions import Fraction
from itertools import combinations, product
import json
import gzip
from math import atan2
from random import Random

import numpy as np
import pytest

from .__main__ import (CENTER, CENTER_HASH, PHASES, RECEIPT, SHOTS, acquire, check_face,
                       check_sample, native_words, phase, read_bound, tick_counts)
from .coverage import compatible, maximum, strips
from .global_bound import cover, profile


def test_complete_archived_receipt():
    assert json.dumps(acquire(), separators=(",", ":"), sort_keys=True) + "\n" == RECEIPT.read_text("utf-8")


def test_release_uses_the_two_clear_output_addresses():
    parent = json.loads(gzip.decompress(PHASES.read_bytes()))
    out = json.loads(RECEIPT.read_bytes())["terminal_work"]
    release = parent["joined_release"]
    home, left, right = release["face"]
    assert out["marked_from_to"] == [home, right]
    assert out["clear_ports"] == [home, left]
    window = parent["compared"]["centre"]["windows_by_address"][str(release["sweep"])]
    for i, (rates, raw) in enumerate(zip(out["rates_times_1e9"], out["clear_home_ramsey_counts"], strict=True)):
        old = window["clocks"][i]["rate_enclosures"]
        # Incoming clear port 7 has become the marked destination. Its rate
        # must not silently price either clear output on this release.
        (a,b),(c,d) = raw
        estimate = atan2(c-d, a-b) / 10
        assert rates[1][0] <= estimate * 10**9 <= rates[1][1]
        assert rates[2][0] <= old[1][0] * 10**9 <= rates[2][1]
        assert rates[1][0] > old[2][1] * 10**9
    for arm, bank_counts in out["joined_counts_by_step"].items():
        assert list(map(sum, zip(*bank_counts.values()))) == release["arms"][arm]["observed_joined"]
    for settings, minimum in (("nominal", 0.05349), ("trigger_stretch", 0.04979)):
        for banks in out["work_times_1e9"][settings].values():
            assert min(lo for lo, _ in banks) > minimum * 10**9


def vertices(panels):
    """Enumerate line intersections in (left,right), including both axes."""
    lines = {(1, 0, 0), (0, 1, 0)}
    for (p, P), (q, Q), (r, R) in panels:
        for m, a, b in product((1, 2), repeat=3):
            lines.update(((a*q, b*r, m*P), (a*Q, b*R, m*p)))
    best = 0
    for (a, b, k), (c, d, h) in combinations(sorted(lines), 2):
        det = a*d-b*c
        if det:
            x = Fraction(k*d-b*h, det)
            y = Fraction(a*h-k*c, det)
            if min(x, y) >= 0:
                best = max(best, sum(bool(compatible(s, x, y)) for s in panels))
    return best


def test_positive_control_and_clock_exchange():
    # x=2/3, y=5/3, with the three underlying gaps varying by date.
    panels = [((2*j+5*k, 2*j+5*k), (3*j, 3*j), (3*k, 3*k))
              for j, k in ((1, 5), (3, 2), (7, 4), (2, 1), (4, 8))]
    assert all(compatible(row, Fraction(2, 3), Fraction(5, 3)) for row in panels)
    assert maximum(panels)[0] == maximum([(m, b, a) for m, a, b in panels])[0] == len(panels)
    # Independently swap labels across selected dates and compare to the other solver.
    mixed = [(m, b, a) if i % 2 else (m, a, b) for i, (m, a, b) in enumerate(panels)]
    assert maximum(mixed)[0] == vertices(mixed)


def test_no_common_conversion_duplicate_and_endpoint():
    unit = ((1, 1), (1, 1), (1, 1))
    far = ((9, 9), (1, 1), (1, 1))
    assert maximum([unit, unit, far])[0] == 2
    # Equal second clear lines at quite different first ports share x=0.
    boundary = [((1, 1), (k, k), (1, 1)) for k in (1, 100, 10000, 1000000)]
    assert maximum(boundary)[0] == 4
    assert compatible(boundary[-1], 0, 1)
    with pytest.raises(ValueError):
        strips([(0, 1)]*3)


def test_arrangement_against_independent_vertex_enumerator():
    rng = Random(764901)
    for _ in range(12):
        panels = [[(v, v+rng.randrange(2)) for v in rng.sample(range(1, 24), 3)] for _ in range(4)]
        n, (x, y) = maximum(panels)
        assert sum(bool(compatible(row, x, y)) for row in panels) == n == vertices(panels)
        bounds = cover(panels, depth=4)
        assert bounds["attained"] <= n <= bounds["upper"]


def test_cell_union_counts_dates_and_rejects_overflow():
    low = np.array([[3, 3, 5], [7, 7, 7], [4, 0, 1]])
    high = np.array([[7, 4, 6], [7, 6, 7], [4, -1, 0]])
    assert profile(low, high)[0] == 2
    assert cover([((2, 2), (1, 1), (1, 1))]*4)["attained"] == 4
    with pytest.raises(OverflowError):
        cover([((10**15, 10**15), (1, 1), (1, 1))])


def test_refusals_counts_and_date_binding(tmp_path):
    raw = json.loads(read_bound(CENTER, CENTER_HASH))
    owner, = raw["owners"]
    sample = {"run": raw["run"], "owners": [dict(owner, history=[owner["history"][i] for i in (0,178,999)])]}
    check_sample(sample, raw)
    wrong_type = json.loads(json.dumps(sample))
    wrong_type["owners"][0]["history"][0]["sweep"] = True
    with pytest.raises(ValueError, match="query"):
        check_sample(wrong_type, raw)
    sample["owners"][0]["history"] = sample["owners"][0]["history"][::-1]
    with pytest.raises(ValueError, match="query"):
        check_sample(sample, raw)
    row = raw["owners"][0]["history"][0]
    altered = tmp_path / "center.json"
    row["click_word_A"] ^= 1
    altered.write_text(json.dumps(raw), encoding="utf-8")
    with pytest.raises(ValueError, match="digest"):
        read_bound(altered, CENTER_HASH)
    with pytest.raises(ValueError, match="date"):
        native_words(row, (10, 0, 7), 1)
    with pytest.raises(ValueError, match="ports"):
        check_face({"triangle": [10, 7, 0], "clocks": [{}, {}]}, (10, 0, 7))
    with pytest.raises(ValueError, match="counts"):
        phase({"ramsey_counts": [[-1, SHOTS+1], [0, SHOTS]]}, np.pi/2)
    half = SHOTS//2
    with pytest.raises(ValueError, match="quadratures"):
        phase({"ramsey_counts": [[half, half], [half+1, half-1]]}, np.pi/2)
    assert tick_counts({"click_word_A": 2}, {"click_word_A": 4}, "A", (0, 1, 2)) == (0, 1, 1)

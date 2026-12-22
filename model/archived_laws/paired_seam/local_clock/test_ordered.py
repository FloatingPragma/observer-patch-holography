"""Check local scheduling, pulse cancellation, and measurements of a mismatched arm."""

from math import hypot, pi

import numpy as np
import pytest

from ..sector import Law
from .histories import advance, census, enrollment, histories
from .ordered import Visit, align, counts, fork, path_delay, transfer
from .panel import PENTAGON, STAR, Panel
from .reader import angle_ratio, visibility


PULSES = np.arange(3) * 0.21


def reduced_counts(panel, block, word, x, y):
    homes = panel.layout.homes
    tensor = transfer(homes, word, x, block, panel.law)[y]
    launch = panel.axes(homes.index(x), PULSES)
    receive = panel.axes(homes.index(y), -PULSES)
    return receive.T @ tensor @ launch


@pytest.mark.parametrize("block", ["colour", "weak"])
def test_split_rotation_recovers_a_clock_mismatch(block):
    panel = Panel(PENTAGON, block)
    aligned, matched = path_delay(panel, 1, 1e-6)
    changed, offset = path_delay(panel, 1.19, 1e-6)
    assert aligned.coherence.high == 1 and matched.low == 0
    assert changed.coherence.high < aligned.coherence.low
    expected = 0.19 * 2 * hypot(4 if block == "colour" else 6, 1)
    assert matched.high < offset.low < expected < offset.high
    # Change one exposure without changing the hop probability anywhere.
    alias, _ = path_delay(panel, 1 + pi, 1e-6)
    assert abs(alias.signal.low - aligned.signal.low) < 1e-10
    assert alias.coherence.high < aligned.coherence.low


def test_two_unfitted_clocks_compare_the_same_arms():
    a, b = [path_delay(Panel(PENTAGON, block), 1.19, 1e-6)[1] for block in ("colour", "weak")]
    ratio = angle_ratio(a, b)
    assert 1.4 < ratio.low < np.sqrt(37 / 17) < ratio.high < 1.55


def test_measurement_distinguishes_order_and_link_reuse():
    p = Panel(STAR, "colour")
    word = (Visit(16, 0, 0.53), Visit(0, 3, 0.4))
    launch = counts(p, word, 16, 3, PULSES)
    assert np.max(abs(launch)) > 0.01
    assert np.max(abs(launch - reduced_counts(p, "colour", word, 16, 3))) < 1e-11
    reversed_order = counts(p, word[::-1], 16, 3, PULSES)
    assert np.max(abs(reversed_order)) < 1e-12
    with pytest.raises(ValueError, match="arrival"):
        visibility(counts(p, (), 16, 16, PULSES), reversed_order)
    # A second coherent contact carries old off-diagonal field terms.
    twice = word[:1] * 2
    exact = counts(p, twice, 16, 0, PULSES)
    assert np.max(abs(exact - reduced_counts(p, "colour", twice, 16, 0))) > 0.01
    recorded = counts(p, twice, 16, 0, PULSES, record=True)
    assert np.max(abs(recorded - reduced_counts(p, "colour", twice, 16, 0))) < 1e-11


def test_isolated_waits_restore_visibility_preserving_transport():
    p = Panel(PENTAGON, "weak")
    visits = fork(1.19)
    padded = tuple(align(PENTAGON.homes, visits))
    zero = counts(p, (), 0, 0, PULSES)
    ordinary = visibility(zero, counts(p, visits, 0, 12, PULSES))
    observed = counts(p, padded, 0, 12, PULSES)
    repaired = visibility(zero, observed)
    assert np.max(abs(observed - reduced_counts(p, "weak", padded, 0, 12))) < 1e-11
    assert abs(repaired.signal.low - ordinary.signal.low) < 1e-10
    assert ordinary.coherence.high < 0.9 and repaired.coherence.low > 1 - 1e-8


def test_first_moments_lose_separation_costs():
    # A genuinely negative result for these settings, in the full one-mode basis.
    reports = []
    for law in (Law(), Law(branch="repair", electric=2.3, loop=0.11, imbalance=1.7)):
        p = Panel(PENTAGON, "weak", law)
        data = counts(p, fork(1.19), 0, 12, PULSES)
        assert np.max(abs(data - reduced_counts(p, "weak", fork(1.19), 0, 12))) < 1e-11
        reports.append(data)
    assert np.max(abs(reports[0] - reports[1])) < 1e-11


@pytest.mark.parametrize("level,contacts,reachable,mixed,extra", [
    (1, 105, 723, 89, 203), (2, 411, 2807, 229, 682),
    (3, 1671, 11753, 754, 2784), (4, 6789, 48765, 3616, 11665),
])
def test_route_census(level, contacts, reachable, mixed, extra):
    result = census(level)
    assert result["contacts"] == contacts
    assert result["reachable"] == reachable
    assert result["different_counts"] == mixed
    assert result["added_local_pulses"] == extra
    assert max(result["example"]["visibility"].values()) < 1


def test_all_level_one_multiplicities_and_disjoint_service_permutations():
    n, edges = enrollment(1)
    baseline, _ = advance(n, edges, align=False)
    for x in range(n):
        actual = histories(n, edges, x)
        for y in range(n):
            assert sum(1 << k for k in actual[y]) == baseline[y].get(x, 0)
    # Reorder contacts that touch no common home.
    scheduled = []
    depths = [0] * n
    for a, b in edges:
        depths[a] = depths[b] = max(depths[a], depths[b]) + 1
        scheduled.append((depths[a], a, b))
    shuffled = [(a, b) for _, a, b in sorted(scheduled)]
    assert shuffled != edges
    for align in (False, True):
        assert advance(n, edges, align=align) == advance(n, shuffled, align=align)

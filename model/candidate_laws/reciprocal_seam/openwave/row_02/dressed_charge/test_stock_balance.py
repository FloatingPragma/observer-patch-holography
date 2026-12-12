"""Cross-check stationary insertion costs, occupations and paired readings."""
from fractions import Fraction

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import stock_balance as s


def test_all_words_and_particle_hole_map():
    for gain in (0, 4, 8):
        levels = [s.ground(k, gain) for k in range(13)]
        assert sum(len(v.words) for v in levels) == 4096
        for k, level in enumerate(levels):
            mirror = levels[12-k]
            np.testing.assert_array_equal(level.words, 4095-mirror.words[::-1])
            assert abs(level.value-mirror.value) < 1e-10
            # Reconstruct contact energies from terminal exchange and
            # mismatch probabilities, without the Hamiltonian assembler.
            v = level.amplitudes
            work = 0.
            for x, y in s.ladder.source.CELL_SEAMS:
                a = ((level.words >> x) & 1).astype(bool)
                b = ((level.words >> y) & 1).astype(bool)
                u, w = v[a & ~b], v[~a & b]
                work += gain*(u@u+w@w)+(u-w)@(u-w)/2
            assert abs(work-level.value) < 1e-10
            if gain == 0:
                assert abs(work) < 1e-10
            for port in range(12):
                assert abs(v[((level.words >> port) & 1) == 1]@v[((level.words >> port) & 1) == 1]
                           - k/12) < 1e-9
        assert abs(levels[1].value-5*gain) < 1e-10


def test_distance_quotient():
    # Unordered pairs have three distances. Count transitions using the
    # one-port graph alone, enclosing the lowest root without diagonalizing.
    graph = np.zeros((12, 12), dtype=int)
    for x, y in s.ladder.source.CELL_SEAMS:
        graph[x, y] = graph[y, x] = 1

    def distance(x, y):
        return 0 if graph[x, y] else 1 if graph[x]@graph[y] else 2

    for x, y in s.combinations(range(12), 2):
        moves = [distance(z, b) for a, b in [(x, y), (y, x)]
                 for z in np.flatnonzero(graph[a]) if z != b]
        counts = np.bincount(moves, minlength=3).tolist()
        assert counts == [[4, 4, 0], [4, 4, 2], [0, 10, 0]][distance(x, y)]

    def poly(t):
        return (66-t)*((83-t)*(85-t)-5)-4*(85-t)

    lo, hi = Fraction("65.7643689"), Fraction("65.7643691")
    assert poly(lo) > 0 > poly(hi)
    assert lo < s.ground(2).value < hi


def test_phase_predictions_and_true_vacancies():
    data = s.run(counts=True)
    for key, banks in data["sources"].items():
        for name, gain, m in [("vacant", 8, 0), ("second", 8, 1),
                              ("neutral", 8, 0), ("half", 4, 0)]:
            lo, hi = banks[name]["energy"]
            target = s.ground(m+1, gain).value-s.ground(m, gain).value
            assert lo < target < hi and hi-lo < .028
            for n, row in enumerate(banks[name]["counts"]):
                assert row["field"] == (0 if name == "neutral" else .25)
                expected = target+s.ground(n, gain).value-s.ground(n+1, gain).value
                assert row["energy"][0] < expected < row["energy"][1]
                assert min(row["losses"]) > 0
                t = s.transfer(key, n, m, gain)
                assert t["keep"] > 0 and t["overlap"] > .05
        assert 65.738 < banks["two_here"]["energy"][0] < banks["two_here"]["energy"][1] < 65.791
        assert banks["vacant"]["counts"][0]["energy"][0] < 0
        assert banks["vacant"]["counts"][11]["energy"][0] > 79
    assert len(data["joint"]) == 10
    records = s.ladder.source.leads()
    for pair in data["joint"]:
        a, b = [set(records[key]["offsets"]) for key in pair["sources"]]
        assert a.isdisjoint(b)
        for row in pair["counts"]:
            assert row["energy"][0] < 80 < row["energy"][1]
        assert 79.80 < pair["energy"][0] < 80 < pair["energy"][1] < 80.20


def test_held_reconstruction_and_unseen_slope():
    e = np.array([s.ground(k).value for k in range(13)])
    prices = np.diff(e)
    observed = prices[0]-prices
    for slope in (0, 2, -13.1):
        changed = np.diff(e+slope*np.arange(13))
        np.testing.assert_allclose(observed, changed[0]-changed, atol=1e-12)
        assert abs(changed[0]-40-slope) < 1e-12
        assert abs(changed[0]-changed.mean()-40) < 1e-12
    with pytest.raises(ValueError):
        s.mean([dict(energy=[0., 1.])]*11)
    with pytest.raises(ValueError):
        s.ground(20)

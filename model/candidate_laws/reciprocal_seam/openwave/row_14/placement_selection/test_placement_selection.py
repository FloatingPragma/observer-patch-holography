from fractions import Fraction as F
from itertools import combinations, permutations, product

import numpy as np
import pytest

from model.executable_model.carrier import CELL_SEAMS
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_14.placement_selection import placement_selection as ps


@pytest.fixture(scope="module")
def result():
    return ps.report()


def test_the_receipt_is_reproduced(result):
    assert matches(ps.OUT, result)


def test_the_preregistration_text_is_fixed():
    assert ps.preregistration_sha256() == ps.PREREGISTRATION_SHA256


def test_the_reader_returns_the_filed_class(result):
    filed = result["filed_class"]
    assert (filed["mean"], filed["load_centres"], filed["contact_centres"]) == ("187/2", [0, 5], [6])
    assert [filed["readings"][c]["shell_thirds"] for c in "056"] == [[1, 1, -2, 0], [1, -3, 2, 0], [0, 2, -3, 1]]
    assert [filed["readings"][c]["second_moment_e_range_squared"] for c in "056"] == ["-7/3", "5/3", "-1/3"]


def test_class_means_follow_the_census_identity():
    """2 mean = (2 kappa + 1) B + I - W + P, the identity the row 13 census states."""
    _, edges, _, _, _ = ps.context()
    adjacent = {frozenset(e) for e in CELL_SEAMS}
    occupied = set(ps.OCCUPIED)
    gateways = {end - ps.BASE for seam in edges for end in seam
                if ps.BASE <= end < ps.BASE + 12 and not all(ps.BASE <= x < ps.BASE + 12 for x in seam)}
    assert gateways and not gateways & occupied
    inside = sum(a in occupied and b in occupied for a, b in CELL_SEAMS)
    boundary = sum((a in occupied) != (b in occupied) for a, b in CELL_SEAMS)
    assert (inside, boundary) == (15, 10)
    for kappa in (0, ps.FILED_KAPPA):
        means, _ = ps.evaluated(kappa)
        assert len(means) == 420
        for (weak, pairs), mean in means.items():
            weak_seam = frozenset(weak) in adjacent
            pair_seams = sum(frozenset(pair) in adjacent for pair in pairs)
            assert 2 * mean == (2 * kappa + 1) * boundary + inside - weak_seam + pair_seams


def test_the_minimizing_set_and_its_contact_centres(result):
    """The 13 are the adjacent placements with a matching free of adjacent pairs; their centres lie far from them."""
    adjacent = {frozenset(e) for e in CELL_SEAMS}
    dist = ps.ranges()
    free = [list(weak) for weak in combinations(ps.OCCUPIED, 2) if frozenset(weak) in adjacent
            and any(not any(frozenset(pair) in adjacent for pair in pairs) for pairs in ps.matchings(ps.OCCUPIED, weak))]
    blocked = [list(weak) for weak in combinations(ps.OCCUPIED, 2) if frozenset(weak) in adjacent and list(weak) not in free]
    assert (len(free), blocked) == (13, [[4, 9], [7, 10]])
    assert (dist[0][3], dist[5][6]) == (3, 3) and not {3, 6} & set(ps.OCCUPIED)
    for kappa in ps.KAPPAS:
        found = result["couplings"][str(kappa)]
        assert found["minimizing_set"] == free and found["gap_to_next_level"] == "1/2" and found["verdict"] == "fail"
        if kappa == 0:
            continue
        for placement in found["placements"]:
            weak = placement["lower_weak_ports"]
            if weak not in free:
                continue
            reach = {c: sum(dist[c][w] ** 2 for w in weak) for c in (3, 6)}
            farthest = [c for c in (3, 6) if reach[c] == max(reach.values())]
            assert sorted({c for centres in placement["contact_centres_by_matching"] for c in centres}) == farthest
        rule = found["by_rule_on_the_minimizing_set"]
        assert rule["contact_energy_rule"]["placements_with_negative_moment_and_positive_inner_charge_at_every_centre"] == 13
        for centre in ("load_centre_0", "load_centre_5", "load_rule_averaged_over_tied_centres"):
            assert rule[centre]["moment_sign_counts"] == {"negative": 4, "positive": 9}
    assert result["controls"]["reader_calibration"]["placements_meeting_the_sign_condition_alone_by_coupling"] == {
        "0": 5, "1": 0, "2": 0, "4": 0, "8": 0, "16": 0, "32": 0}


def test_the_planted_term_moves_the_selected_sign_both_ways(result):
    _, rows = ps.evaluated(ps.FILED_KAPPA)
    down, up = ps.planted_control(rows, ps.PLANT), ps.planted_control(rows, -ps.PLANT)
    assert [down, up] == result["controls"]["planted_energy"]
    assert down["averaged_moment_signs_on_the_set"] == ["negative"] and down["follows_the_planted_term"]
    assert up["averaged_moment_signs_on_the_set"] == ["positive"] and up["follows_the_planted_term"]
    assert not {tuple(p) for p in down["minimizing_set"]} & {tuple(p) for p in up["minimizing_set"]}
    # Without the plant the same reader returns both signs on the minimizing set.
    unplanted = result["couplings"][str(ps.FILED_KAPPA)]["by_rule_on_the_minimizing_set"]
    assert set(unplanted["load_rule_averaged_over_tied_centres"]["moment_sign_counts"]) == {"negative", "positive"}
    with pytest.raises(ValueError, match="does not dominate"):
        ps.planted_control(rows, F(1, 2))


def test_colour_relabelling_leaves_every_reading_unchanged(result):
    assert result["controls"]["relabelling"]["relabelled_snapshots_equal_to_the_original"] == 420 * 6
    _, edges, exchange, dist, table = ps.context()
    for weak in (ps.FILED_WEAK, (0, 5), (4, 7)):
        for _, source in table[weak][::7]:
            reference = ps.snapshot(source, edges, exchange, dist, ps.FILED_KAPPA)
            for order in permutations((1, 2, 3)):
                moved = ps.relabel(source, dict(zip((1, 2, 3), order)))
                assert ps.snapshot(moved, edges, exchange, dist, ps.FILED_KAPPA) == reference
    # The control can fail: exchanging a colour label with the lower weak label is detected.
    source = table[ps.FILED_WEAK][0][1]
    with pytest.raises(ValueError, match="different charge"):
        ps.snapshot(ps.relabel(source, {1: 5, 5: 1}), edges, exchange, dist, ps.FILED_KAPPA)


def test_the_sign_on_the_open_interval_is_exact():
    grid = [F(k, 240) for k in range(1, 240)]
    for c0, c1, c2 in product(range(-5, 6), repeat=3):
        points = list(grid)
        if c2 and 0 < F(-c1, 2 * c2) < 1:
            points.append(F(-c1, 2 * c2))
        values = [c0 + c1 * x + c2 * x * x for x in points]
        expected = "positive" if min(values) > 0 else "negative" if max(values) < 0 else "indefinite"
        assert ps.interval_sign(c0, c1, c2) == expected


def test_the_sector_minimum_by_an_independent_construction(result):
    """Zero-colour sector as the kernel of the total-colour Casimir on 3^6 words, without the row 13 states."""
    words = list(product(range(3), repeat=6))
    index = {w: i for i, w in enumerate(words)}

    def swap(a, b):
        matrix = np.zeros((729, 729))
        for w, i in index.items():
            moved = list(w)
            moved[a], moved[b] = moved[b], moved[a]
            matrix[index[tuple(moved)], i] = 1
        return matrix

    swaps = {pair: swap(*pair) for pair in combinations(range(6), 2)}
    values, vectors = np.linalg.eigh(3 * np.eye(729) + sum(swaps.values()))
    kernel = vectors[:, np.abs(values) < 1e-9]
    assert kernel.shape[1] == 5
    reduced = {pair: kernel.T @ matrix @ kernel for pair, matrix in swaps.items()}
    adjacent = {frozenset(e) for e in CELL_SEAMS}
    sector = result["colour_sector_minimum"]
    kappa = sector["coupling"]
    for row in sector["lowest_eigenvalue_by_placement"]:
        weak = row["lower_weak_ports"]
        colour = [p for p in ps.OCCUPIED if p not in weak]
        mixed = sum(frozenset((c, w)) in adjacent for c in colour for w in weak)
        exchange = sum((np.eye(5) - reduced[a, b]) / 2 for a, b in combinations(range(6), 2)
                       if frozenset((colour[a], colour[b])) in adjacent)
        lowest = np.linalg.eigvalsh(exchange)[0] if np.ndim(exchange) else 0.0
        # Ten occupied-vacant seams read kappa + 1/2, a colour-weak seam 1/2, the weak-weak seam 0.
        assert abs(10 * (kappa + 0.5) + mixed / 2 + lowest - row["value"]) < 1e-7
        assert row["value"] <= float(F(row["least_three_pair_mean"])) + 1e-7
    assert sector["minimizing_set"] == [[0, 5]] and sector["gap_to_next_level"] > 0.4

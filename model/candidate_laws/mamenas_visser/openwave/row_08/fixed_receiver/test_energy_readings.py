from collections import Counter
from fractions import Fraction

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser.openwave.row_08.fixed_receiver import energy_readings as energy


@pytest.fixture(scope="module")
def sources():
    return energy.source_instruments()[1]


def test_six_routes_with_an_independent_receiver_reference():
    routes = energy.run()["routes"]
    assert len(routes) == 6
    for route in routes:
        q = Fraction(1, 2 ** (len(route["path"]) - 1))
        for ground in (0, 1):
            settings = route["settings"]
            native = settings[f"{ground}/retained"]
            assert native == settings[f"{ground}/turn_disabled"]
            for case in energy.CONTROLS:
                report = settings[f"{ground}/{case}"]
                p = 0 if case == "path_bypass" else q
                assert report["all_starts"] == "1"
                for label in ("opposite", "uncharged"):
                    assert report[label + "_starts"] == "1/72"
                    assert Fraction(report[label + "_hot_receiver"]) == p / 108
                    assert Fraction(report[label + "_neutral_hot_receiver"]) == p / 216
                    assert Fraction(report[label + "_cold_arm_hot_partner_arrival"]) == (
                        0 if case == "collision_bypass" else p / 1296
                    )
                assert report["cold_pair_removed_all_rungs_unchanged"] == (
                    "0" if case == "collision_bypass" else "1/2592"
                )


def test_identical_stocks_and_hardware_two_independent_host_records(sources):
    path, positions = energy.route_setup(0, 0)
    src = ((1, 0), (0, 2))
    for case in ("retained", "collision_bypass"):
        paired = [energy.route_law(sources[case], 0, path, positions, 0, host, src)
                  for host in energy.GROUND_HOSTS]
        assert [x["population"] for x in paired] == ["opposite", "uncharged"]
        assert paired[0]["outcomes"] == paired[1]["outcomes"]
        all_arrivals = [r for r in paired[0]["outcomes"] if r["receiver"] == (0, 2)]
        if case == "retained":
            assert {r["sign"] for r in all_arrivals} == {0, 1}
            for r in all_arrivals:
                assert r["source_debit"] == r["receiver_gain"] == (0, 2, 0)
                assert r["corridor_gain"] == (0, 0, 0)
        else:
            assert not all_arrivals
            assert all(r["sign"] is None for r in paired[0]["outcomes"])


def test_distinguishable_stock_resolves_location_without_hidden_path(sources):
    path, positions = energy.route_setup(0, 0)
    host = energy.GROUND_HOSTS[0]
    same = energy.route_law(sources["collision_bypass"], 0, path, positions, 0, host, host)
    assert len(same["outcomes"]) == 1
    assert same["outcomes"][0]["distinct_payload_port"] is None
    src = ((1, 2), (0, 0))
    offered = energy.route_law(sources["collision_bypass"], 0, path, positions, 0, host, src)
    observed = {r["distinct_payload_port"]: r for r in offered["outcomes"]}
    assert set(observed) == set(path)
    for i, port in enumerate(path):
        record = observed[port]
        assert record["source_debit"] == ((0, 0, 0) if i == 0 else (1, 0, 2))
        assert record["receiver_gain"] == ((1, 0, 2) if i == len(path)-1 else (0, 0, 0))
        assert record["corridor_gain"] == ((1, 0, 2) if 0 < i < len(path)-1 else (0, 0, 0))


def test_joint_record_against_direct_instruments(sources):
    # Evaluate the input and both sharp source outputs in the native 36D space.
    # The route contains copies of one ground and at most one different stock.
    # Propagate its two sign projectors on the complete five-register bit basis
    # without using the fair-exchange formula or the inventory balance.
    path, positions = energy.route_setup(0, 0)
    cold = (0, 0)
    modes = np.column_stack(energy.measure.references()[0])
    pair = np.kron(modes, modes)
    src = ((1, 0), (0, 2))
    incoming = pair[:, energy.measure.PAIR.index(src)]
    shape = (2,) * len(path)
    ray = np.zeros(shape)
    ray[(1,) + (0,) * (len(path) - 1)] = 1
    rays = ray[..., None]
    for j in range(len(path) - 1):
        swapped = rays.swapaxes(j, j + 1)
        rays = np.concatenate(((rays + swapped) / 2, (rays - swapped) / 2), axis=-1)
    route_prob = np.sum(abs(rays)**2, axis=-1)
    expected = Counter()
    for sign, operators in enumerate(energy.measure.branches((0, 1))):
        weights = sum(abs(pair.conj().T @ (op @ incoming))**2 for op in operators)
        off_support = 0.
        for post, p in zip(energy.measure.PAIR, weights, strict=True):
            if post not in (src, src[::-1]):
                off_support += p
                continue
            for bits in zip(*np.nonzero(route_prob), strict=True):
                stocks = tuple(post[0] if bit else cold for bit in bits)
                expected[sign, post, (stocks[0], post[1]), stocks[1:]] += p * route_prob[bits]
        assert off_support < 2e-15
    records = energy.route_law(sources["retained"], 0, path, positions, 0, energy.GROUND_HOSTS[0], src)
    actual = Counter()
    for row in records["outcomes"]:
        post = row["post"]
        corridor = tuple(post[0] if p == row["distinct_payload_port"] else cold for p in path[1:-1])
        key = row["sign"], post, row["source_final"], corridor + (row["receiver"],)
        actual[key] += 1296 * row["original_start_units"] / records["original_start_denominator"]
    assert set(actual) == set(expected)
    np.testing.assert_allclose([actual[k] for k in expected], list(expected.values()), rtol=0, atol=2e-15)


def test_corrupt_energy_branch_and_bad_route_rejected(sources):
    bad = [(((0, 0), (1, 0)), 1, ((0, 1), (1, 0)), 1)]
    with pytest.raises(ArithmeticError, match="collision changed"):
        energy.route_law(bad, 0, (0, 2), {0: 1}, 0)
    for positions in ({-3: 1}, {0: -1, 2: 2}, {}):
        with pytest.raises(ValueError, match="path multiplicities"):
            energy.route_law(sources["retained"], 0, (0, 2), positions, 0)


def test_complete_enrollment_and_valid_source_signs_required(sources):
    native = list(sources["retained"])
    index = next(i for i, row in enumerate(native) if row[3] == 4)
    src, sign, out, weight = native[index]
    duplicate = next(row for row in native if row[3] == 4 and row[0] != src)
    for replacement, error, message in (
        (duplicate, ValueError, "Duplicate"),
        ((src, "oops", out, weight), ValueError, "source sign"),
        ((src, 1 - sign, out, weight), ValueError, "booked instrument"),
        ((src, sign, out + ((0, 0),), weight), ValueError, "output word"),
        ((src, None, out, weight), ArithmeticError, "enrollment bank"),
    ):
        mutated = native.copy()
        mutated[index] = replacement
        with pytest.raises(error, match=message):
            energy.route_law(mutated, 0, (0, 2), {0: 1}, 0)
    with pytest.raises(ArithmeticError, match="enrollment bank"):
        energy.route_law(native[:index] + native[index+1:], 0, (0, 2), {0: 1}, 0)


def test_clock_requires_the_local_seam_at_each_end():
    board = energy.measure.federation(0)
    path = energy.measure.fixed_path(0, 0)
    remote = 12 * (path[-1] // 12)
    for missing in ((0, 1), (remote, remote + 1)):
        altered = type(board)(board.name, board.n, [edge for edge in board.seams if edge != missing])
        with pytest.raises(ValueError, match="clock seam"):
            energy.receiver_clock(path, altered)

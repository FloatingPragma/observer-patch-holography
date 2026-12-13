"""Independent inventory, control and two-outcome checks for closed components."""

import json
from fractions import Fraction as F
from itertools import product

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_01.home_balance import audit as a

RUNS = json.loads((a.HERE / "records.json").read_text())["runs"]


def test_inventory_elimination_including_signed_lifts():
    for t, s, n, centre in product(
        (*a.SPLITS, F(4, 3), F(-1, 3)), range(10), range(4), (False, True)
    ):
        candidates = set()
        for c in range(s + 1):
            for u in range(s - c + 1):
                v = s - c - u
                if centre and (2 * c - 3 * (u + v)) % 6:
                    continue
                if c == 3 * (n + t * u + (1 - t) * v):
                    candidates.add((c, u, v))
        result = a.feasible(s, n, t, centre)
        assert result in candidates if candidates else result is None
    # A positive weak response larger than a colour invalidates the capacity bound.
    assert a.feasible(1, 1, F(-1)) == (0, 1, 0)


def test_all_components_and_fixed_labels():
    total, live, centre, roots = [], [], [], []
    for name, run in RUNS.items():
        assert run["manifest_sha256"] == a.MANIFESTS[name]
        for part in run["components"]:
            _, s, n = part["vacant_single_double"]
            total.append(set(part["feasible"]))
            if part["seams"]:
                live.append(total[-1])
                centre.append(
                    {k for k, w in part["feasible"].items() if w["centre_zero_C_U_L"]}
                )
            for t, witness in part["feasible"].items():
                for key in ("C_U_L", "centre_zero_C_U_L"):
                    if witness[key] is None:
                        continue
                    c, u, v = witness[key]
                    assert min(c, u, v) >= 0 and c + u + v == s
                    assert c == 3 * (n + F(t) * u + (1 - F(t)) * v)
                    if key.startswith("centre"):
                        assert not (c % 3 or (u + v) % 2)
            sharp = part["shot0"]
            root = sharp["zero_at_t"]
            if root != "none":
                c, u, v = sharp["C_U_L"]
                assert c == 3 * (n + F(root) * u + (1 - F(root)) * v)
                roots.append(root)
    assert len(total) == 14 and len(live) == 5
    assert sum("0" in x for x in total) == 12
    assert set.intersection(*live) == {"0", "1", "1/3", "2/3"}
    assert set.intersection(*centre) == {"0", "1"}
    assert len(set(roots)) == len(roots) == 6 and "0" not in roots


def test_global_centre_does_not_suffice():
    # A third in the first weak slot. Keep both groups electrically neutral.
    for c, u, v, n, s in ((188, 22, 11, 48, 221), (1, 1, 0, 0, 2)):
        assert c - u - 2 * v == 3 * n and c + u + v == s
        assert (2 * c - 3 * (u + v)) % 6
    assert (2 * 189 - 3 * 34) % 6 == 0


def test_turn_and_all_pairs():
    path = RUNS["level2"]["path"]
    assert a.small_pair(RUNS["level2"]["seed"]) == {k: path[k] for k in a.small_pair(0)}
    assert path["pointer"] == a.compare_turns()
    for i, j in product(range(5), repeat=2):
        for k, record in path["pointer"]["by_repetitions"].items():
            even = (i < 3) == (j < 3)
            assert record["plus"][i][j] == (even or k != "1")
            assert record["minus"][i][j] == (not even and k == "1")
    assert path["balanced_pairs_of_25"] == {
        "0": {"UU": 1},
        "1": {"LL": 1},
        "1/3": {"CU": 3, "UC": 3},
        "2/3": {"CL": 3, "LC": 3},
        "1/2": {},
        "1/4": {},
        "-1": {},
    }


def test_open_boundary_and_hidden_source():
    stock = [(1,), (0,), (1,)]
    group = [0, 1, 2]
    graph = [[1], [0, 2], [1]]
    a.check_witness(graph, [], group, stock, (0, 2, 0), F(0))
    with pytest.raises(ValueError, match="Boundary"):
        a.check_witness(graph, [], group[:2], stock, (0, 1, 0), F(0))
    for t in a.SPLITS:
        q = a.charges(t)[1:6]
        assert sum(q) == 0 and sum(x * x for x in q) > 0
        assert all(x + (-x) == 0 for x in q)
        if t:
            with pytest.raises(ValueError, match="Outside"):
                a.check_witness(graph, [], group, stock, (0, 2, 0), t)


def test_full_flagged_bookings_with_link_tags():
    # Implement the two paths separately, including every forward and reverse
    # signed shift. No observation of the intermediate holdings.
    table = RUNS["level2"]["path"]["pointer"]["by_repetitions"]["1"]["plus"]
    for t, i, j in product(a.SPLITS, range(1, 6), range(1, 6)):
        q = a.charges(t)
        stocks = [i, j, 0]
        initial = [F(2, 7), F(-5, 7)]
        links = initial.copy()
        phase = 1
        for leaf in (0, 1):
            for step in (0, 1):
                links[leaf] += q[stocks[2]] - q[stocks[leaf]]
                stocks[leaf], stocks[2] = stocks[2], stocks[leaf]
                if step == 0:
                    phase *= -1 if stocks[2] in (4, 5) else 1
                    assert links[leaf] != initial[leaf] or q[stocks[2]] == 0
        assert stocks == [i, j, 0] and links == initial
        assert table[i - 1][j - 1] == ((1 + phase) / 2) ** 2
        # The stock visit and the idle arm have orthogonal intermediate
        # load readings. Keeping an outside copy destroys the cross term.
        assert 1 / 4 + (phase / 2) ** 2 == 1 / 2


def test_counterexamples_on_the_same_home_counts():
    # Centre-neutral groups, globally balanced, yet neither balances on its own.
    for c, u, v, n, target in ((0, 2, 0, 0, F(-3, 2)), (195, 6, 20, 48, F(3, 2))):
        assert (2 * c - 3 * (u + v)) % 6 == 0
        assert c - F(3, 4) * u - F(9, 4) * v - 3 * n == target
    # A shared block with independently uniform choices within that block.
    q = a.charges(F(1, 4))[1:6]
    mu = {
        (i, j): F(1, 15) if i < 3 else F(1, 10)
        for i, j in product(range(5), repeat=2)
        if (i < 3) == (j < 3)
    }
    for i in range(5):
        assert sum(p for (left, _), p in mu.items() if left == i) == F(1, 5)
    assert sum((q[i] + q[j]) * p for (i, j), p in mu.items()) == 0
    assert all(q[i] + q[j] != 0 for i, j in mu)

"""Checks of the declared local update, the two-way reports and the archive binding."""

from copy import deepcopy
import json
from itertools import product
from math import pi

import numpy as np
import pytest
from scipy.linalg import expm

from . import runner
from .dynamics import Sector
from ..reciprocal_seam.electric import CHARGE_THIRDS as Q, repair_terms


def test_archive_and_replay():
    records = json.loads(runner.FILE.read_bytes())
    runner.check(runner.run(), records)
    assert records["source"]["contacts"] == [
        {"edge": [16, 12], "priority": 6},
        {"edge": [0, 16], "priority": 25},
    ]
    for path, key, change in (
        (["source"], "seed", 1),
        (["birth", "banks", 2], "lower_at_0", 0.5),
        (["path", "outcomes", 0, 0, "seams", 0], 1, 9),
        (["switching", 1], "change", 0.0),
    ):
        bad = deepcopy(records)
        here = bad
        for field in path:
            here = here[field]
        here[key] = change
        with pytest.raises(ValueError):
            runner.check(bad, records)


def test_settled_pairs_keep_primary_but_change_release():
    for a, b, E in product(range(6), range(6), (-2, 0, 1)):
        (old,) = repair_terms(a, b, E)
        assert (old.left, old.right, old.flux) == (a, b, E)
        s = Sector(((0, 16),), {0: a, 16: b}, (E,))
        assert s.fluxes[-1] == (E + Q[b] - Q[a],)
        if a == b:
            assert len(s.words) == 1
        else:
            assert s.words[1] == (b, a)
            assert s.distribution(1)[(b, a)] > 0
            if (E + Q[b] - Q[a]) ** 2 == E**2:
                assert s.distribution(2)[(b, a)] == pytest.approx(1)
        assert s.work(s.evolve(2), (0,))["total"] == pytest.approx(
            s.work(s.launch(), (0,))["total"]
        )


def test_reciprocal_reports_and_outward_sums():
    data = runner.run()
    for key, expected in (
        ("birth", {0: -3, 16: 0, 12: 0}),
        ("path", {0: -1, 16: 0, 12: 0}),
    ):
        d = data[key]
        for joint in d["outcomes"]:
            flux = {(r["owner"], peer): v for r in joint for peer, v in r["seams"]}
            assert len(flux) == 4
            assert all(v == -flux[j, i] for (i, j), v in flux.items())
            for r in joint:
                i = r["owner"]
                assert (
                    r["charge"]
                    == Q[r["stock"]]
                    == sum(v for _, v in r["seams"]) + expected[i]
                )
        for trial in d["banks"]:
            assert len(trial["probabilities"]) == len(d["outcomes"])
            assert sum(trial["probabilities"]) == pytest.approx(1)


def test_birth_keeps_both_collars_and_resolves_location_copy():
    d = runner.run()["birth"]["banks"]
    assert d[1]["lower_at_0"] == 0
    assert 0.2366 < d[2]["lower_at_0"] < 0.2367
    assert d[4]["marked_lower_at_0"] - d[4]["lower_at_0"] > 0.118
    assert all(sum(z["marked"]) == pytest.approx(1) for z in d)


def test_local_price_and_nonzero_switching_cost():
    d = runner.run()
    a, b = d["biased"]["readings"][:2]
    assert 0.2221 < b["field"] - a["field"] < 0.2222
    assert b["field"] - a["field"] == pytest.approx(a["exchange"] - b["exchange"])
    for bank in d["path"]["banks"]:
        assert bank["start"]["total"] == pytest.approx(bank["end"]["total"])
    plain, tagged, reverse, charged = d["switching"]
    assert plain["change"] == pytest.approx(0)
    assert tagged["change"] == pytest.approx(3 * pi / 4)
    assert reverse["change"] == pytest.approx(-3 * pi / 8)
    # Two independent changes in the exchange costs forbid any nonzero
    # constant weights on the two contacts, even allowing unequal weights.
    diffs = []
    for trial in (tagged, reverse):
        start, end, later = trial["readings"]
        assert start["field"] == pytest.approx(end["field"])
        diffs.append(np.subtract(start["swap_means"], end["swap_means"]))
        for row in (end, later):
            assert row["corrected"] == pytest.approx(start["corrected"])
    np.testing.assert_allclose(diffs, [[0.5, 0], [-0.75, 0.5]], atol=1e-13)
    start, end, later = charged["readings"]
    assert end["corrected"] == pytest.approx(start["corrected"])
    assert -0.270 < later["corrected"] - start["corrected"] < -0.269


def test_ordered_sign_as_an_interference_measurement():
    # A third colour keeps all six permutations. Check every input by
    # conjugating the observable, including coherences between placements.
    s = Sector(((16, 12), (0, 16)), {0: 2, 16: 3, 12: 1}, (-1, -2))
    eye = np.eye(6)
    a, b = (eye[perm] for perm in s.swaps)
    u = np.column_stack([s.evolve(2, ket) for ket in eye])
    # Two outcomes of the ordered comparison. The minus phase gives +1.
    plus = (eye - 1j * b @ a) / 2
    minus = (eye + 1j * b @ a) / 2
    positive, negative = (k.conj().T @ k for k in (plus, minus))
    np.testing.assert_allclose(positive + negative, eye, atol=1e-14)
    cost = 2 * eye - a - b + positive - negative
    np.testing.assert_allclose(u.conj().T @ cost @ u, cost, atol=1e-13)


def test_disjoint_orders_and_half_exchange_phase():
    s = Sector(((0, 1), (2, 3), (1, 2)), {0: 2, 1: 1, 2: 4, 3: 5}, (0, 2, 1))
    assert s.layers == ((0, 1), (2,))
    # Inactive field diagonals must enter just once. Compare with individual gates.
    v = s.launch()
    field = np.array(s.fluxes, dtype=float) ** 2 / 108
    for i in (0, 1):
        perm = np.eye(len(v))[s.swaps[i]]
        v = expm(-1j * (np.diag(field[:, i]) + pi / 4 * (np.eye(len(v)) - perm))) @ v
    v *= np.exp(-1j * field[:, 2])
    np.testing.assert_allclose(s.evolve(1), v, rtol=0, atol=1e-12)
    a = Sector(((0, 1),), {0: 1, 1: 2}, (0,))
    np.testing.assert_allclose(
        a.evolve(1), [(1 - 1j) / 2, (1 + 1j) / 2], rtol=0, atol=1e-12
    )


@pytest.mark.parametrize(
    "edges,labels,flux",
    [
        ((), {0: 0}, ()),
        (((0, 1), (1, 0)), {0: 0, 1: 1}, (0, 0)),
        (((0, 1), (1, 2), (2, 0)), {0: 0, 1: 1, 2: 2}, (0, 0, 0)),
        (((0, 1), (2, 3)), {0: 0, 1: 1, 2: 2, 3: 2}, (0, 0)),
        (((0, 1),), {0: 0, 1: 6}, (0,)),
        (((0, 1),), {0: 0, 1: 2}, ()),
    ],
)
def test_reject_outside_domain(edges, labels, flux):
    with pytest.raises(ValueError):
        Sector(edges, labels, flux)


def test_primary_consensus_is_unchanged_by_later_release():
    from ..reciprocal_seam.engine import native_inputs, reference, simulate
    from .source import RUNS, SEED

    rows = json.loads((RUNS / "manifest.json").read_bytes())["runs"]
    archive = next(r["archive"] for r in rows if r["seed"] == SEED and r["level"] == 1)
    with np.load(RUNS / archive, allow_pickle=False) as data:
        ports, loads = native_inputs(
            data["neighbors"], data["reverse"], data["primary_rows"]
        )
    assert [loads[i] for i in (12, 16, 0)] == [2, 1, 0]
    before = simulate(ports, loads, schedule="ascending", observer=0)
    # The fresh preparation has separate records. Even its moving lower
    # cannot rewrite the archived observer's earlier preparation history.
    trial = loads.copy()
    trial[16] = 0
    trial_before = simulate(ports, trial, schedule="distance", observer=0)
    assert runner.run()["birth"]["banks"][2]["lower_at_0"] > 0
    for source, expected in ((loads, before), (trial, trial_before)):
        after = simulate(ports, source, schedule="descending", observer=0)
        assert after["journal_sha256"] == expected["journal_sha256"]
        assert after["observer_journal"] == expected["observer_journal"]
        assert after["terminal_seals"] == 80
    assert trial_before["journal_sha256"] != before["journal_sha256"]
    # A reader of the latest available records can see different histories.
    sizes = []
    for order in ("ascending", "descending"):
        histories, _, _ = reference.run(ports, loads, order, use_latest=True)
        sizes.append(histories[0][1].known.bit_count())
    assert sizes == [4, 80]

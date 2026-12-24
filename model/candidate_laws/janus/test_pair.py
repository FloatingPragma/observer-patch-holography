"""Native replays and observer checks for the two Janus contours."""

from collections import Counter
from itertools import product
import json

import pytest

from . import law, network
from .fields import pair
from .fields.cores import possible_counts


def cores(row):
    return [possible_counts([row[i] for i in loop]) for loop in pair.LOOPS]


def test_observed_cores_on_every_pentagon_triangulation():
    saved = json.loads((law.RECORDS / "pair.json").read_text())
    for key, loss in (("original", 8), ("opposite_pole_author_2_slot_3", 7)):
        record = saved[key]
        for t in (6, 7, 8):
            row = {
                int(h): pair.commands(
                    page for i in log[t - 6] for page in record["seals"][i][0]
                )
                for h, log in record["patch_collections"].items()
            }
            expected = [{(1, 0)}, {(0, 1)}] if t < loss else [{(0, 0)}, {(0, 0)}]
            assert cores(row) == expected


def test_replay_and_pole_control():
    saved = json.loads((law.RECORDS / "pair.json").read_text())
    result = pair.certificate(order=2)
    assert json.loads(json.dumps(result)) == saved
    a = result["original"]
    b = result["opposite_pole_author_2_slot_3"]
    assert a["measured"] == {6: [1, -1], 7: [1, -1], 8: [0, 0]}
    assert b["measured"] == {6: [1, -1], 7: [0, 0], 8: [0, 0]}
    assert len(a["certified_contacts_v6_v7"]) == 9
    assert [0, 2] not in b["certified_contacts_v6_v7"]
    assert a["patch_collections"] == b["patch_collections"]
    changes = []
    for h, ((own, _), (other, _)) in enumerate(
        zip(a["seals"], b["seals"], strict=True)
    ):
        for slot, (p, q) in enumerate(zip(own, other, strict=True), 1):
            if p != q:
                assert q == (-p.x, p.q, -p.y, p.w)
                changes.append((h, slot))
    assert changes == [(2, 3)]


def test_all_legal_last_inputs_on_the_native_law():
    start = list(law.opening(20, pair.SEED))
    _, logs, _, _ = law.run(0, tuple(start))
    early = {h: logs[h][2] for h in pair.PATCH}
    prediction = pair.forecast(early)
    assert prediction["known_pages"] == 59
    assert prediction["predicted_v7"] == (1, -1)
    p, offers = start[19]
    observed = Counter()
    for q, u in product(network.ports, repeat=2):
        start[19] = p, (*offers[:2], (q, u))
        _, books, _, clocks = law.run(0, tuple(start), order=2)
        assert all(books[h][:3] == logs[h][:3] for h in pair.PATCH)
        final = books[19][-1]
        observed[final[19][0][2]] += 1
        row = {}
        for h in pair.PATCH:
            assert clocks[h][6] == 7
            row[h] = pair.commands(
                page for own, _ in books[h][3].values() for page in own
            )
        assert tuple(pair.indices(row)) == prediction["predicted_v7"]
        if observed[final[19][0][2]] == 1:
            assert cores(row) == [{(1, 0)}, {(0, 1)}]
    assert len(observed) == 44
    assert sorted(observed.items()) == prediction["possible_pages"]


def test_unresolved_origin_is_not_zero_winding():
    empty = pair.commands([])
    with pytest.raises(ValueError, match="Unresolved arc"):
        pair.crossing(empty, empty)


def test_projected_port_ideal():
    """Check the three independent odd brackets used in the gauge identification."""
    import numpy as np

    from ..fold import instrument

    identity = np.eye(12, dtype=np.int64)
    opposite = identity[list(pair.OPP)]
    even = identity + opposite
    odd = identity - opposite
    adjacency = np.array(
        [[int(i != j and j in row) for j in range(12)] for i, row in enumerate(pair.NEAR)]
    )
    assert np.array_equal(adjacency @ adjacency @ odd, 5 * odd)
    assert np.trace(adjacency @ odd) == 0
    axes = [0, 1, 7]
    for k, (i, j) in enumerate(((1, 7), (7, 0), (0, 1))):
        # Fold's bracket coefficients c = a + phi b, where phi^2 = 1 + phi.
        a, b = (
            np.einsum("i,ijk,k->j", even[i], m[:, :12, :12], even[j])
            for m in (instrument.A0, instrument.A1)
        )
        assert not (even @ a).any() and not (even @ b).any()
        assert np.array_equal(a[axes], np.eye(3, dtype=int)[k])
        assert not b[axes].any()
        assert np.array_equal(adjacency @ a, a - 2 * b)
        assert np.array_equal(adjacency @ b, -2 * a - b)

"""Check the route, measurement split, linear fits and receipt on portable data."""

import json
from itertools import combinations

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from . import bit, mobile, order, packet, read


def same(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k, v in a.items():
            same(v, b[k])
    elif isinstance(a, (tuple, list)):
        assert len(a) == len(b)
        for x, y in zip(a, b, strict=True):
            same(x, y)
    elif isinstance(a, (float, np.floating)):
        assert a == pytest.approx(b, abs=1e-8, rel=1e-9)
    else:
        assert a == b


@pytest.mark.parametrize(
    ("src", "name"),
    [(read, "result"), (mobile, "mobile"), (order, "order"), (bit, "bit")],
)
def test_portable(src, name):
    same(src.report(), json.loads((packet.HERE / (name + ".json")).read_bytes()))


def test_custody(tmp_path):
    (tmp_path / "receipt.json").write_bytes((packet.VIEW / "receipt.json").read_bytes())
    (tmp_path / "openings.npz").write_bytes(b"wrong")
    with pytest.raises(ValueError, match="custody"):
        packet.delivery(tmp_path)


def test_cover():
    for sets in (
        [],
        [(1, 2, 3)],
        [(1, 2, 3), (1, 4, 5)],
        [(0, 1, 2), (3, 4, 5), (1, 2, 4)],
    ):
        assert order.covers(6, list(map(frozenset, sets))) == {
            x
            for x in combinations(range(6), 2)
            if all(set(x).intersection(s) for s in sets)
        }


def test_routes():
    # Check actual adjacent steps. Membership at successive closes alone
    # would allow a true end to be reached only from an incorrect start.
    local, words, peers, _ = packet.old.load()
    for t in range(packet.FIRST, packet.LAST - 1):
        before, after = words[t - 1 : t + 1, :, -1] // 3 % 3
        for q in (1, -1):
            (a,) = np.flatnonzero(before == 1 + q)
            (b,) = np.flatnonzero(after == 1 + q)
            for w in (None, local["word"][t]):
                assert b in order.routes(peers[t], w, q)(int(a))


def test_swap_and_reach():
    records = json.loads((packet.HERE / "bit.json").read_bytes())
    for mode, count in [("inversion", 879), ("allow_tie", 916), ("no_tie", 980)]:
        assert records[mode]["order"]["signed"] == 0
        assert records[mode]["bit"]["signed"] == count
        assert records[mode]["at_631"] == [[554, 794], [794, 554]]


def test_oracle_and_mirrored_gain():
    # Instrument controls only. A centered gradient has unit response.
    edge = np.array([[0, 1, 2, 0], [1, 2, 3, 3]])
    lap, g = read.network(edge, 4)
    actual = np.array([[0, 1], [1, 2], [2, 0], [0, 2]])
    q = read.dipoles(actual, len(g))
    a, b = edge
    phi = q @ g
    div = packet.divergence(phi[:, a] - phi[:, b], edge)
    np.testing.assert_allclose(div, q, atol=1e-12)
    trial = read.timing(div + np.array([1, -2, 6, -5]), g, actual, csr_matrix(lap))
    assert trial["double"]["gain"] == pytest.approx(1)
    assert trial["vacancy"]["gain"] == pytest.approx(1)
    assert read.timing(-div, g, actual, csr_matrix(lap))["both"][
        "gain"
    ] == pytest.approx(-1)
    # PLAN.md shifts only the double. Keep the vacancy fixed and recompute
    # each rival's edge response from both source addresses.
    for i, (adv, se) in enumerate(trial["all_costs_and_se"], 1):
        rival = actual.copy()
        rival[:, 0] = np.roll(actual[:, 0], i)
        diff = phi - (g[rival[:, 0]] - g[rival[:, 1]])
        d2 = np.sum((diff[:, a] - diff[:, b]) ** 2)
        assert se**2 == pytest.approx(d2 / 3)
        assert adv == pytest.approx(d2 / 6)


def test_actual_shift_scores_from_individual_edge_residuals():
    info, _ = packet.archive.inputs(packet.KEY)
    a, b = edge = packet.edges(info)
    _, g = read.network(edge, len(info["neighbors"]))
    pos, neg = read.reveal().T
    observed = read.center(packet.meters() @ g)
    scores = json.loads((packet.HERE / "result.json").read_bytes())["timing"]

    def response(p):
        phi = read.center(g[p] - g[neg])
        return phi[:, a] - phi[:, b]

    aligned = response(pos)
    readings = observed[:, a] - observed[:, b]
    loss = np.sum((readings - aligned) ** 2)
    for k in (1, 49, 209, 417):
        other = response(np.roll(pos, k))
        adv, se = scores["all_costs_and_se"][k - 1]
        assert (np.sum((readings - other) ** 2) - loss) / 6 == pytest.approx(adv)
        assert np.sum((aligned - other) ** 2) / 3 == pytest.approx(se**2)


def test_mobile_is_forward_only():
    info, _ = packet.archive.inputs(packet.KEY)
    q0 = np.asarray(info["initial_loads"], dtype=int) - 1
    lap, g = read.network(packet.edges(info), len(q0))
    y = packet.delivery()[:20:2]
    v = mobile.forecasts(y, q0, g, lap)
    w = mobile.forecasts(y[:6], q0, g, lap)
    for value in v.values():
        np.testing.assert_allclose(value.sum(1), 1, atol=1e-12)
    np.testing.assert_allclose(v["forward"][:6], w["forward"], atol=1e-12)
    assert not np.allclose(v["smooth"][:6], w["smooth"])

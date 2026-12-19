"""Audit the stopping certificates, clock selection and finite sign comparison."""

from itertools import product
import json

import numpy as np
import pytest

from . import consent_clock as cc, consent_paths as paths, joint_consent as jc
from .remote_trips import HERE, KEYS, Visits


def deficiency(reach, row):
    """Grow alternating paths until a deficient set or a full matching appears."""
    left, right = ({i for i, x in enumerate(row) if x == k} for k in (0, 2))
    if len(left) > len(right):
        left, right = right, left
    match = {}
    for start in left:
        seen, touched = set(), set()

        def extend(i):
            seen.add(i)
            for j in right-touched:
                if not reach[i] & reach[j]:
                    continue
                touched.add(j)
                if j not in match or extend(match[j]):
                    match[j] = i
                    return True
            return False

        if not extend(start):
            possible = {j for j in right if any(reach[i] & reach[j] for i in seen)}
            assert possible == touched and len(possible) < len(seen)
            return True
    return False


def forward(book, lag):
    sites = [{i} for i in range(book.n)]
    for a, b in reversed(book.pair*lag):
        sites[a] = sites[b] = sites[a] | sites[b]
    return sites


@pytest.mark.parametrize("key", KEYS)
def test_deadlines_under_another_order(key):
    info, *_ = cc.packet(key)
    book = Visits(key, reverse=True)
    spec = json.loads((HERE/"consent_paths.json").read_bytes())[key]
    stock = np.asarray([info["initial_loads"], *book.ends[:-1]])
    actual = paths.exact(book, key, info["initial_loads"])
    reach = {k: forward(book, k) for k in range(max(v[0] for v in spec["changes"]))}
    for i, (lag, _) in enumerate(spec["changes"]):
        assert actual[i] == i+lag
        assert deficiency(reach[lag-1], stock[i]) == (str(i) not in spec["cuts"])
    # Empty masks and withholding a necessary changed winner cannot certify a stop.
    at = int(next(iter(spec["cuts"])))
    with pytest.raises(ValueError, match="survivor"):
        paths.check_cut(book, stock, at, actual[at]-at-1, ("0", "0"))
    with pytest.raises(ValueError, match="stopping"):
        paths.check_path(book, stock, 0, actual[0], [])


def test_all_legal_small_releases():
    # A small adversarial network includes forced repairs and both winners.
    from types import SimpleNamespace
    pairs = [(0, 1), (2, 3), (0, 3), (1, 2)]
    for row in product(range(3), repeat=4):
        if not {0, 2} <= set(row):
            continue
        states = {row}
        for lag in (1, 2):
            for a, b in pairs:
                nxt = set()
                for state, choice in product(states, (0, 1)):
                    x = list(state)
                    s = x[a]+x[b]
                    x[a] = (s+choice)//2
                    x[b] = s-x[a]
                    nxt.add(tuple(x))
                states = nxt
            if any(not {0, 2} <= set(x) for x in states):
                assert not deficiency(forward(SimpleNamespace(n=4, pair=pairs), lag), row)
                break
        else:
            pytest.fail("no completion")


def test_score_bound():
    # Check every permitted sign probability on an arc against the two possible bets.
    dtype = cc.clock_fit.FIELDS+[("plus", bool)]
    rows = np.zeros(37, dtype=dtype)
    rows["age"] = np.arange(1, 38)
    rows["offset"] = .49
    rows["cross"] = .48*np.exp(1j*np.linspace(-np.pi, np.pi, len(rows)))
    grid = np.linspace(-cc.mh.TIGHT, cc.mh.TIGHT, 513)
    for mirror in (True, False):
        lower, upper = cc.limits(rows, cc.mh.TIGHT, mirror)
        phases = grid if mirror else grid[grid >= 0]
        values = cc.clock_fit.plus(rows, phases[:, None])
        assert (lower <= values).all() and (values <= upper).all()
        a = np.exp(cc.log_factors(rows, .52, mirror=mirror))
        rows["plus"] = True
        b = np.exp(cc.log_factors(rows, .52, mirror=mirror))
        rows["plus"] = False
        assert np.all((1-values)*a+values*b <= 1+1.e-12)
    assert cc.bound(np.array([5., -2., 4.]))["minimum_exceptions"] == 1


def test_reproduction():
    expected = json.loads((HERE/"consent_clock.json").read_bytes())
    result = cc.run()
    assert result["manifest_sha256"] == expected["manifest_sha256"]
    for key in KEYS:
        for name in ("deadline", "witnesses_sha256", "signs", "longer", "initial"):
            assert result["runs"][key][name] == expected["runs"][key][name]
    for name in ("opening_declared", "opening_zero", "full_circle"):
        assert result[name] == pytest.approx(expected[name], abs=1.e-5)
    for name, group in result["comparisons"].items():
        for label, panel in group.items():
            same_panel(panel, expected["comparisons"][name][label])
    same_panel(result["opening"], expected["opening"])
    joint = result["comparisons"]["joint"]
    assert joint["all"]["either"]["minimum_exceptions"] == 33
    assert joint["stayed"]["either"]["minimum_exceptions"] == 0
    assert result["opening"]["n"] == 426
    for name in ("opening_floor", "opening_floor_slack", "all_first"):
        assert result[name] == expected[name]
    assert result["opening_floor"]["rejected_through"] > result["cap"]
    assert result["all_first"]["n"] == 623
    assert result["full_circle"]["log_e"] <= 0


def same_panel(actual, expected):
    for name in ("n", "plus", "original", "either", "positive", "slack_01"):
        assert actual[name] == pytest.approx(expected[name], abs=1.e-5)


@pytest.mark.parametrize("key", KEYS)
def test_possible_paths_and_opening(key):
    expected = json.loads((HERE/"consent_clock.json").read_bytes())
    doc = expected["runs"][key]
    info, *_ = cc.packet(key)
    book = Visits(key)
    dist = cc.order_rate.delays(info, book, True)
    manifest = json.loads((HERE/"manifest.json").read_bytes())
    theta = expected["phase"]
    d, k, f, _, first, _ = cc.select(key, theta, manifest)
    # At the opening a direct serial calculation at the declared setting
    # needs only the initial link. Compare to the separate analyser.
    full = cc.clock_fit.observations(key, manifest, stop=1)
    use = (dist[full["origin"], 0] > 3) & (1+dist[full["origin"], 0] <= book.T)
    np.testing.assert_array_equal(full[use], first)
    forecast = cc.return_clock.independent(key, np.pi/6)[:len(full)]
    np.testing.assert_allclose(forecast[use], cc.clock_fit.plus(first, np.pi/6),
                               atol=1.e-12, rtol=0.)
    assert f[0] == 2 and f[book.T] == book.T
    assert doc["opening"] == pytest.approx(cc.bound(cc.log_factors(first, theta)), abs=1.e-5)
    stock = np.asarray(book.ends)
    minority = 0 if book.stock[0][0] < book.stock[0][1] else 2
    assert book.stock[0][0] != book.stock[0][1]

    def protected(home, start, end):
        for t in range(start+1, end+1):
            if t == book.T or not (dist[home, stock[t-1] == minority] > t-start+2).any():
                return False
        return True

    # Check every allowed central label directly, including the absent cases.
    for n, x in enumerate(d):
        b, j = int(x["origin"]), int(x["write"])
        i = j-int(x["age"])
        options = dict(local=[], joint=[], single=[])
        for p in range(max(1, j-int(dist[0, b])+3), min(book.T, i+int(dist[b, 0])-3)+1):
            if protected(b, i, p) and protected(0, p, j):
                options["local"].append(p)
            if p < f[i] and j < f[p]:
                options["joint"].append(p)
            if max(p, j) < f[min(i, p)]:
                options["single"].append(p)
        for label, valid in options.items():
            assert k[label][n] == min(valid, default=0)

    always = np.broadcast_to(np.minimum(np.arange(book.T+1)+1, book.T)[:, None],
                             (book.T+1, book.n))
    assert not jc.witnesses(d, dist, book.T, always).any()

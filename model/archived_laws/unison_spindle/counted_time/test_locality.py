"""Cross-check sender columns by following individual imports and send times."""

from collections import Counter
from fractions import Fraction as F
import json

import numpy as np
import pytest

from . import certificate, locality as loc, mixtures, pairs


@pytest.fixture(scope="module")
def panel():
    return loc.panel()


@pytest.fixture(scope="module")
def receipt():
    raw = (certificate.HERE / "locality.json").read_text()
    assert json.dumps(loc.report(), indent=2, sort_keys=True) + "\n" == raw
    return json.loads(raw)


def waves(edges, home, span):
    reached = {home}
    yield reached
    for _ in range(span):
        reached = {p for x in reached for p in edges[x]}
        yield reached


def direct(parents, i, x, z, mutation=None):
    """Enumerate both endpoints. Propagation works both ways by reciprocity."""
    cone = list(waves(parents, i, z))
    layers = [a & b for a, b in zip(cone, reversed(cone), strict=True)]
    if mutation != "tips":
        layers[0] = layers[-1] = set()
    if mutation == "sender":
        x = (x + 1) % len(parents)
    shells = []
    seen = set()
    for reached in waves(parents, x, z):
        shell = reached - seen
        if not shell:
            break
        shells.append(shell)
        seen = reached
    events = local = 0
    front = F()
    for t, members in enumerate(layers):
        if x not in members:
            continue
        local += events
        events += 1
        for lag, shell in enumerate(shells):
            if t + lag > z:
                break
            if lag == 0 and mutation != "self":
                continue
            recipients = shell & layers[t + lag]
            if recipients:
                denom = recipients if mutation == "shell" else shell
                front += F(len(recipients), len(denom))
    return events, local, front


# A four-home path. Pad the two terminal parent sets with repeated self links.
PATH = np.array([[0, 0, 1], [0, 1, 2], [1, 2, 3], [2, 3, 3]])


def test_all_path_columns():
    d = loc.distances(PATH)
    lengths = range(1, 13)
    for x in range(4):
        values = loc.columns(d, x, np.arange(4), lengths)
        for z in lengths:
            for i, actual in enumerate(values[z]):
                assert actual == direct(PATH, i, x, z)


@pytest.mark.parametrize("mutation", ["tips", "self", "shell", "sender"])
def test_wrong_conventions_disagree(mutation):
    d = loc.distances(PATH)
    # At centre 0 a send from 1 can reach only part of its first shell in time.
    i = 0 if mutation == "shell" else 1
    correct = loc.columns(d, 1, np.array([i]), [5])[5][0]
    assert correct == direct(PATH, i, 1, 5)
    assert correct != direct(PATH, i, 1, 5, mutation)


def test_rejections(panel, monkeypatch):
    parents, records = panel
    broken = parents.copy()
    broken[0, 1] = 0
    with pytest.raises(ValueError, match="reciprocal"):
        loc.distances(broken)
    changed = json.loads(json.dumps(records))
    changed["unison_spindle"]["records"]["L2-6093"]["active"] = "0" * 64
    monkeypatch.setattr(certificate, "deliveries", lambda: (parents, changed))
    with pytest.raises(ValueError, match="active record"):
        loc.panel()
    with pytest.raises(ValueError, match="versions"):
        loc.window(164, 2, 82)
    with pytest.raises(ValueError, match="negative"):
        loc.weighted([(2, 1, 4), (-1, 1, 1)])
    for a, b in [(0, 1), (0, 0)]:
        with pytest.raises(ValueError, match="positive"):
            loc.weighted([(1, a, b)])
    with pytest.raises(ValueError, match="domain|theorem"):
        loc.bounds(23, 23, 68)


def test_stationarity_is_needed():
    # Each centre event has its version as gain. A changing row can even
    # reproduce unit halves and a fourth-power whole by weighting the cut.
    events = direct(PATH, 1, 1, 4)[0]
    assert events == 3 and direct(PATH, 1, 1, 8)[0] == 7
    versions = range(2, 9)
    assert sum(versions[:events]) != sum(versions[-events:])
    gains = [F(1, events)] * events + [14] + [F(1, events)] * events
    assert sum(gains[:events]) == sum(gains[-events:]) == 1
    assert sum(gains) == 16


def test_both_margins(panel):
    parents, _ = panel
    d = loc.distances(parents)
    table = pairs.Comparisons(parents)
    lengths = (8, 10, 20, 40)
    centres = np.arange(len(d))
    rows = {z: [] for z in lengths}
    for x in range(len(d)):
        for z, counts in loc.columns(d, x, centres, lengths).items():
            rows[z].append(counts)

    def totals(block):
        return [tuple(map(sum, zip(*line, strict=True))) for line in block]

    for z, block in rows.items():
        expected = mixtures.columns(table, z)
        assert totals(block) == expected["source"]
        assert totals(zip(*block, strict=True)) == expected["centre"]


def test_common(panel, receipt):
    parents, records = panel
    for law in records.values():
        assert [law["records"][key]["writes"] for key in certificate.KEYS] == [165, 87, 66, 44]
    for level in receipt["common"].values():
        for case, ratio, tail in zip(
            level["partitions"], ["3/595", "2/119", "18/203"],
            ["1042/1875", "1727/2560", "19/1440"], strict=True,
        ):
            assert min(F(v["ratio"]) for v in case["minima"].values()) == F(ratio)
            assert case["outside_by_radius"][-1] == tail
            assert case["equality"]["centres"] == level["centres"]

    for case in receipt["common"]["L2"]["partitions"]:
        k, m = case["k"], case["m"]
        for c, name in enumerate(mixtures.CHANNELS):
            entry = case["minima"][name]
            a, b = [direct(parents, entry["i"], entry["x"], z)[c] for z in (k, 40)]
            assert F(a, b) == F(entry["ratio"])
        witness = case["equality"]
        short = long = outside = F()
        for source in witness["local"]:
            a, b = [direct(parents, witness["i"], source["x"], z)[1] for z in (k, 40)]
            assert (a, b) == (source["S"], source["L"])
            gain = F(source["gain"])
            short += gain * a
            long += gain * b
            outside += gain * b * (source["distance"] > case["radius"])
        assert long == 1 and outside == F(case["outside_by_radius"][-1])
        scale = F(witness["C"])
        assert 6 * short == 7 * scale and 6 * long == 5 * scale * m**4


def test_long(panel, receipt):
    parents, _ = panel
    loc_d = loc.distances(parents)
    edges = parents.tolist()
    cases = receipt["halves"]["cases"]
    # Recover eccentricities and farthest senders without a distance matrix.
    far = []
    for i in range(len(edges)):
        previous = set()
        for e, reached in enumerate(waves(edges, i, len(edges))):
            if len(reached) == len(edges):
                far.append((e, min(reached - previous)))
                break
            previous = reached
    assert Counter(e for e, _ in far) == {21: 200, 22: 60, 23: 60}
    for k, expected in zip((71, 72, 75, 76, 78, 79, 82), (0, 200, 200, 260, 260, 320, 320), strict=True):
        case = cases[str(k)]
        excluded = 0
        for i, (e, x) in enumerate(far):
            entry = case["by_e"][str(e)]
            # Cross multiply each of the three bounds independently.
            u, v = k - 2*e + 1, 2*k - 2*e + 1
            q = 2*e + 23
            assert k >= q and u >= 2
            obstruction = (80*u > 7*v and 80*u*(u-1) > 7*v*(v-1)
                           and 80*(k+1-q) > 7*(2*k+1-q))
            assert obstruction == (entry["status"] == "excluded")
            excluded += obstruction
            # Count local pairs by adding the number of earlier events.
            a, b = [sum(range(n)) for n in (u, v)]
            assert (a, b) == (entry["S"], entry["L"])
            if not obstruction:
                lo, hi = map(F, entry["C"])
                assert lo == max(F(6*a, 7), F(6*b, 112))
                assert hi == min(F(6*a, 5), F(6*b, 80))
                assert lo <= hi
            if i == entry["i"]:
                assert x == entry["farthest"]
                for z in (k, 2*k):
                    observed = direct(edges, i, x, z)
                    assert observed[1] == (a if z == k else b)
                    assert observed == loc.columns(loc_d, x, np.array([i]), [z])[z][0]
        assert excluded == case["excluded"] == expected
    assert far[0] == (23, 208)
    assert (cases["78"]["by_e"]["23"]["S"], cases["78"]["by_e"]["23"]["L"]) == (528, 6105)
    assert loc.fits(528, 6105, 2, 455)
    assert (cases["79"]["by_e"]["23"]["S"], cases["79"]["by_e"]["23"]["L"]) == (561, 6328)
    assert 80 * 561 > 7 * 6328
    assert cases["82"]["minimum"] == "666/7021"
    assert cases["82"]["error_at_least"] == "3635/17677"
    a, b = [direct(edges, 0, 208, z)[1] for z in (82, 164)]
    assert (a, b) == (666, 7021)
    assert 6 * abs(a - 780) <= 780 and 6 * abs(b - 6240) <= 6240
    assert certificate.certify(parents)["counts"] == {"8": [93, 97], "16": [571, 615]}

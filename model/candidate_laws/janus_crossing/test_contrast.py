"""Audit the parity detector against the row space, complete books and turning law."""

from collections import Counter
from itertools import combinations, product
import json
from math import log, sqrt

import pytest

from ..janus import law, network
from . import contrast as c, free, paired, region, ruler, trial


def test_switch():
    near = trial.neighbours(1)
    invisible = free.elements(free.hidden(near, 0))
    assert c.SWITCH in invisible
    assert min(x.bit_count() for x in invisible if x) == c.SWITCH.bit_count() == 20
    for h in c.RECEIVERS + c.SENDERS:
        assert all(not c.SWITCH >> k & 1 for k in [h, *near[h]])
    assert Counter(c.mixed(i) & c.BOTH for i in range(32)) == {
        k: 8 for k in (0, *c.TESTS, c.BOTH)
    }


def rows(samples, homes, t):
    # Work with input functionals rather than a basis of detector records.
    for h in homes:
        for j in range(t + 1):
            for entry in zip(*(s[h][j] for s in samples), strict=True):
                yield sum(bit << i for i, bit in enumerate(entry))


def test_transpose_and_failures():
    near = trial.neighbours(1)
    for arm, record in enumerate(json.loads(c.RECORD.read_text(encoding="utf-8"))):
        samples = c.model(near, c.BASE ^ (c.SWITCH if arm else 0), "cross")
        for view in record["calibration"]["scores"]:
            homes = view["homes"]
            first = view["observed"]["first"]
            for t, rank in enumerate(view["observed"]["ranks"]):
                pivots = paired.span(rows(samples, homes, t))
                assert len(pivots) == rank
                for target, begin in zip((c.BOTH, *c.TESTS), first, strict=True):
                    extra = (
                        len(paired.span([row for row, _ in pivots.values()] + [target]))
                        - rank
                    )
                    assert extra == int(begin is None or t < begin)
        for twin in record["twins"]:
            w = twin["scores"]
            flip = int(w["flip"], 16)
            assert (flip & int(w["query"], 16)).bit_count() % 2 == 1
            assert not any(
                (row & flip).bit_count() % 2
                for row in rows(samples, w["homes"], w["position"])
            )


def test_angular_sector():
    # For every preceding signed direction there are ten oblique requests.
    for p in network.ports:
        for turn, verdict in product((-1, 1), repeat=2):
            new = [
                network.pole(network.pole(q, turn), verdict * turn)
                for q in network.ports
            ]
            assert sum(q not in (p, network.opp[p]) for q in new) == 10


@pytest.mark.parametrize("arm", [0, 1])
def test_releases(arm):
    record, singles, mixtures = c.measure(arm)
    survey = ruler.survey(singles, mixtures)
    check_pairs(singles, arm, survey)
    controls = json.loads(region.MATCHED.read_text(encoding="utf-8"))[arm]
    assert region.matched(arm, singles) == controls
    assert controls["count"] == (13 if arm else 10)
    assert survey == json.loads(ruler.RECORD.read_text(encoding="utf-8"))[arm]
    assert record == json.loads(c.RECORD.read_text(encoding="utf-8"))[arm]
    views = record["calibration"]["scores"]
    assert [v["observed"]["first"][0] for v in views] == (
        [10, 10, 8] if arm else [None, None, 10]
    )
    assert all(v["observed"]["first"][1:] == [None, None] for v in views)
    assert all(v["frozen"]["first"][0] is None for v in views[:2])
    held = record["test"]["scores"]
    assert held["correct"] == [32] * (3 if arm else 1)
    for pos, counts in held["turns"].items():
        n = 3 * int(pos) * 32
        assert all(abs(v - 5 * n / 6) < sqrt(n * log(480) / 2) for v in counts)


def test_share_and_slope():
    # The two local questions are independent nonzero linear forms on the
    # fair launch. Together they are the only biased parity in this experiment.
    near = trial.neighbours(1)
    for d, t in ((c.BASE, 10), (c.BASE ^ c.SWITCH, 8)):
        samples = c.model(near, d, "cross")
        with pytest.raises(ValueError):
            c.shares(samples, t - 1)
        masks = c.shares(samples, t)
        labels = []
        for h, m in zip(c.RECEIVERS, masks, strict=True):
            labels.append(
                sum(
                    ((c.pack(z[h][: t + 1]) & m).bit_count() % 2) << j
                    for j, z in enumerate(samples)
                )
            )
        assert all(labels) and labels[0] ^ labels[1] == c.BOTH
        for label in labels:
            assert label not in c.TESTS

    # Direct four-outcome calculation at the specified reference.
    p = (3 / 8, 1 / 8, 1 / 8, 3 / 8)
    dp = (-1 / 4, 1 / 4, 1 / 4, -1 / 4)
    derivative = -sum(w * (1 + log(v)) for v, w in zip(p, dp, strict=True))
    assert abs(derivative - log(3) / 2) < 1e-14


def test_counter_calibration():
    trace = (c.BASE,) + c.reader.free(trial.neighbours(1), 0, c.BASE, 10)
    data = json.loads(c.RECORD.read_text(encoding="utf-8"))[1]["test"]["scores"][
        "turns"
    ]
    for h, expected in [(13, (2, 3)), (16, (5, 6))]:
        a, b = [c.clock.ticks(c.clock.local(trace, h))[t] for t in (8, 10)]
        assert (a, b) == expected
        assert b * 20 != a * 25
    # Simultaneous bands for the two individual channels of home 13.
    band = lambda t: sqrt(3 * t * log(480) / 64)
    for j in (0, 1):
        gap = 3 * (data["8"][j] / 32 - band(8)) - 2 * (data["10"][j] / 32 + band(10))
        assert gap / 5 > 0.33


def check_pairs(singles, arm, survey):
    """Check all individually blind pairs on the transposed measurements."""
    for t in range(4):
        labels = survey["prefixes"][t].split()[0]
        blind = {
            h: list(rows(singles, (h,), t)) for h, k in enumerate(labels) if k == "-"
        }
        found = []
        for i, j in combinations(blind, 2):
            basis = paired.span(blind[i] + blind[j])
            if all(c.reduce_row(basis, q, 0)[0] == 0 for q in c.TESTS):
                found.append((i, j))
        assert found == ([region.HOMES] if t == 3 and arm == 0 else [])

    homes = region.HOMES
    for h in homes:
        kind, basis, _ = ruler.classify(singles, (h,), 3)
        assert kind == "-" and len(basis) == (15 if arm else 18)
    kind, basis, _ = ruler.classify(singles, homes, 3)
    assert (kind, len(basis)) == (("-", 27) if arm else ("F", 32))
    if not arm:
        scores = json.loads(region.RECORD.read_text(encoding="utf-8"))["scores"]
        assert region.calibrate(singles) == scores["masks"]


def test_new_releases():
    data = json.loads(region.RECORD.read_text(encoding="utf-8"))
    assert region.run(data["scores"]["masks"]) == data
    assert data["scores"]["correct"] == 64


def test_bins():
    # The opening product in each triple fixes only its first sign.
    labels = []
    for a, b, x, y in product((-1, 1), repeat=4):
        word = [law.Page(s, 0, 1, s) for s in (a * b, a, b, x * y, x, y)]
        assert c.law.products(word) == (0, 0)
        labels.append(region.label(word))
    assert len(set(labels)) == 16
    for k in range(3):
        prefix = [tag[: 2 * k] for tag in labels]
        twice = sum(not any(i + j) for i, j in product(prefix, repeat=2))
        common = sum(not any(i) for i in prefix) * len(prefix)
        assert twice * 16**k == common * 4**k == len(labels) ** 2

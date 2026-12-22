"""Independent checks on the same measured contacts."""

import json

import numpy as np
import pytest

from . import check, read, receipt


@pytest.mark.parametrize("key", read.HASH)
def test_results(key):
    assert (
        read.summary(key)
        == json.loads((receipt.HERE / "result.json").read_bytes())[key]
    )
    assert (
        check.audit(key) == json.loads((receipt.HERE / "checks.json").read_bytes())[key]
    )


def backward(order, at_close, previous, a):
    """Walk each required home backwards via its own earlier contacts."""
    queue = [(i, 3) for i in at_close]
    seen = set()
    while queue:
        i, slot = queue.pop()
        if (i, slot) in seen:
            continue
        seen.add((i, slot))
        if slot:
            j = order[i][slot - 1]
            queue.extend(((i, slot - 1), (j, order[j].index(i))))
        elif i != a and previous[i] != 1:
            return False
    return True


@pytest.mark.parametrize("key", read.HASH)
def test_backwards_and_gap(key):
    h, tape, _, words = receipt.prefix(key)
    labels = tape["lab"]
    order = labels.tolist()
    cases = read.validate(h, words, labels, read.meters(key))
    for event in cases:
        t, a, b = event["t"] - 1, event["a"], event["b"]
        previous = words[t - 1, :, -1] // 3 % 3
        ends = h["neighbors"][b]
        isolated = (
            previous[b] == 1
            and all(previous[j] == 1 for j in ends if j != a)
            and backward(order[t], ends, previous, a)
        )
        assert isolated == event["certified"]
        gap = check.changes(words, labels, t, b, a)
        if isolated:
            assert len(gap) == event["k"]
            assert all(row[0] == t + 2 for row in gap)
        assert bool(sum(y - x for _, _, x, y in gap)) == event["absent"]
        # A return must be a real transfer out of B, into a single at A.
        word = int(words[t + 1, b, order[t + 1][b].index(a)])
        assert event["back"] == (
            word // 27 == 1 + event["q"] and word // 9 % 3 == word // 3 % 3 == 1
        )


def test_unrelated_closings_do_not_supply_local_call():
    # Retain the identical contact reports. Reverse the relative rank of
    # the other meters on a certified absence. The at-seal cross-check fails.
    h, tape, _, words = receipt.prefix("1963001")
    labels = tape["lab"]
    m = read.meters("1963001").copy()
    for i, (t, a, b, q) in enumerate(receipt.departures(words, labels)):
        if (t + 1, a, b) == (40, 124, 127):
            local = read.reply(q, b, labels[t + 1, a], words[t + 1, a], m[i, 1])
            assert local["absent"]
            m[i, 2:] = -m[i, 1] - q
            assert read.reply(q, b, labels[t + 1, a], words[t + 1, a], m[i, 1]) == local
            with pytest.raises(ValueError, match="wrong priority"):
                read.validate(h, words, labels, m)
            break
    else:
        pytest.fail("missing recorded witness")


@pytest.mark.parametrize("key", read.HASH)
def test_oracle(key):
    h, tape, _, words = receipt.prefix(key)
    rows = read.validate(h, words, tape["lab"], read.meters(key))
    x = np.array([r["signed_ba"] for r in rows])
    y = np.array([r["k"] > 0 for r in rows])
    assert check.oracle(rows) == min(
        int(np.sum((x < cut) != y)) for cut in [*x, np.inf]
    )

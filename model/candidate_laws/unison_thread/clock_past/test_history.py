"""Check the stored order certificates independently from compact packets."""

import json
import numpy as np
import pytest

from . import history as h

RESULT = json.loads((h.HERE / "history.json").read_bytes())


def test_height_and_signs():
    info, data, _ = h.pack.load()
    stats, layers = h.verify(info, data)
    claimed = RESULT["active"]
    assert stats["heights"] == claimed["heights"][:53]
    assert stats["sign_counts"] == claimed["sign_counts"][:53]
    assert len(claimed["heights"]) == len(claimed["sign_counts"]) == 850
    assert sum(claimed["sign_counts"]) == claimed["signs"] == 18042
    assert sum(claimed["heights"]) == claimed["sum_separate_heights"] == 11801
    assert claimed["pairs"] * 2 == claimed["endpoint_words"] == 3264000
    assert claimed["max_height"] == max(claimed["heights"]) == 17
    assert [j + 1 for j, d in enumerate(claimed["heights"]) if d == 17] == [31, 654]
    # Adjacent pairs along the longest chain share an ordered endpoint.
    chain = claimed["first_max_chain"]
    assert len(chain) == 17
    visits = data["labels"][30].tolist()
    for a, b in zip(chain, chain[1:]):
        (home,) = set(a).intersection(b)
        assert visits[home].index(sum(a) - home) < visits[home].index(sum(b) - home)
    assert h.comparison(info, data, layers) == RESULT["order"]


def walk(lab, event, station, forward, extra):
    """Flood from C in each direction by queueing individual slots."""
    source, t = event
    active = {source}
    for k in range(t, len(lab)) if forward else range(t - 1, -1, -1):
        peers = lab[k]
        if extra and forward:
            active.update(peers[list(active)].ravel())
        visited = set()
        todo = [(x, 0 if forward else 2) for x in active]
        step = 1 if forward else -1
        while todo:
            i, s = todo.pop()
            if (i, s) in visited:
                continue
            visited.add((i, s))
            if s < 0 or s > 2:
                active.add(i)
                continue
            j = peers[i, s]
            r = int(np.flatnonzero(peers[j] == i).item())
            todo.extend(((i, s + step), (j, r + step)))
        if extra and not forward:
            active.update(peers[list(active)].ravel())
        if station in active:
            return k + int(forward)
    return len(lab) + 1 if forward else -1


@pytest.mark.parametrize("name", ["witness", "control"])
def test_unordered(name):
    _, data, _ = h.pack.load()
    lab = data["labels"]
    row = RESULT["order"][name]
    for extra in [False, True]:
        assert row["early_import" if extra else "union"] == [
            walk(lab, row["event"], site, fw, extra)
            for site, fw in ((h.A, False), (h.A, True), (h.B, True))
        ]
    path = row["chain"]
    assert path[::4] == row["stations"]
    for (i, t), (j, u) in zip(path, path[1:]):
        assert u == t + 1 and j in lab[t, i] and i in lab[t, j]
    if name == "witness":
        assert row["event"] == [1206, 32] and row["union"] == [16, 49, 49]
        assert path[0] == [397, 20] and path[-1] == [397, 44]
        assert row["early_import"] == [23, 43, 42]
    else:
        assert row["event"] == [1205, 21] and row["early_import"] == [10, 31, 32]


def test_resets():
    _, data, _ = h.pack.load()
    suffix = h.pack.pack.load()["original"]
    for k, key in (("labels", "lab"), ("words", "words"), ("sign", "sign")):
        np.testing.assert_array_equal(data[k][-2:], suffix[key][:2])
        data[k] = np.concatenate([data[k], suffix[key][2:]])
    assert h.resets(data) == RESULT["resets"]
    assert [r["read"] for r in RESULT["resets"]] == [[397, 54, -1], [395, 55, 1]]


def test_bad_pair_and_read():
    info, data, _ = h.pack.load()
    words = data["words"].copy()
    words[0, 0, 0] = 82
    with pytest.raises(ValueError, match="mismatched"):
        h.verify(info, dict(data, words=words))
    sign = data["sign"].copy()
    sign[0, 0] = 0 if sign[0, 0] else 1
    with pytest.raises(ValueError, match="read mask"):
        h.verify(info, dict(data, sign=sign))

"""Verify the minimum joint cost and continuations from local records alone."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path


def prefix(t, cut):
    i = t["ends"].index(cut) + 1
    w = t["word"][:cut]
    return w, t["marks"][: sum(x >= 3 for x in w)], t["ends"][:i], t["snapshots"][:i]


def report(t):
    return prefix(t, len(t["word"])), t["fields"]


def feedback(rows):
    # On both preparations visit every affordable next local stop. Compare
    # service boundaries too, in case the detector can resolve them.
    expected = {((0, n),) for n in (1, 2, 3)}
    seen = {}
    left, right = (rows[i]["policies"] for i in (0, 2))
    for a, b in zip(left, right, strict=True):
        log = tuple((j, n) for j, _, n in a["plan"])
        assert log not in seen and report(a) == report(b)
        for label, t in enumerate((a, b)):
            assert log == tuple((j, n) for j, _, n in t["plan"])
            for index, (j, wait, n) in enumerate(t["plan"]):
                first = log[0][1]
                delay = j == first if label == 0 else (first, j) == (2, 4)
                assert wait == (2 if index == 1 and delay else 0)
            assert t["ends"][-1] == len(t["word"])
        if len(log) > 1:
            cut = log[-1][0]
            assert prefix(a, cut) == prefix(seen[log[:-1]], cut)
        seen[log] = a
        for j in a["ends"]:
            if j > log[-1][0]:
                for n in range(1, 4 - sum(m for _, m in log)):
                    expected.add((*log, (j, n)))
    assert len(seen) == 30 and seen.keys() == expected


def joint(rows):
    feedback(rows)
    delays = ((0, 0), (0, 2), (2, 0), (2, 4))
    counts = []
    for i, row in enumerate(rows):
        assert row["label"] == i

        def index(t):
            (j, d, n), (k, e, m), (h, f, b) = t["plan"]
            assert (j, d, n, k, m, h, b) == (0, 0, 1, 1, 1, 4, 1)
            return e, f

        controls = {index(t): t for t in rows[0]["tests"]}
        trials = {index(t): t for t in row["tests"]}
        ref = trials[0, 0]
        assert report(ref) == report(controls[delays[i]])
        assert (ref["word"][1] >= 3, ref["word"][4] >= 3) == divmod(i, 2)
        for lag, t in trials.items():
            if max(lag) <= 1:
                assert report(t) == report(ref)
        single = row["single"]
        assert single["plan"] == [[0, 0, 4]]
        w = single["word"]
        assert len(w) == 12 and (w[3] >= 3, w[6] < 3) == divmod(i, 2)
        assert (sum(x >= 3 for x in w[:6]) >= 2) == bool(i % 2)
        counts.append(Counter(w))
    assert all(c == counts[0] for c in counts)


def follow(key, rows):
    early = []
    for i, tests in enumerate(rows):
        detour = (key == "B") == (i == 0)
        last = {"B": (8, 4), "C": (6, 10)}[key][i]
        waits = set()
        for t in tests:
            (j, d, n), (k, e, m), (h, f, b) = t["plan"]
            assert (j, d, n, k, m, h, b) == (0, 0, 2, 2, 1, 7, 3)
            waits.add((e, f))
            assert (t["word"][11] >= 3) == detour
            if e == (2 if detour else 0):
                early.append(prefix(t, 7))
        assert waits == {
            (e, f) for e in range(3 if detour else 1) for f in range(last + 1)
        }
    assert all(v == early[0] for v in early)


def check():
    raw = decompress(Path(__file__).with_name("silent.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "ccfb747aa4d8b487f2a4fcbaecb74ac3aff53ce410cd478ac8816b2d20042f08"
    )
    rows = json.loads(raw)
    for rev in "01":
        joint(rows["A" + rev])
        for k in "BC":
            follow(k, rows[k + rev])
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
    print(
        "Both priorities. 30 matched funding logs through three units, four sharp answers with four. Entry twelve survives every tested wait."
    )

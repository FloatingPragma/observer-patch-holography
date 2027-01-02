"""Read a cleared preparation from any 34 consecutive postings in its discharge."""

from collections import Counter
from pathlib import Path
from runpy import run_path

U = run_path(str(Path(__file__).resolve().with_name("relative.py")))
C, R, X = U["C"], U["R"], U["X"]
MIRROR = U["MIRROR"]


def piece(h, lane, label):
    """Find a cut where six more grants per source buy exactly one extra turn."""
    st = (lane, tuple(h), (0,) * 38, 0, 0, "".join(sorted(label)), 0)
    # Track the true balances that the projection omitted. Before source 0
    # is loaded its ordinary surplus lives in st[2], not in the two reserves.
    reserve = [None, 96]
    path = {}
    emitted = 0
    while st not in path:
        path[st] = (emitted, tuple(reserve), len(path))
        u = st[0]
        if reserve[u] is not None:
            assert reserve[u] >= 3
            reserve[u] -= 3
        nxt, w, d = C["step"](st)
        emitted += len(w[0])
        for v in (0, 1):
            if reserve[v] is not None:
                reserve[v] += d[v]
        if st[-1] < 2 and nxt[-1] == 2:
            reserve[0] = 96 + st[2][0] + d[0]
        st = nxt
    left, before, t = path[st]
    assert st[-1] == 2 and len(path) - t == 14 and emitted - left == 12
    assert all(x - y == 6 for x, y in zip(before, reserve))
    return left


def mask(word):
    return min(word, word.translate(MIRROR))


def check():
    groups = [set() for _ in range(3)]
    controls = {}
    count = Counter()
    for seed, flip, cold, runs in R["archive"]()[:2]:
        assert seed == 1744
        slots, h0, start = X["initial"](seed, flip, cold)
        prices = R["prices"](h0, slots)
        samples = {}
        for (n, k, label, (x, y)), (_, _, pages, _) in runs:
            if k != 2 or x or y:
                continue
            raw = bytes.fromhex(pages["32"])
            word = "".join("-" if j < 251 else "ab"[j - 251] for j in raw)
            assert len(word) == 12 * n
            samples[label, n] = word
        for name in R["SETS"]:
            h, lane = h0, start
            for a in name:
                h, lane, _ = X["replay"](h, slots, [34 if a == "A" else 37], lane)
            i = piece(h, lane, name)
            ref = samples[name, 16]
            head, unit, tail = ref[:i], ref[i : i + 12], ref[i + 12 :]
            for n in (16, 23, 41):
                assert samples[name, n] == head + unit * (n - 15) + tail
            q = prices[name]
            # Five copies contain every internal window at every offset.
            # Every shorter repeat count is included separately.
            for copies in range(1, 6):
                w = head + unit * copies + tail
                groups[q].update(mask(w[j : j + 34]) for j in range(len(w) - 33))
            controls[flip, name] = ref
            for n in (16, 23, 41):
                count[q] += len(samples[name, n]) - 33
    assert sum(map(len, groups)) == len(set.union(*groups))
    for flip in (False, True):
        one, two = controls[flip, "B"], controls[flip, "AB"]
        assert one[-33:] == two[-33:] and one[-34] != two[-34]
    print("Last 33", controls[False, "B"][-33:])
    print(
        "Different snippets",
        list(map(len, groups)),
        "archive windows",
        dict(count),
        sum(count.values()),
    )
    assert list(map(len, groups)) == [70, 216, 77] and sum(count.values()) == 12054
    return groups


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

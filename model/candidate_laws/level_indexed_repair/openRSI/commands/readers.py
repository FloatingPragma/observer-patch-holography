"""Check each intervention against the two local controller records and replies."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "marks.py"))
DIGEST = "6e77c9f7e0279fabb3ba040e7148972120d99ff9d12d8f032098bb07f49a99c3"


def approve(b, w, k, m, n):
    """Each decision uses one buyer's prefix and one delivered clock mark."""

    def x(i):
        return b[: C["mark"](b, "c", i)].count("C") + 1 - i

    assert b.count("c") == k and b.endswith("c")
    assert w.count("C") == w.count("D") == k and w[-1] in "CD"
    y = 3 * k - 2 - x(2) - m
    assert x(k) in (0, 1) and y in (0, 1)
    assert n in (3 * k - 4, 3 * k - 1)
    return (x(k), y), (x(k) == y, n == 3 * k - 4)


def check():
    old = C["load"]("orders.json.gz", C["BASE"]["DIGEST"])
    mix = C["load"]("mix.json.gz", C["OLD"]["DIGEST"])
    cases = C["load"]("readers.json.gz", DIGEST)
    expected = {
        (key, int(idx), word, k)
        for key, panel in mix.items()
        for idx, (_, runs) in panel.items()
        for word in runs
        for k, op in enumerate(word, 2)
        if op == "G"
    }
    charts = {}
    totals = Counter()
    pairs = {}
    for key, idx, word, k, nb, m, nw, n in cases:
        expected.remove((key, idx, word, k))
        if key not in charts:
            level, _, flip = map(int, key.split("/"))
            charts[key] = C["LAB"]["layout"](level, flip)[0]
        stops, books, _ = mix[key][str(idx)][1][word]
        words = C["decode"](charts[key], old[key][0], books)
        b, w = words["B"][:nb], words["W"][:nw]
        bits, decisions = approve(b, w, k, m, n)
        prior, dispatch, stop, replies = stops[5 * k - 5 : 5 * k - 1]
        assert prior[2] < nb <= dispatch[2] and stop[6] == nw
        assert decisions == tuple(replies[i] - stop[i] for i in (2, 6))
        assert bits == C["OLD"]["image"](C["BASE"]["OPENING"][idx], word[: k - 2])
        totals[k] += 1
        if word in ("FG", "TG") and k == 3:
            pairs.setdefault((key, idx), {})[word] = (b, m, decisions[0])
    assert not expected and totals == {2: 144, 3: 216, 4: 72}
    assert len(pairs) == 24
    for (_, idx), pair in pairs.items():
        a, u, p = pair["FG"]
        b, v, q = pair["TG"]
        assert a == b and p != q
        assert (u, v) == (6, 5 if idx in (1, 14) else 7)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())

"""A delivered bit at 27 changes the smallest recent history from eleven to nine."""

from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "history.py"))
L = H["P"]["L"]
SPLIT = (
    (1, 12),
    (0, 46),
    (1, 46),
    (0, 12),
    (1, 12),
    (0, 44),
    (1, 44),
    (0, 46),
    (1, 46),
)


def marked(w, n, receipt):
    assert receipt and n == 9
    # The first receipt is assigned no change. Only compare two delivered marks.
    stamps = L["marks"](w)[27]
    changes = {
        i
        for j, i in enumerate(k for k, (inc, _) in enumerate(w[27]) if inc)
        if j and stamps[j] > stamps[j - 1]
    }
    return {
        event: (u, key, int(u == 27 and key == SPLIT and event[1] in changes))
        for event, (u, key) in H["labels"](w, n, True).items()
    }


def check():
    cases = list(H["panels"]())
    graphs = [H["graph"](w, row["sink"]) for w, row in cases]
    saved = json.loads(H["decompress"]((HERE / "listener.json.gz").read_bytes()))
    for trial, arm, name, credit, target in (
        (1, "B", "collar", 205, [254, 255]),
        (2, "A", "moved", 207, [258, 258, 258]),
    ):
        w, row = cases[trial]
        base = row["start"]["27"][0]
        direct = saved[L["S"][arm]][name]["front"]["27"]
        assert direct[credit - base - 1 : credit - base - 1 + len(target)] == target
        assert [max(0, x - row["start"]["12"][0]) for x in target] == L["marks"](w)[27][
            credit - base - 1 : credit - base - 1 + len(target)
        ]
    words = [marked(w, 9, True) for w, _ in cases]
    assert words[1][27, 209] == (27, SPLIT, 1) and words[2][27, 215] == (27, SPLIT, 0)
    keys = sorted(set().union(*(set(t.values()) for t in words)))
    assert len(keys) == len({(v, k) for v, k, _ in keys}) + 1
    # Moved A, ordinary priority. Two comparisons on one uninterrupted continuation.
    w, row = cases[2]
    for v, i, credit in (
        (5, 187, 243),
        (5, 189, 244),
        (5, 205, 252),
        (5, 207, 253),
        (5, 211, 255),
        (25, 149, 173),
        (25, 167, 182),
        (25, 173, 185),
    ):
        assert (
            w[v][i][0]
            and row["start"][str(v)][0] + sum(a for a, _ in w[v][: i + 1]) == credit
        )
    for a, b in (((25, 149), (5, 187)), ((5, 205), (25, 167)), ((25, 173), (5, 211))):
        assert H["earlier"](graphs[2], a, b)
    keys_a = words[2]

    def difference(v, i, j, k):
        before = Counter(t for (u, m), t in keys_a.items() if u == v and i < m <= j)
        after = Counter(t for (u, m), t in keys_a.items() if u == v and j < m <= k)
        assert sum(before.values()) == 9 and sum(after.values()) == 3
        before.subtract({t: 3 * c for t, c in after.items()})
        return {t: c for t, c in before.items() if c}

    assert not difference(25, 149, 167, 173)
    early, late = keys_a[5, 189], keys_a[5, 207]
    assert difference(5, 187, 205, 211) == {early: 1, late: -1}
    assert (
        early[1][1:] == late[1][1:] and early[1][0] == (0, 0) and late[1][0] == (1, 0)
    )
    table = json.loads((HERE / "advance.json").read_text())
    n, d = H["accept"](cases, graphs, 9, True, table, reader=marked)
    prices = dict(zip(keys, table[0], strict=True))
    assert n > d > 0 and prices[late] > prices[early]
    print(
        "At 27",
        n,
        d,
        "at 5",
        prices[early],
        prices[late],
        "distinct contexts",
        len(keys),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

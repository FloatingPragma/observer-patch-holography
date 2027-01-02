"""What can one instantaneous pair, or a short history, tell U?"""

from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
U = R["U"]
Z = R["PARENT"]["PHASE"]


def bits(q):
    peers = R["layout"]()[0][U][1]
    z = []
    for incoming, it in groupby(q.translate(R["J"]["P"]["STRIP"]), lambda x: x >= 3):
        if not incoming:
            continue
        heard = [peers[i - 3] for i in it]
        assert [u for u in heard if u != 65183] == [(65157, 65171)[len(z) % 2]]
        z.append(int(65183 in heard))
        if len(z) == 20:
            break
    assert len(z) == 20
    return tuple(z[8:])


def label(info, k):
    return ("P", info[k]) if k % 2 == 0 else ("S", info[k - 1], info[k])


def compare():
    # Learn all six labels using three already measured passive histories.
    p = R["J"]["P"]
    original = [
        {w: word.translate(p["STRIP"]) for w, word in q.items()}
        for q in p["trials"](p["load"]()["202/0/0"])
    ]
    table = {}
    fast = next(i for i, q in enumerate(original) if bits(q[U]) == (0, 1) * 6)
    assert fast == 2 and len(original) == 96
    for case in (0, 54, fast):
        words = original[case]
        info = bits(words[U])
        for k, pair in enumerate(R["panel"](words)[0]):
            assert table.setdefault(label(info, k), Z[pair]) == Z[pair]
    assert table == {
        ("P", 1): 1,
        ("P", 0): -1,
        ("S", 1, 0): 1,
        ("S", 0, 1): 1,
        ("S", 0, 0): -1j,
        ("S", 1, 1): 1j,
    }

    def local(info):
        return tuple(table[label(info, k)] for k in range(12))

    for words in original:
        assert local(bits(words[U])) == tuple(Z[pair] for pair in R["panel"](words)[0])

    confusion = defaultdict(Counter)
    errors = Counter()
    examples = {}
    for site, i, books in R["trials"]():
        raw = R["panel"](books)[0]
        info = bits(books[U])
        first = local(info)
        second = tuple(Z.get(pair) for pair in raw)
        goal = tuple(Z[pair] for pair in R["EXPECTED"][i])
        errors[
            first == goal,
            second == goal,
            None in second,
            any(x is not None and x != y for x, y in zip(second, goal, strict=True)),
        ] += 1
        if site == 63116 and i == 1:
            assert info[-4:] == (0, 1, 0, 1) and first[-4:] == (-1, 1, -1, 1)
            assert raw[8:] == ((-2, 0), (2, 0)) * 2
        if site == 63134 and i in (1, 2):
            examples[i] = (raw, info, goal)
        for n in range(1, 8):
            for k, y in enumerate(goal):
                j = max(0, k + 1 - n)
                window = raw[j : k + 1]
                for tag, key in enumerate((window, (window, info[j : k + 1], k % 2))):
                    confusion[n, tag, key][y] += 1

    assert errors == {
        (True, True, False, False): 83,
        (True, False, True, False): 19,
        (True, False, True, True): 10,
        (False, False, True, True): 6,
        (False, False, True, False): 2,
    }
    print("U agrees, pair phase agrees, unassigned pair, wrong assigned phase", errors)
    # Within the A-only release a five-mark record recurs after two marks.
    a, u, g = examples[1]
    b, v, h = examples[2]
    print("A", a, u, "B", b, v)
    assert a[4:9] == a[6:11] and u[4:9] == u[6:11] and g[8] == -g[10]
    # Even six marks confuse A at S10 with B at S9, with the fixed origin.
    assert a[6:12] == b[4:10] and u[6:12] == v[4:10] == (0, 1, 0, 1, 0, 1)
    assert (g[11], h[9]) == (1j, -1j)
    for tag, expected in enumerate(((46, 14, 6, 4, 2, 1, 0), (22, 12, 6, 4, 2, 1, 0))):
        # Each constant output over a class must miss every non-modal entry
        # at best. Choosing one mode independently per class attains this.
        error = []
        for n in range(1, 8):
            classes = [c for (m, s, key), c in confusion.items() if s == tag and m == n]
            assert sum(c.total() for c in classes) == 1440
            error.append(sum(c.total() - max(c.values()) for c in classes))
        assert tuple(error) == expected
        print("Minimum wrong labels", tag, error)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    compare()

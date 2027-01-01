"""Predict the next issue and receipt at 5 and the mark carried to 46."""

from collections import Counter
from itertools import permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "read.py"))
S = T["L"]["S"]
TARGET = ((0, 12), (1, 12), (0, 14), (1, 14), (0, 0), (1, 0))
REPLY = ((0, 12), (1, 12))


def runs(wait=False):
    source = T["read"](HERE.parents[1] / "source.json.gz")
    extra = T["read"](HERE / ("wait.json.gz" if wait else "returns.json.gz"))
    assert set(extra) == {S["A"], S["B"]}
    for arm in "AB":
        key = S[arm]
        row = source[key]
        tests = extra[key]
        outer = (25, 29, 31, 44, 50, 71)
        inner = (0, 5, 12, 27)
        pairs = (
            set(permutations(outer, 2))
            if not wait
            else {
                (i, j)
                for i, j in permutations(inner + outer, 2)
                if (i in inner) != (j in inner)
            }
        )
        assert set(tests) == {f"{s}-{u}-{v}" for s in (0, 1) for u, v in pairs}
        for label, trial in tests.items():
            shift, u, v = map(int, label.split("-"))
            funds = {int(k): n for k, n in row["collar"]["grants"].items()}
            for x, y, n in ((46, 14, shift), (u, v, 1)):
                funds[x] -= n
                funds[y] += n
            roster = {int(k): p for k, p in row["roster"].items()}
            start = row["start"].copy()
            for k, (a, b, opening) in trial["extra"].items():
                roster[int(k)] = [a, b]
                start[k] = opening
            initial = {k: start[k][2:] for k in trial["words"]}
            words = S["settle"](
                roster, row["sink"], dict(trial, opening=initial), funds
            )
            w = {i: S["answer"](i, word, roster) for i, word in words.items()}
            past = T["cones"](w, row, (5, 46))
            front = trial["front"]
            for a, b in ((5, 46), (46, 5)):
                received = front[str(a)]
                assert received == sorted(received)
                assert [max(0, k - start[str(b)][0]) for k in received] == past[a, b][
                    1:
                ]
            yield arm, label, w, start, front


def signals(word, marks):
    """Announce both forecasts before looking past the qualifying receipt."""
    j = 0
    for i, (inc, _) in enumerate(word):
        if inc:
            j += 1
            if (
                i >= 5
                and word[i - 5 : i + 1] == TARGET
                and marks[j - 2 : j] == [187, 187]
            ):
                yield i, j, marks[j - 3] == 187


def score(w, start, front):
    word = w[5]
    f = front["5"]
    g = front["46"]
    first = start["46"][0]
    assert first < 187
    for i, j, yes in signals(word, f):
        k = start["5"][0] + j
        returns = word[i + 1 : i + 3] == REPLY
        mark = f[j] if j < len(f) else None
        other = g[187 - first] if 187 - first < len(g) else None
        guess = 190 if yes else 187
        reply = k if yes else k + 1
        encloses = other is not None and (
            (other >= k and mark is not None and mark >= 190) if yes else other >= k + 1
        )
        yield (
            i,
            j,
            k,
            yes,
            returns,
            mark,
            other,
            (returns, mark == guess, other == reply, encloses),
        )


def route(w, start, credit):
    """Follow the actual payments across the three branches with no timing assumptions."""
    ordinals = {}
    for v in (5, 12, 27, 46):
        counts = Counter()
        k = start[str(v)][0]
        for inc, peer in w[v]:
            k += inc
            counts[inc, peer] += 1
            ordinals[v, inc, peer, counts[inc, peer]] = k

    def leg(u, v, n):
        return ordinals[u, 0, v, n], ordinals[v, 1, u, n]

    assert leg(5, 12, 38) == (258, 258)
    assert leg(12, 27, 38) == (258, 207)
    assert leg(27, 46, 37) == (208, credit)
    assert leg(46, 27, 37) == (190, 209)
    assert leg(27, 12, 38) == (209, 259)
    assert leg(12, 5, 38) == (259, 259)
    return ordinals


def check():
    unique = set()
    pairs = set()
    prefixes = set()
    tally = Counter()
    selected = {}
    counts = Counter()
    for a, label, w, start, f in runs():
        unique.add(tuple(sorted(w.items())))
        pairs.add((w[5], w[46]))
        for i, j, k, yes, returns, mark, other, hits in score(w, start, f):
            counts[yes] += 1
            prefixes.add((k, w[5][: i + 1], tuple(f["5"][:j])))
            tally["sent"] += w[5][i + 1 : i + 2] == REPLY[:1]
            tally["returned"] += returns
            tally["mark"] += hits[1]
            tally["other"] += hits[2]
            tally["both"] += all(hits)
            tally["inside" if yes else "outside"] += hits[3]
            for pred in (False, True):
                tally[pred] += (
                    returns
                    and mark == (190 if pred else 187)
                    and other == (k if pred else k + 1)
                )
            if a == "A" and label in ("1-31-50", "1-50-31"):
                selected[label] = w, start, f
                assert yes and k == 258 and mark == 190
    assert len(unique) == len(pairs) == 120 and len(prefixes) == 15
    assert counts == {True: 12, False: 3}
    assert tally == {
        "sent": 15,
        "returned": 12,
        "mark": 9,
        "other": 7,
        "both": 7,
        "inside": 6,
        "outside": 1,
        False: 1,
        True: 6,
    }
    print("Eligible", dict(counts), "outcomes", dict(tally))
    (w1, s1, f1), (w2, s2, f2) = [selected[k] for k in ("1-31-50", "1-50-31")]
    assert s1 == s2 and w1[5] == w2[5] and len(w1[5]) == 223
    for w, st, f, k, m in ((w1, s1, f1, 188, 178), (w2, s2, f2, 189, 180)):

        def mark(v, i):
            return f[str(v)][i - st[str(v)][0] - 1]

        assert mark(5, 249) == m
        assert [mark(5, i) for i in range(250, 261)] == [181] * 3 + [184] * 3 + [
            187
        ] * 3 + [190] * 2
        assert mark(46, k - 1) < 258 and mark(46, k) == 258
        assert mark(46, 188) == (258 if k == 188 else 253)
        ordinals = route(w, st, k)
        if k == 189:
            assert ordinals[46, 1, 27, 36] == 188
        print(
            "37th launch from 27 at 46", k, "additional receipts before reply", 190 - k
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

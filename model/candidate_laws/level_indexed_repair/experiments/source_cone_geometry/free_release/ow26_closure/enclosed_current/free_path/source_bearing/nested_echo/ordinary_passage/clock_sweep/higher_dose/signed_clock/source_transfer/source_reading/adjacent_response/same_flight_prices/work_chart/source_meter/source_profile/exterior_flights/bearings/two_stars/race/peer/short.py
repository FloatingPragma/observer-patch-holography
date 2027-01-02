"""Check the short-run X141/Y104 comparison on the released 1477 books.
python3 -IBS short.py
"""

from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
from runpy import run_path


# Observer time's retrospective fit. Verify with integer arithmetic.
PREVIOUS = dict(
    zip(
        "01 03 04 05 12 13 14 15 20 23 24 25 30 31 32 34 35 40 41 42 45 50 51 52 3".split(),
        (
            7,
            4,
            14,
            34,
            21,
            6,
            16,
            21,
            4,
            9,
            9,
            27,
            9,
            11,
            26,
            4,
            1,
            4,
            3,
            15,
            4,
            1,
            1,
            26,
            22,
        ),
        strict=True,
    )
)
CURRENT = (6, 8, 20, 25, 1, 14)


def refit(books, pairs):
    def prices(h):
        out = [0]
        word = ""
        total = 0
        for op in books[h]:
            word = word[-1:] + str(op)
            total += PREVIOUS[word] if h == 7 else CURRENT[op]
            if op >= 3:
                out.append(total)
        return out

    x, y = prices(7), prices(18)
    return [(x[i], s, y[j]) for s, i, j in pairs]


def shorter(long, counts, pairs):
    head = (
        ((153, 119), (195, 168), (292, 278), (334, 327))
        if long
        else ((174, 143), (195, 168), (310, 299), (331, 324))
    )
    groups = (
        head,
        ((401, 405), (410, 416), (434, 441), (443, 452)),
        ((456, 468), (458, 470), (593, 624), (595, 626)),
        ((610, 644), (632, 669), (753, 809), (775, 834)),
    )

    # The recorded frontier can imply an earlier receipt by transitivity.
    def when(s, i, j):
        return next(
            n
            for (t, a, b), n in pairs.items()
            if t == s
            and ((s > 0 and b == j and a >= i) or (s < 0 and a == i and b >= j))
        )

    previous = 0
    for group, s, last in zip(
        groups, (1, -1, 1, -1), (105 if long else 103, 147, 204, 270), strict=True
    ):
        assert previous < group[0][1]
        previous = group[-1][1]
        assert (
            max(when(t, i, j) for t, (i, j) in zip((s, -s, -s, s), group, strict=True))
            == last
        )
        for col, h in enumerate((7, 18)):
            a, b, c, d = [counts[h][p[col]] for p in group]
            assert all(v - u == z - w for u, v, w, z in zip(a, b, c, d, strict=True))


def check(here):
    t = run_path(str(here / "transfer_order.py"))
    z = t["C"]
    f = z["F"]
    c = z["C"]
    p = f["PRIOR"]["load"]("books.json.gz", f["PRIOR"]["DIGEST"])
    opening = z["load"](
        "gateway_prefix.json.gz",
        "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9",
    )
    trained = f["R"]["load"](f["OLD"] / "books.json.gz")["pairs"]
    base = z["load"]("books.json.gz", z["U"]["R"]["DIGEST"])
    third = z["load"]("third.json.gz", c["T"]["DIGEST"])
    sub = z["load"](
        "substitute.json.gz",
        "0e606f907a95ec9e771a48d6ef013f69643024972c0596ee0077bf477a0c507c",
    )
    fitted, old, earlier = [], [], set()
    for _, long, books, counts, pairs in z["sources"]():
        shorter(long, counts, pairs)
        fitted.extend(refit(books, pairs))
        earlier.add((bytes(books[7]), bytes(books[18])))
        x, y = (t["clock"](books[h], t["PRICES"][h]) for h in (7, 18))
        old.extend((x[i], s, y[j]) for s, i, j in pairs)
    bounds = t["limits"](old)
    for _, books, pairs in t["grants"]():
        fitted.extend(refit(books, pairs))
        earlier.add((bytes(books[7]), bytes(books[18])))

    @lru_cache(None)
    def F(x):
        return t["convert"](x, *bounds)

    misses = Counter()
    total = 0
    words = set()
    seen = defaultdict(list)
    for label, panel in p.items():
        roster = {int(u): v for u, v in panel["roster"].items()}
        train = [s["books"] for s in trained[label]["train"]["shots"][:40]]
        cases = {
            "base/" + name: (train if name.startswith("21-") else []) + q["words"]
            for name, q in base[label].items()
        }
        for name, row in third[label].items():
            donor = name.split("/")[0]
            cases["third/" + name] = (
                train + base[label]["21-" + donor + "-1"]["words"][:2] + row["words"]
            )
        cases.update(
            {
                "sub/" + name: train + q["words"]
                for name, q in sub[label].items()
                if name.endswith("/33")
            }
        )
        arrow = {}
        for trial, batch in cases.items():
            books = c["joined"](opening[label], batch)
            pairs, _, counts = c["past"](books, roster, panel["sink"])
            fitted.extend(refit(books, pairs))
            words.add((bytes(books[7]), bytes(books[18])))
            total += len(pairs)
            x, y = (t["clock"](books[h], t["PRICES"][h]) for h in (7, 18))
            errors = [(s, i, j) for s, i, j in pairs if s * (8 * y[j] - F(x[i])) <= 0]
            adjusted = [
                (s, i, j) for s, i, j in pairs if s * (16 * y[j] - 2 * F(x[i]) + 1) <= 0
            ]
            misses["n"] += 1
            misses["unshifted"] += bool(errors)
            misses["shifted"] += bool(adjusted)
            if (1, 141, 104) in pairs or (-1, 141, 105) in pairs:
                a = 1 if (1, 141, 104) in pairs else -1
                j = 104 if a == 1 else 105
                seen[label, a].append(trial)
                if trial in ("base/21-33-1", "base/21-52-1"):
                    assert sum(counts[7][141]) == 302
                    row = base[label][trial[5:]]
                    assert x[141] == (808 if label == f["LONG"] else 810)
                    assert y[j] == (629 if label == f["LONG"] else 630)
                    assert [row["marks"]["18/7"][h][0] for h in ("7", "18")] == (
                        [103, 141] if a == 1 else [105, 140]
                    )
                    assert sum(counts[18][104]) == 208
                    assert books[18][207] == (3 if a == 1 else 4)
                    arrow[a] = books, x[141], y[j]
        q, u, v = arrow[1]
        r, w, k = arrow[-1]
        assert q[7][:302] == r[7][:302] and q[18][:207] == r[18][:207]
        assert u == w and v == k
        print(label, "F(", u, ") must be both below and above", v)
        print("X141 before Y104", seen[label, 1])
        print("Y105 before X141", seen[label, -1])
    print(
        "short runs", misses, "comparisons", total, "distinct reader words", len(words)
    )
    assert misses == Counter(n=44, unshifted=32, shifted=29) and total == 9995
    assert len(words) == 25
    assert len(words | earlier) == 29 and len(fitted) == 15662
    # F(x) = largest required lower bound up to x plus x/(x+1).
    # Sort lower bounds before upper bounds with the same x.
    low = 0
    for x, s, y in sorted(fitted):
        if s < 0:
            low = max(low, y)
        assert s * ((y - low) * (x + 1) - x) > 0
    print("Retrospective fit", len(fitted), "comparisons")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check(Path(__file__).resolve().parent.parent)

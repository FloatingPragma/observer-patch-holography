"""One sum of three launch gaps from the recipients, under repeatable delays."""

from fractions import Fraction as Q
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "bypass.py"))
X, Y, Z, U = 27, 12, 25, 5


def turns(words, links):
    row = json.loads(decompress((HERE / "source.json.gz").read_bytes()))[
        B["A"]["R"]["M"]["B"]
    ]
    credits = {}
    for v in (U, X, Y, Z):
        c = row["start"][str(v)][0]
        for i, (inc, _) in enumerate(words[v]):
            c += inc
            credits[v, i] = c
    stock = row["start"][str(Y)][2] + row["collar"]["grants"][str(Y)]
    seen = {}
    for i, (inc, v) in enumerate(words[Y]):
        c = credits[Y, i]
        if not inc and c in (226, 228, 230):
            j = dict(links[Y, v])[i]
            seen[c, v] = (i, j, credits[v, j], stock)
        stock += 1 if inc else -1
    assert stock == 1
    assert [(c, v, r, s) for (c, v), (_, _, r, s) in seen.items()] == [
        (226, U, 225, 3),
        (226, Z, 159, 2),
        (228, X, 177, 3),
        (228, U, 227, 2),
        (230, Z, 161, 3),
        (230, X, 180, 2),
    ]
    for c, v, w in ((226, U, Z), (228, X, U), (230, Z, X)):
        i = seen[c, v][0]
        assert seen[c, w][0] == i + 1 and words[Y][i - 1][0] and words[Y][i + 2][0]
    return seen


def check():
    _, _, rows, terms, nested = B["A"]["read"]()
    words, links = B["network"]()
    events = turns(words, links)
    base = B["derive"](words, links, rows, nested)
    outside = {(h, i): t + 17 * h for (h, i), t in base.items() if h != Y}

    def span(h, a, b):
        return outside[h, events[b, h][1]] - outside[h, events[a, h][1]]

    intervals = (span(U, 226, 228), span(X, 228, 230), span(Z, 226, 230))
    assert intervals == (32, 40, 60)
    total = intervals[0] + intervals[1] - intervals[2]

    # No Y date enters these six predictions.
    def through(x, z):
        return B["outside"](outside, links, x, z)

    bridge = through(events[230, X][1], events[230, Z][1])
    predicted = [
        through(rows[m][1], nested[m][3]) + bridge + Q(total, 3) for m in terms
    ]
    assert predicted == [28, 24, 24, 36, 32, 32]
    for shift in (-3, 0, 1, 3):
        d = base.copy()
        for i, (inc, v) in enumerate(words[Y]):
            if v == Z:
                d[Y, i] += shift if inc else -shift
        assert all(
            d[h, i] < d[h, i + 1] for h, w in words.items() for i in range(len(w) - 1)
        )
        for (h, u), pairs in links.items():
            delay = 4 + shift * ({h, u} == {Y, Z})
            assert all(d[u, j] - d[h, i] == delay for i, j in pairs)
        gaps = [d[Y, i + 1] - d[Y, i] for i, _, _, s in events.values() if s == 3]
        assert gaps == [4 - shift, 4, 4 + shift] and sum(gaps) == total
        err = gaps[-1] - Q(total, 3)
        assert abs(err) <= Q(2, 3) * (max(gaps) - min(gaps))
        assert [d[Y, rows[m][3]] - d[Y, rows[m][2]] for m in terms] == [
            t + err for t in predicted
        ]
    print(
        "Receiver intervals",
        intervals,
        "sum",
        total,
        "equal-gap predictions",
        list(map(int, predicted)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

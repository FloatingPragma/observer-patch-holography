"""Which intervals can be compared without timing three directions?"""

from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).with_name("bridge.py")))
R, W, Z = B["R"], B["W"], B["Z"]
STOPS = B["STOPS"]
OMIT = {(170, 131), (131, 96), (96, 69)}
AREA = W["READERS"] | {27, 44, 67, 98, 133}
KEYS = {"base", "33", "54", "75"}


def gaps(u):
    a, b, c = ((u, n) for n in STOPS[u])
    return W["equation"](a, b), W["equation"](b, c)


def contrast(edges, u, v, issue, payer, with_wait, without):
    a, b = with_wait
    c, d = without
    late = ((u, a), (v, b), issue, (payer,))
    plain = ((u, c), (v, d), issue, ())
    assert late in edges and plain in edges
    return W["compare"](plain, late)


def rank(rows, basis):
    extra = {}
    for row in rows:
        W["pivot"](W["reduce"](row, basis), extra)
    return len(extra)


def remaining(rows, basis):
    return [W["reduce"](r, basis) for r in rows]


def incident(w, r):
    # No other close-to-close payment can touch these two dates.
    for n in (31, 46):
        i = B["entries"](w, r, 131, (n,))[0] - 1
        assert w[131][i - 1][0] == 0
        assert w[131][i : i + 2] == ((1, 170), (0, 96))
        assert w[131][i + 2][0] == 1


def panel(w, r, area):
    edges = W["arrows"](w, r, area)
    for u, v in OMIT:
        for a, b in zip(STOPS[u], STOPS[v], strict=True):
            assert any(x == (u, a) and y == (v, b) for x, y, _, _ in edges)
    return [e for e in edges if len(e[3]) <= 1 and (e[0][0], e[1][0]) not in OMIT]


def menu(edges, basis):
    # All members of one label have equal delays in the retained system.
    first = {}
    for e in edges:
        first.setdefault(W["kind"](e), e)
    return {
        (a, b, i, t): W["reduce"](W["compare"](first[a, b, i, ()], e), basis)
        for (a, b, i, t), e in first.items()
        if t and (a, b, i, ()) in first
    }


def check(k, w, r):
    incident(w, r)
    assert all(B["entries"](w, r, u, v) == B["ENTRIES"][u] for u, v in STOPS.items())
    control = W["build"](panel(w, r, W["READERS"]))
    assert rank([d for u in STOPS for d in gaps(u)], control) == 8
    edges = panel(w, r, AREA)
    days = Z["existence"](w, r, [(x, y) for x, y, _, _ in edges], "168", AREA)
    for u in STOPS:
        a, b, c = (days[u, n] for n in STOPS[u])
        assert (b - a, c - b) == (4, 26)
    s = W["build"](edges)
    assert remaining(gaps(69), s) == remaining(gaps(96), s)
    a, b = gaps(96)
    assert not W["reduce"](W["plus"](W["plus"]({}, a, -13), b, 2), s)
    x = contrast(edges, 96, 131, 1, 168, (98, 62), (45, 25))
    y = contrast(edges, 96, 131, 2, 168, (62, 37), (47, 26))
    z = contrast(edges, 100, 135, 2, 170, (64, 37), (55, 30))
    first = z if k == "75" else x
    second = y if k == "base" else first
    t, u = gaps(170)
    diff = (W["plus"](t, a, -1), W["plus"](b, u, -1))
    assert remaining(diff, s) == remaining((first, second), s)
    assert rank(diff, s) == (2 if k == "base" else 1)
    # All remaining freedoms among the eight interval readings.
    assert rank([a, *diff, *gaps(131)], s) == (5 if k == "base" else 4)
    opts = menu(edges, s)
    if k == "base":
        # To span two independent target rows with just two new rows,
        # both must be nonzero members of the target span.
        choices = {key for key, v in opts.items() if v and rank([*diff, v], s) == 2}
        assert choices == {(96, 131, i, (168,)) for i in (1, 2)}
    if k == "75":
        assert rank([x, y, *diff], s) > rank([x, y], s)
    print(k, len(edges), len(s), "free gap readings", rank([a, *diff, *gaps(131)], s))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    seen = set()
    for k, w, r, _ in R["books"](False, KEYS):
        check(k, w, r)
        seen.add(k)
    assert seen == KEYS

"""Use two early launches for calibration, then compare both directions."""

from collections import Counter
from math import gcd
from pathlib import Path
from runpy import run_path

PEER = run_path(str(Path(__file__).resolve().parent / "check.py"))
CHAIN, RAW, TEST = PEER["CHAIN"], PEER["RAW"], PEER["TEST"]


def reduced(x, y, z):
    d = gcd(x, y, z)
    return (x // d, y // d, z // d) if min(x, y, z) > 0 else None


MEET = PEER["P"]["archive"](
    "peer/meet.json.gz",
    "1b02b6c94a5eb20557ba3939dea8ce977e2ee4c4089e1722166d9356361deef2",
)
CONTRAST = {"C/12-50": 3, "C/14-50": 2}
SIX = ("C/0-29", "C/0-5", "C/12-50", "C/25-29", "C/25-50", "C/5-12")


def advances(m, i, j):
    return [
        {u: (s[u], v) for u, v in t.items() if v != s[u]}
        for s, t in zip(m[i - 1 : j - 1], m[i:j], strict=True)
    ]


def compare(key, panel, matches, residuals, changes):
    w, r = panel
    pred, _, rc, edges = TEST["register"](panel)
    back = {e: s for s, e in rc.items()}
    out = sorted(
        (back[x][1], back[y][1]) for x, y in edges if (x[0], y[0]) == (131, 170)
    )
    incoming = sorted(
        (back[x][1], back[y][1]) for x, y in edges if (x[0], y[0]) == (170, 131)
    )
    early = TEST["R"]["reached"](pred, rc[131, 54])
    a, b = out[:2]
    assert (a, b) == ((24, 18), (28, 20)) and (42, 33) in out and rc[170, 33] in early
    assert (19, 28) in incoming
    p, q = [j for i, j in out if i in (54, 57)]
    h, k = [j for i, j in incoming if i in (43, 46)]
    spans = {
        131: ((24, 28), (54, 57), (h, k), (28, 42), (54, h), (57, k)),
        170: ((18, 20), (p, q), (43, 46), (20, 33), (p, 43), (q, 46), (19, 20)),
    }
    dates = CHAIN["count"](w, r["sink"])[0]
    observed = {131: None, 170: None}
    PEER["history"](
        panel,
        RAW["opening"][key[0]],
        False,
        {(186, 5): RAW["stress"][key], (170, 131): MEET[key]},
        observed,
    )
    _, a170, a131 = MEET[key]
    assert (a131[h - 2 : h], a131[k - 2 : k]) == ([40, 43], [43, 46])
    assert (a170[p - 1], a170[q - 1]) == (54, 57)
    matches[(p - a170.index(54) - 1, q - a170.index(57) - 1)] += 1
    if key in CONTRAST or key in SIX:
        gap, check = PEER["equations"](panel)
        t = 3 if key == "C/12-50" else 2
        check(gap(54, h, 131), 1)
        check(gap(57, k, 131), t)
        if key in SIX:
            assert (h, k) == (56, 58)
            m = observed[131]
            first = m[55] - m[53]
            second = m[57] - m[56]
            residuals[key] = (first, PEER["P"]["add"](second, first, -t))
        if key in CONTRAST:
            assert (p, q, k) == (43, 45, 58)
            check(gap(24, 28, 131), 4)
            check(gap(19, 20, 170), 1)
            check(gap(45, 46, 170), t - 1)
            assert a131[54] == (40 if t == 3 else 43)
            assert a170[43] == (57 if t == 3 else 54)
            n = r["start"]["131"][0]
            events = []
            for inc, v in w[131]:
                n += inc
                if 24 <= n <= 28 or 57 <= n <= 58:
                    events.append((n, inc, v))
            changes[key] = (
                events,
                advances(observed[131], 24, 28),
                advances(observed[131], 57, 58),
                advances(observed[170], 19, 20),
                advances(observed[170], 45, 46),
            )
    ticks, hand, candidates = {}, {}, {}
    for u, local in spans.items():
        ticks[u] = tuple(j - i for i, j in local)

        def label(i):
            return dates[u][rc[u, i][1]][0]

        hand[u] = tuple(label(j) - label(i) for i, j in local)
        candidates[u] = {}
        for v in observed[u][-1]:
            if (u - v) % 2:
                diffs = [
                    observed[u][j - 1][v] - observed[u][i - 1][v] for i, j in local
                ]
                vec = reduced(*diffs[:3])
                if vec is not None:
                    candidates[u][v] = (vec, diffs)
    x, y = hand[131], hand[170]
    assert x[:4] == y[:4] and min(x) > 0 and y[6] > 0
    assert (x[4], x[5]) == (y[6] + y[4], y[6] + y[5])
    x, y = ticks[131], ticks[170]
    hits = set()
    more = set()
    absolute = set()
    for i, (v, s) in candidates[131].items():
        for j, (t, z) in candidates[170].items():
            if v == t:
                hits.add((i, j))
                if s[3] > 0 and s[3] * z[0] == z[3] * s[0]:
                    more.add((i, j))
                    if min(s[4], s[5], z[6]) > 0 and all(
                        s[idx] * z[0] == (z[idx] + z[6]) * s[0] for idx in (4, 5)
                    ):
                        absolute.add((i, j))
    return (
        (
            x[1] * y[0] == y[1] * x[0],
            x[2] * y[0] == y[2] * x[0],
            x[1] * y[2] == x[2] * y[1],
            x[4] * (y[6] + y[5]) == x[5] * (y[6] + y[4]),
        ),
        hits,
        more,
        hand[131],
        absolute,
    )


def main():
    control, pairs, extra, hand = Counter(), Counter(), Counter(), Counter()
    complete = Counter()
    matches, residuals, changes = Counter(), {}, {}
    assert MEET.keys() == RAW["stress"].keys()
    none = []
    for i, (label, w, r, _) in enumerate(CHAIN["NEXT"]["records"]()):
        key = label.removeprefix("plain/")
        c, h, m, d, abs_hits = compare(key, (w, r), matches, residuals, changes)
        complete.update(abs_hits)
        control[c] += 1
        pairs.update(h)
        extra.update(m)
        hand[d] += 1
        if not h:
            none.append(key)
        if i % 50 == 0:
            print(i, c, len(h), d, flush=True)
    assert control == {(False, False, False, False): 196, (False, False, True, True): 2}
    assert (
        len(pairs) == 304 and pairs.most_common(1) == [((170, 135), 167)] and not none
    )
    assert len(extra) == 29 and extra.most_common(1) == [((14, 31), 87)]
    assert complete == {(170, 65): 34}
    assert matches == {(1, 1): 130, (1, 0): 51, (0, 1): 17}
    assert changes["C/12-50"] == changes["C/14-50"]
    assert [len(q[0]) for q in changes["C/12-50"][2:]] == [23, 30, 17]
    total = {}
    for key, sign in zip(SIX, (1, -1, -1, -1, 1, 1), strict=True):
        total = PEER["P"]["add"](total, residuals[key][1], sign)
    assert Counter(total) == residuals["C/12-50"][0] and total
    print("Two paired clocks", matches, "all comparisons", complete)
    print(
        control,
        len(pairs),
        pairs.most_common(8),
        len(none),
        none[:3],
        hand,
        len(extra),
        extra.most_common(5),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

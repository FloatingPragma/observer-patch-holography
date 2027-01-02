"""Exact delay tests on observer 32's loop readings. Standard library only."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path

L = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
R, F = L["R"], L["F"]


def rank5(tracks):
    """Full column rank modulo seven certifies full column rank over the reals."""
    pivots = {}
    for track in tracks:
        for i in range(6):
            row = [z % 7 for v in track[i : i + 5] for z in v]
            assert len(row) == 85
            for j, pivot in pivots.items():
                if a := row[j]:
                    row = [(x - a * y) % 7 for x, y in zip(row, pivot, strict=True)]
            if any(row):
                j = next(j for j, x in enumerate(row) if x)
                inv = pow(row[j], -1, 7)
                pivots[j] = [x * inv % 7 for x in row]
                if len(pivots) == 85:
                    return 85
    return len(pivots)


def difference(u, v):
    return tuple(x - y for x, y in zip(u, v, strict=True))


def channels(v, t):
    # The first component uses all four intervals. The other takes the middle two.
    a = tuple(map(sum, zip(*v[t - 3 : t + 1], strict=True)))
    b = tuple(map(sum, zip(*v[t - 2 : t], strict=True)))
    assert len(a) == len(b) == 17
    return a + b


def test(v):
    """Predict from five vectors without replacing any forecast by a later reading."""
    assert len(v) == 24
    raw = list(v[:5])
    past, now = channels(raw, 3), channels(raw, 4)
    # Both of the swap matrix's distinct components are active at initialization.
    assert any(y[:17] != y[17:] for y in (past, now))
    assert any(y[:17] != tuple(-a for a in y[17:]) for y in (past, now))
    coupled = []
    for _ in range(19):
        raw.append(tuple(-sum(row) for row in zip(*raw[-5:], strict=True)))
        past, now = now, difference(now[17:] + now[:17], past)
        coupled.append(now)
    assert all(channels(raw, i) == x for i, x in enumerate(coupled, 5))
    return tuple(raw) == v, coupled == [channels(v, i) for i in range(5, 24)]


def seven_words(words):
    # Exact integer bases for the three real pairs or single frequency.
    weights = (
        ((2, 1, -1, -2, -1, 1), (0, 1, 1, 0, -1, -1)),
        ((2, -1, -1, 2, -1, -1), (0, 1, -1, 0, 1, -1)),
        ((1, -1, 1, -1, 1, -1),),
    )
    assert len(words) == 7
    (blank,) = [v for v, name in words.items() if not name]
    for subtract in (False, True):
        spaces = [[], [], []]
        for v in words:
            if subtract:
                v = tuple(map(difference, v, blank))
            for rows, harmonics in zip(spaces, weights, strict=True):
                for w in harmonics:
                    rows.append([sum(x * y for x, y in zip(w, col)) for col in zip(*v)])
        a, b, c = spaces
        ranks = [len(L["reduce_rows"](m)) for m in (a, b, c, a + b, a + c, b + c)]
        assert ranks == ([12, 12, 6] if subtract else [14, 14, 7]) + [17] * 3
        print("Seven words, blank subtracted", subtract, ranks)


def main():
    for (flip, cold, runs), priority in zip(F["archive"](), (False, True), strict=True):
        assert flip == priority
        s, h, _ = F["X"]["initial"](1744, flip, cold)
        panel = {}
        for (p, first, second), (_, _, pages, _), _ in runs:
            if (first, second) != (240, 240):
                continue
            q = F["price"](F["X"]["RUN"](L["D"], s, h, p)[0])
            v, _ = L["track"](s, pages, 120)
            assert test(v) == (True, True)
            assert tuple(p) not in panel
            panel[tuple(p)] = q, v
        assert len(panel) == 115
        assert Counter(q for q, _ in panel.values()) == {0: 26, 1: 39, 2: 12, None: 38}
        _, blank = panel[()]
        for q in (0, 1):
            vs = [v for price, v in panel.values() if price == q]
            ranks = rank5(vs), rank5(tuple(map(difference, v, blank)) for v in vs)
            assert ranks == (85, 85)
            print("Reverse priority", flip, "savings", q, "five-vector ranks", ranks)
    assert (
        sha256(decompress((L["RHYTHM"] / "arrivals.json.gz").read_bytes())).hexdigest()
        == "d9f7f659e235ac9439826d438cdf6e37ce44acacdb2eec95c1a8d35df031e5e1"
    )
    panel = {}
    counts = Counter()
    assert L["LOOPS"][0] == [0, 3, 6, 9, 4, 1, 2, 13, 14, 11, 0]
    examples = 0
    for seed, s, _, k, label, pages, off in R["U"]["samples"]():
        if k != 2:
            continue
        v, _ = L["track"](s, pages, off)
        assert test(v) == (True, True)
        start = R["Books"](s, pages).ticks[32][1]
        early, _ = L["track"](s, pages, start)
        assert test(early) == (False, False)
        if seed == 519 and label == "A":
            assert off == 180
            assert [a[0] for a in v[:6]] == [2, -1, -1, 2, 0, -2]
            assert [a[0] for a in early[:6]] == [-2, 2, -2, 0, 0, 3]
            examples += 1
        counts[seed] += 1
        if seed == 1744:
            assert panel.setdefault(v[:6], bool(label)) == bool(label)
    assert examples == 2
    assert counts == {1744: 150, 519: 14}
    print("Continuation passes and startup misses", counts)
    seven_words(panel)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

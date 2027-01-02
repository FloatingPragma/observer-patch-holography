"""Compare two local counts by directed ordinal, without assigning flight times."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
THIRD = run_path(str(ROOT / "third.py"))
R, Q, A = (THIRD[k] for k in ("R", "Q", "A"))
journal = THIRD["T"]["journal"]


def archive(name, digest):
    raw = decompress((ROOT / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def trials():
    bills = archive("accounts.json.gz", R["DIGEST"])
    later = archive("later.json.gz", run_path(str(ROOT / "clock.py"))["LATER"])
    third = archive("third.json.gz", THIRD["DIGEST"])
    extra = archive(
        "detour.json.gz",
        "14933a0d56244354ee0afb29f9869c20be9ba7a130d884345bef09e508226f13",
    )
    starts = {(n, scan, key): stops for n, scan, key, _, stops in A["openings"]()}
    assert len(starts) == 256
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    free = Q["load"]()
    seen = set()

    def prefix(n, scan, key, k):
        assert (n, scan, key, k) not in seen
        seen.add((n, scan, key, k))
        _, readers, rings, chart, _ = layouts[n]
        records, _ = Q["validate_release"](chart, rings, key, free[f"{n}/{scan}"][key])
        lengths = starts[n, scan, key][k - 1][0]
        return R["T"]["CHECK"](chart, records, lengths, readers[1], k)

    for (n, s, key, k, arms), tail in zip(bills, later, strict=True):
        assert tail[:4] == [n, s, key, k] and k in (1, len(starts[n, s, key]))
        before = prefix(n, s, key, k)
        for g, (steps, _) in zip(A["FOUR"], arms, strict=True):
            assert len(steps) == 20
            for j in range(2):
                args = (n, k, j, g[j], g[1 - j], layouts[n], before)
                yield (*args, steps, False)
                if g[j] and not g[1 - j]:
                    assert len(tail[4][j]) == 12
                    yield (*args, steps + tail[4][j], True)
    for (scan, key, opening, (steps, _)), tail in zip(third, extra, strict=True):
        before = prefix(5, scan, key, 3)
        assert opening == [before[x].hex() for x in sorted(before)]
        assert len(steps) == 32 and len(tail) == 8 and THIRD["FUNDING"] == (0, 1)
        yield 5, 3, 1, 1, 0, layouts[5], before, steps + tail, True
    assert len(seen) == 640


def read(layout, before, steps, j, i):
    _, readers, _, chart, _ = layout
    u, c, p, s = readers[j + 1]
    pages = {
        w: journal(
            before[w] + b"".join(bytes.fromhex(step.get(str(w), "")) for step in steps)
        )
        for w in (u, p)
    }
    assert len(journal(before[u])[1]) == i
    groups = [{chart[u][1][x] for x in group} for group in pages[u][1][i:]]
    count = {i: i}
    for a, group in enumerate(groups, i + 1):
        assert group & {p, s}
        count[a] = count[a - 1] + len(group & {p, s})

    def match(x, y):
        sent = pages[x][0][chart[x][0].index(y)]
        received = pages[y][0][3 + chart[y][1].index(x)]
        pairs = {}
        for (a, b), (m, d) in zip(sent, received, strict=True):
            assert b == d
            if x == u and a >= i:
                pairs[a] = m
            if y == u and m > i:
                pairs[m] = a
        return pairs

    out, back = match(u, p), match(p, u)
    exact = all(k == count[a] + 1 for a, k in out.items()) and all(
        k == count[a] for a, k in back.items()
    )
    wrong = [j for j, g in enumerate(groups, 1) if (c in g) != ((count[i + j] - i) % 2)]
    ordinal = [j for j, g in enumerate(groups, 1) if (c in g) != (j % 2)]
    off = [j for j, g in enumerate(groups, 1) if g - {c} != {(p, s)[j % 2]}]
    return count, out, back, exact, wrong, ordinal, off


def detour(i, d, count, out, back):
    assert list(count.values()) == [*range(i, d + 1), d + 2, d + 4]
    # Two comparisons of three events each. All arrows run from one
    # observer's intake to a strictly later intake on the other book.
    assert back[d - 3] == d - 3 and out[d] == d + 1 and back[d + 2] == d + 4
    assert out[d - 8] == d - 7 and back[d - 1] == d - 1 and out[d + 2] == d + 5
    middle = out[d] - back[d - 3]
    span = back[d + 2] - back[d - 3]
    assert F(3, 5) > F(middle, span) == F(4, 7) > F(3, 7)
    lower = F(3, middle) * (span - middle) / 2
    assert back[d - 1] - out[d - 8] == out[d + 2] - back[d - 1] == 6
    assert lower == F(9, 8) and [h for h in range(4) if lower < h < 3] == [2]
    # The two directional triples begin with the same two P intakes.
    for a in (d - 4, d - 2):
        assert out[a] == back[a + 1] == a + 1
    for a in (d, d + 1):
        assert back[a + 1] == out[a] + 1
    # There are no other direct exchanges in this two-book restriction.
    # The two delayed return anchors can slide just above the outward ones.
    assert set(out) == {*range(i + 1, d + 1, 2), d + 1, d + 2}
    assert set(back) == {a + 1 for a in out if a < d + 2}
    assert all(back[a + 1] - out[a] == int(a >= d) for a in out if a < d + 2)


def audit():
    cohort, changes, checks = Counter(), Counter(), Counter()
    for n, k, j, g, h, layout, before, steps, extended in trials():
        i = 2 * k - 1
        count, out, back, exact, wrong, ordinal, off = read(layout, before, steps, j, i)
        if extended:
            assert g and not h and exact and not wrong
            d = {3: 20, 4: 18}.get(k) if (n, j) == (5, 1) else None
            if d:
                detour(i, d, count, out, back)
                assert ordinal == [d + 1 - i] and off == [d + 1 - i, d + 2 - i]
            else:
                assert len(count) == 17 and not ordinal and not off
            cohort[d] += 1
            checks["single marks"] += len(count) - 1
            checks["single ordinal misses"] += len(ordinal)
            continue
        assert len(count) == 11
        assert exact == (j == 1 or not h)
        checks["transfers"] += exact
        if g and h and j == 0:
            m = wrong[0]
            assert wrong == list(range(m, m + 3))
            assert off == list(range(m + 3, 11))
            assert ordinal == list(range(m, 11))
            assert [
                q for q in range(1, 11) if count[i + q] - count[i + q - 1] == 2
            ] == off[:1]
            changes[m] += 1
        else:
            assert not off
            if g:
                assert not wrong and not ordinal
    assert cohort == {None: 896, 18: 128, 20: 128}
    assert changes == {4: 64, 6: 256, 8: 192}
    assert checks == {
        "single marks": 18176,
        "single ordinal misses": 256,
        "transfers": 3072,
    }
    print("One funded arm, extended windows", dict(cohort))
    print("Both funded, first error at left", dict(changes))
    print(dict(checks))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()

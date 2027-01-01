"""Match F's live admissions by comparing the two payees' omission gaps."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "exposure.py"))
LIVE = E["SRC"]["HERE"] / "live"
W = run_path(str(LIVE / "witness.py"))
K = W["L"]
SHARP = (0, 1, 2, 4, 7)


def local(bits):
    gaps = E["omissions"]({j: bits[j - 1] for j in range(37, 105)})
    if not gaps:
        return None
    ((first, last),) = gaps
    assert first >= 57 and last - first in (5, 6)
    return first, last - first


def block(index):
    return (index // 4) % 2


def decode(bits, peer, is_u):
    pos, length = local(bits)
    lag = 7 - length if is_u else length - 4
    shift = 3 - lag
    options = (pos + shift, pos + shift - 4) if is_u else (pos - shift, pos - shift + 4)
    (other,) = (j for j in options if block(j) == peer)
    x, a = (pos, other) if is_u else (other, pos)
    return lag, x, a


def recover(lag, x, a):
    def paid(i, last, gap):
        return (
            (last - i) % 4 != 0
            if i <= last
            else i < last + gap or (i - last - gap) % 4 != 0
        )

    return [(paid(j, x, 7 - lag), paid(j, a, 4 + lag)) for j in range(37, 105)]


def dates(lag, x, a):
    first = x + 5 + int(a < x)
    for j in range(37, 59, 3):
        pos = (j + lag - 1 - x) % 4
        yield j + lag, j, (6, 2, 1, 5)[pos], int(pos != 0)
    # The first admitted 7 can be the *second* cue. Do not guard it again.
    for t in range(first, first + 12, 3):
        yield t, t - lag, 7, None


def pattern():
    states = set(product([0], range(2), range(3), range(3)))
    for _ in range(2):
        states = {E["step"](s)[0] for s in states}
    assert len(states) == 8
    counts = Counter()
    for state in states:
        rows = {}
        s = state
        for t in range(-11, 21):
            if t == 1:
                assert state == s
                q, leaf, i, k = s
                s = q + 1, leaf, i, k
            s, (u, v, _) = E["step"](s)
            rows[t] = u, v
        u, v = [{t: row[i] for t, row in rows.items()} for i in range(2)]
        ((x, y),), ((a, b),) = map(E["omissions"], (u, v))
        lag = 7 - (y - x)
        assert lag == b - a - 4 == 3 - E["interval"](u, v, -9)
        assert a - x in (3 - lag, -1 - lag)
        codes = {
            j: sum((u[j - d] == v[j + lag - d]) << n for n, d in enumerate((0, 2, 1)))
            for j in range(-8, 18)
        }
        j = min(j for j in codes if codes[j] == 7)
        failed = not u[j + lag - 1]
        if failed:
            assert [codes[j + m] for m in range(6)] == [7, 6, 2, 1, 5, 7]
        first = j + lag + 5 * int(failed)
        assert all(code == 7 for n, code in codes.items() if n + lag >= first)
        assert first == x + 5 + int(a < x)
        counts[lag, a - x, int(failed)] += 1
    print("First accepted 7 by lag, offset and skipped cue", dict(counts))


def compare(pairs):
    u, v = zip(*pairs[:104], strict=True)
    left, right = local(u), local(v)
    if left is None:
        assert right is None
        assert all(len(list(K["keep"](K["dates"](pairs), i))) < 8 for i in SHARP)
        return None
    pu, pv = block(left[0]), block(right[0])
    lag, x, a = match = decode(u, pv, True)
    assert match == decode(v, pu, False)
    assert recover(*match) == list(pairs[36:104])
    transient = int(lag == 2 and a < x)
    h = int(lag == 1)
    stats = []
    by_date = []
    for i in SHARP:
        sample = list(K["keep"](K["dates"](pairs), i))
        assert sample == list(K["keep"](dates(*match), i, False))
        assert len(sample) == 8 and all(t == j + lag for t, j, _ in sample)
        data = Counter()
        for t, j, code in sample:
            b, c = u[t - 2], u[j + 3]
            tag = int(t > 60 or not u[t - 3])
            assert tag == int(code in (2, 7))
            data[b, c, tag] += 1
            by_date.append((j, i, K["R"]["sign"](i & code)))
        z, m, n = int(i == 0), int(i in (2, 4)), int(i in (2, 7))
        assert sum(k for (b, c, tag), k in data.items() if not b and not tag) == 1 + m
        assert sum(
            k for (b, c, tag), k in data.items() if not b and tag
        ) == z + transient * (1 - z)
        assert sum(k for (b, c, tag), k in data.items() if tag) == 3 + 2 * z + n
        assert (
            sum(k for (b, c, tag), k in data.items() if not c)
            == 1 + z + h * m + (1 - h) * n
        )
        stats.append(data)
    joint = []
    for row in stats:
        joint.append(
            Counter(
                {
                    (b, c): sum(row[b, c, k] for k in range(2))
                    for b, c in product(range(2), repeat=2)
                }
            )
        )
    assert joint[0] == joint[4 if transient else 2]
    for s in (-1, 1):
        assert Counter(
            t for t, i, sign in by_date if i in (1, 2) and sign == s
        ) == Counter(t for t, i, sign in by_date if i in (4, 7) and sign == s)
    return lag, transient, pu, pv


def three():
    first = W["load"](
        "shift", "5290a9c99ef85759bd6b7f733a8d7ed44e7c7f1a2bdb39bbc88d39b71e7f8eeb"
    )
    extra = W["load"](
        "third", "e8725abb128d55091edd7c72c37ad9ee2bdd6bfed4571e5c4d528e7db56ca9dc"
    )
    for (sites, q, g, chart, runs), other in zip(first, extra, strict=True):
        f = sites[5]
        y = chart[str(f)][0].index(sites[6])
        found = []
        for r in [*runs, other]:
            pairs = tuple(K["payments"](bytes.fromhex(r["words"][str(f)]), y))[:104]
            assert pairs == K["project"](
                y, chart[str(sites[6])][0].index(f), q, 0, 0, 0, g + len(found)
            )
            found.append(compare(pairs))
        assert [x[:2] for x in found] == [(2, 0), (2, 1), (2, 0)]
        assert len(set(r[2:] for r in found)) == 3
        print("F and (lag, transient, U bit, V bit)", f, found)


def main():
    pattern()
    three()
    observed = Counter()
    for f, key, pairs, pulse in K["source_words"]():
        result = compare(pairs)
        assert (pulse is None) == (result is None)
        observed[result[:2] if result else None] += 1
        if f == 663005 and key in ("01leaf", "07four"):
            print(f, key, result)
    print("Earlier releases", dict(observed))
    assert observed == {None: 32, (1, 0): 128, (2, 0): 80, (2, 1): 48}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()

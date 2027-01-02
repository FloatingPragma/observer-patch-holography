"""Order-only constraints on two observers' relative clock rates and phases."""

from runpy import run_path
from fractions import Fraction as Q
from graphlib import TopologicalSorter
from gzip import decompress
from pathlib import Path
from json import loads
from hashlib import sha256

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "standalone.py"))
D = S["DOORS"]


def ticks(row, reverse, sites):
    # Each credit inherits the preceding local prefix and its matching issue.
    p = {}
    seen = {}
    tick = {}
    for u, record in zip(D, row, strict=True):
        n = 0
        for j, k in enumerate(bytes.fromhex(record)):
            v = u, j
            p[v] = {(u, j - 1)} if j else set()
            if k < 3:
                dest = D[u][k]
                if dest:
                    seen.setdefault((u, dest), [[], []])[0].append(v)
            else:
                n += 1
                if u in sites:
                    tick[v] = n
                src = S["SLOTS"][reverse, u][k - 3]
                seen.setdefault((src, u), [[], []])[1].append(v)
    for send, recv in seen.values():
        for a, b in zip(send, recv, strict=True):
            p[b].add(a)
    past = {}
    lower = []
    upper = []
    for e in TopologicalSorter(p).static_order():
        i = j = 0
        for a in p[e]:
            x, y = past[a]
            i = max(i, x)
            j = max(j, y)
        if e in tick:
            if e[0] == sites[0]:
                i = tick[e]
                if j:
                    upper.append((i, j))
            else:
                j = tick[e]
                if i:
                    lower.append((i, j))
        past[e] = (i, j)
    return lower, upper


def interval(lower, upper):
    lo = Q(0)
    hi = None
    lp = hp = None
    for i, j in lower:
        for x, y in upper:
            if j == y:
                assert i < x
            elif j > y:
                if (j - y) * lo < i - x:
                    lo = Q(i - x, j - y)
                    lp = (i, j, x, y)
            elif hi is None or (j - y) * hi < i - x:
                hi = Q(i - x, j - y)
                hp = (i, j, x, y)
    return lo, hi, lp, hp


def read(path, digest):
    data = decompress((HERE / path).read_bytes())
    assert sha256(data).hexdigest() == digest
    return loads(data)


def counts(row):
    return tuple(sum(k >= 3 for k in bytes.fromhex(w)) for w in row)


def limits(row, key):
    lower, upper = ticks(row, key[0], (19, 40))
    return interval(lower, upper)[:2]


def admits(lo, hi, r):
    return lo < r and (hi is None or r < hi)


def fitted(profiles):
    lo = Q(0)
    hi = Q(10)
    n = 0
    for key, _, menu in profiles:
        for exposures in menu:
            for row, _ in exposures:
                g = [sum(1 if k < 3 else -1 for k in bytes.fromhex(w)) for w in row]
                assert [g[i] for i in (0, 1, 4, 7)] == [0] * 4
                left, right = g[2] + g[6], g[3] + g[5]
                r = (
                    Q(9 * left + 4 * right, 4 * left + 9 * right)
                    if left + right
                    else Q(1)
                )
                a, b = limits(row, key)
                assert admits(a, b, r)
                lo = max(lo, a)
                if b is not None:
                    hi = min(hi, b)
                n += 1
    assert (n, lo, hi) == (384, Q(17, 9), Q(8, 15))
    print(n, "exposures admit the flux ratio, common constraints", lo, hi)


def split(profiles):
    trials = read(
        "split_rates.json.gz",
        "17850a25391e14daf0bac1adc1ea6c96d93cc5a52971e2fbafebebef2a8ec371",
    )
    for (key, prior, menu), (original, base, _) in zip(trials, profiles, strict=True):
        assert (key, prior) == (original, base)
        assert len(menu) == 3 and len(set(map(counts, menu))) == 1
        for row in menu:
            assert tuple(
                sum(1 if k < 3 else -1 for k in bytes.fromhex(w)) for w in row
            ) == (0, 0, 0, 0, 0, 104, 104, 0)
        results = [limits(row, key) for row in menu]
        expected = (
            ((Q(26, 29), Q(25, 22)), (Q(16, 9), Q(8, 15)), (Q(17, 9), Q(4, 7))),
            ((Q(29, 31), Q(25, 22)), (Q(14, 9), Q(8, 15)), (Q(19, 10), Q(4, 7))),
        )[key[3]]
        assert tuple(results) == expected
        assert counts(menu[0])[::7] == (31, 32)
        assert admits(*results[0], Q(1))
        assert all(low > h for low, h in results[1:])
        print(key[0], key[3], "same counts", counts(menu[0]), results)


def join(rows):
    return tuple("".join(w) for w in zip(*rows, strict=True))


def calibrated(a, b, cmd):
    # 100 comparison units per nominal date unit. No fitted per-tick parameters.
    origin = (-50, 200)[cmd]
    nominal_a = {i: 900 * i for i in range(1, 193)}
    nominal_b = {j: 400 * j + origin for j in range(1, 433)}
    lower_a = {i: t - 36 for i, t in nominal_a.items()}
    lower_b = {j: t - 16 for j, t in nominal_b.items()}
    date_a = lower_a.copy()
    date_b = lower_b.copy()
    for i, j in a:
        date_b[j] = max(lower_b[j], lower_a[i] + 1)
    for i, j in b:
        date_a[i] = max(lower_a[i], lower_b[j] + 1)
    assert all(date_a[i] < date_b[j] for i, j in a)
    assert all(date_b[j] < date_a[i] for i, j in b)
    for times, base, err in ((date_a, nominal_a, 36), (date_b, nominal_b, 16)):
        assert all(abs(t - base[j]) <= err for j, t in times.items())
        assert all(times[i] < times[i + 1] for i in range(1, len(times)))


def repeated():
    data = read(
        "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    for key, rows, _ in data:
        assert len(rows) == 2080 and rows[:1040] == rows[1040:]
        a, b = ticks(join(rows), key[0], (19, 40))
        assert counts(join(rows[:1040]))[::7] == (96, 216)
        # Every second-period tick has a predecessor on the other book.
        assert {j for i, j in a if j > 216} == set(range(217, 433))
        assert {i for i, j in b if i > 96} == set(range(97, 193))

        def phase(c):
            return 9 * c[0] - 4 * c[1]

        cmd = key[3]
        calibrated(a, b, cmd)
        low, high, _, _ = interval(a, b)
        assert (low, high) == ((Q(33, 74), Q(63, 142)), (Q(4, 9), Q(4, 9)))[cmd]
        left = max(map(phase, a))
        right = min(map(phase, b))
        assert (left, right) == ((0, -1), (2, 2))[cmd]
        # Even holding both receipt phases modulo three fixed, opposite
        # strict inequalities require the same nominal time difference.
        x, y = (((131, 295), (95, 214)), ((122, 274), (2, 4)))[cmd]
        assert x in a and y in b and phase(x) == phase(y)
        assert all((i - j) % 3 == 0 for i, j in zip(x, y, strict=True))
        assert Q(left - right, 26) == (Q(1, 26), Q(0))[cmd]
        assert all(9 * i - 4 * j < Q(left + right, 2) + Q(13, 25) for i, j in a)
        assert all(9 * i - 4 * j > Q(left + right, 2) - Q(13, 25) for i, j in b)
        print(
            "long",
            key[0],
            cmd,
            "affine ratio limits",
            low,
            high,
            "phase limits",
            left,
            right,
        )


def check():
    profiles = read(
        "profiles.json.gz",
        "736c97c4d50f1e9c6e119c0782b4c66e33802838058fd51a2dcf15254ce3c333",
    )
    split(profiles)
    repeated()
    fitted(profiles)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()

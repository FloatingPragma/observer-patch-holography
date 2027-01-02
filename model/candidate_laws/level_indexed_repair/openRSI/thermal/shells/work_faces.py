"""Exact job, area and angle checks on the archived 1477 work comparisons."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "third_grant.py"))
READERS = (2285, 1993, 1598, 900)


def words(blocks, u):
    return b"".join(bytes.fromhex(dict(block).get(u, "")) for block in blocks)


def job(block, u, v, links, rev):
    # One direct challenge per private site, on separate restored copies.
    book = words(block, u)
    if not book:
        return 0
    mark, door = divmod(book[0], 8)
    assert door < 3 and links[u][door] == v
    slot = sorted(links[v], reverse=rev).index(u)
    assert words(block, v)[0] == 8 * mark + 3 + slot
    return 1


def heard(blocks, u):
    book = words(blocks, u)
    assert not book or book[0] % 8 >= 3
    return int(bool(book))


def records():
    raw = decompress((HERE / "outside_work.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == LAB["DIGEST"]
    _, links, *_ = LAB["LAB"]["A"]["load"]()
    programs = LAB["LAB"]["PROGRAMS"]
    assert programs[:2] == (((1852,),), ((1350,),))
    assert len(programs) == 7
    panels = json.loads(raw)
    assert [rev for rev, _ in panels] == [False, True]
    for rev, rows in panels:
        groups = [rows[i : i + 7] for i in range(0, len(rows), 7)]
        # Match copies by acquisition order. Withhold private grant labels.
        source = [
            (
                job(g[1][1][-1:], 1350, 1471, links, rev),
                job(g[0][1][-1:], 1852, 1719, links, rev),
            )
            for g in groups
        ]
        assert set(source) == {(0, 0), (1, 0), (0, 1), (1, 1)}
        for i in range(2, 6):
            assert sum(map(len, programs[i])) == 3
            alternate = int(programs[i][0][0] == 1854)
            sample = {}
            for (y, z), group in zip(source, groups, strict=True):
                blocks = group[i][1][-(len(programs[i]) + 1) :]
                signs = tuple(heard(blocks, u) for u in READERS)
                assert signs == (0, 1, y, z)
                for u, payer, n in (
                    (1993, 1854 if alternate else 2136, 1),
                    (1598, 1475, y),
                    (900, 809, z),
                ):
                    slots = sorted(links[u], reverse=rev)
                    assert [
                        slots[w % 8 - 3] for w in words(blocks, u) if w % 8 >= 3
                    ] == [payer] * n
                assert not any(heard(blocks[:-1], u) for u in READERS[2:])
                assert heard(blocks, 1721) == alternate
                paid = [
                    sum(byte % 8 < 3 for _, w in block for byte in bytes.fromhex(w))
                    for block in blocks
                ]
                assert paid[-1] == 2 * y + 6 * z
                assert sum(paid) == 87 + 2 * alternate + 4 * y + 246 * z
                sample[y, z] = signs
            yield tuple(sample[k] for k in ((0, 0), (1, 0), (0, 1), (1, 1)))


def geometry(sample, weights):
    # Only listener reports and matched enrollment enter the geometry.
    o, i, j, k = zip(*sample, strict=True)

    def diff(u, v):
        return tuple(a - b for a, b in zip(u, v, strict=True))

    def dot(u, v):
        return sum(w * a * b for w, a, b in zip(weights, u, v, strict=True))

    edge, jo, ji = diff(k, j), diff(o, j), diff(i, j)
    r = dot(edge, edge)
    x, y, z = dot(jo, jo), dot(ji, ji), dot(jo, ji)
    u, w = dot(edge, jo), dot(edge, ji)
    g, h = r * x - u * u, r * y - w * w
    v = r * (x * y - z * z) - u * u * y - w * w * x + 2 * u * w * z
    return r, g, h, v, r * z - u * w


def forecast(weights):
    a, b, c, d = weights
    r = b + c
    return r, b * c + r * d, b * c + r * a, (a + d) * b * c + r * a * d, -b * c


def check():
    samples = list(records())
    assert len(samples) == 8 and len(set(samples)) == 1
    n = 14
    count = 0
    for i, j, k in combinations_with_replacement(range(n + 1), 3):
        counts = (i, j - i, k - j, n - k)
        a, b, c, d = (F(m, n) for m in counts)
        weights = a, b, c, d
        r, g, h, v, dot = forecast(weights)
        assert geometry(samples[0], weights) == (r, g, h, v, dot)
        assert h - g == r * (1 - b - c - 2 * d)
        assert (1 - r) * g == v + r * d * d and (1 - r) * h == v + r * a * a
        assert g * h - dot * dot == r * v
        if counts in ((4, 6, 2, 2), (5, 4, 4, 1)):
            assert r == F(4, 7) and v == F(17, 343)
            print(
                counts,
                "W",
                b + c + 2 * d,
                "196(g,h)",
                196 * g,
                196 * h,
                "cos²",
                dot**2 / (g * h),
            )
        count += 1
    assert count == 680
    print("Two priorities, four routes, 680 enrollments. Rechecking signed contacts.")
    LAB["check"]()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

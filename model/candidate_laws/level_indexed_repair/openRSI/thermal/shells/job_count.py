"""Compare a local work assay, a four-listener survey and a later receipt count."""

from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import isclose, log, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RUN = run_path(str(HERE / "acquire_job_count.py"))
FACES = run_path(str(HERE / "work_faces.py"))
EXP = RUN["EXP"]
DIGEST = "8dd419b6b63bc7848e5ea20967211097c96e5a4ed9ab196171b236d1401a5fe6"


def archive(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def receipts(blocks, u, links, rev):
    slots = sorted((v for v in links[u] if v in links), reverse=rev)
    return [slots[w % 8 - 3] for w in FACES["words"](blocks, u) if w % 8 >= 3]


def records():
    assert sha256((HERE / "JOB_COUNT_PLAN.md").read_bytes()).hexdigest() == RUN["PLAN"]
    lab = EXP["LAB"]
    _, links, hand, _, loads, _, stored = lab["A"]["load"]()
    prior = archive("outside_work.json.gz", EXP["DIGEST"])
    data = archive("job_count.json.gz", DIGEST)
    assert RUN["LOADS"] == ((9,), (10,), (11,), (3, 7))
    trials = []
    for (rev, original), (flag, old), (priority, panel) in zip(
        stored, prior, data, strict=True
    ):
        assert rev == priority == flag
        start = EXP["A"]["start"](links, hand, loads, original, "low", False)
        assert [i for i, _ in panel] == [
            7 * g + m for g in range(4) for m in range(2, 6)
        ]
        for i, branches in panel:
            group, mode = divmod(i, 7)
            # Two separate challenges determine work. No private labels in the reader.
            y = FACES["job"](old[group * 7 + 1][1][-1:], 1350, 1471, links, rev)
            z = FACES["job"](old[group * 7][1][-1:], 1852, 1719, links, rev)
            arm, pre = old[i]
            batches = (
                ([arm] if arm else []) + list(lab["PROGRAMS"][mode]) + [(1354, 720)]
            )
            d, e = (x.copy() for x in start)
            for grants, rows in zip(batches, pre, strict=True):
                EXP["block"](links, rev, d, e, grants, rows)
            survey = pre[int(bool(arm)) :]
            bits = tuple(FACES["heard"](survey, u) for u in FACES["READERS"])
            assert bits == (0, 1, y, z)
            plans = []
            for amounts, blocks in zip(RUN["LOADS"], branches, strict=True):
                doors, vacant = d.copy(), e.copy()
                for n, rows in zip(amounts, blocks, strict=True):
                    EXP["block"](links, rev, doors, vacant, (1475,) * n, rows)
                books = {
                    u: receipts(blocks, u, links, rev)
                    for u in (1993, 2281, 2138, 2136, 1854)
                }
                k = len(books[1993])
                expected = y * z if mode != 5 else z
                assert k == (expected if sum(amounts) == 9 else y + z)
                far = (len(books[2281]), len(books[2138]))
                if mode == 5:
                    assert far == (0, 1 if sum(amounts) > 9 else y)
                else:
                    assert far == (int(k > 0), int(k == 2))
                if sum(amounts) == 10:
                    assert books[1993] == [1852] * z + [1854] * y
                    pair = tuple(books[u].count(1993) for u in (2136, 1854))
                    assert pair == (int(k > 0), int(k == 2))
                    plans.append((k, far, pair, FACES["words"](blocks, 1993)))
            assert plans[0] == plans[1]
            trials.append((rev, mode, (y, z), bits, *plans[0]))
    assert len(trials) == 32
    assert {(rev, m, b) for rev, m, b, *_ in trials} == set(
        product((False, True), range(2, 6), product(range(2), repeat=2))
    )
    for rev, m in product((False, True), range(2, 6)):
        row = sorted((t for t in trials if t[:2] == (rev, m)), key=lambda t: t[2][::-1])
        assert len({t[-1] for t in row}) == 4
        assert len({t[4] for t in row}) == 3
        assert len({t[5] for t in row}) == (1 if m == 5 else 3)
        assert sum(t[5] == t[6] for t in row) == (4 if m != 5 else 0)
    print(
        "128 recorded branches. Job count at ten correct for 32/32. Remote pair agrees on 24/32."
    )
    return row


def entropy(p):
    return -sum(x * log(x) for x in p if x)


def evaluate(row, t0, u, x, y):
    r = 0.5 + u
    weights = ((1 - r - x) / 2, (r + y) / 2, (r - y) / 2, (1 - r + x) / 2)
    assert min(weights) > 0
    # Four earlier reports provide the entire area calculation.
    sample = [t[3] for t in row]
    edge, g, h, v, _ = FACES["geometry"](sample, weights)
    side = 0
    for i in (2, 3):
        p = sum(w * bits[i] for w, bits in zip(weights, sample, strict=True))
        side += sqrt(p * (1 - p)) / 2
    ai, ao = sqrt(h) / 2, sqrt(g) / 2
    vol = sqrt(v) / 6
    t = (1 - (1 - t0**3) / (24 * vol)) ** (1 / 3)
    assert 0 < t < 1 and isclose((1 - t**3) * vol, (1 - t0**3) / 24)
    plus = (1 + t * t) * ai + (1 - t * t) * (ao + side)
    minus = (1 + t * t) * ao + (1 - t * t) * (ai + side)

    # Read the two direct contacts, the count, and the signed book separately.
    def reading(fn):
        freq = {}
        for w, event in zip(weights, row, strict=True):
            k = fn(event)
            freq[k] = freq.get(k, 0) + w
        return entropy(freq.values())

    one = reading(lambda t: t[6][0])
    two = reading(lambda t: t[6][1])
    count = reading(lambda t: t[4])
    assert isclose(count, reading(lambda t: t[6]))
    assert isclose(reading(lambda t: t[7]), entropy(weights))
    assert isclose(t * t * edge * x, -2 * (plus - minus) * (ai + ao), abs_tol=1e-13)
    return plus + minus, plus - minus, one + two, two - one, count, entropy(weights)


def objectives(row, t0, u=0, x=0, y=0):
    area, _, pair, _, count, _ = evaluate(row, t0, u, x, y)
    return pair + sqrt(3) * log(3) * area, count + sqrt(3) * log(2) * area


def coefficients(t):
    mu = 2 * (1 - t**3) / (3 * t)
    delta = mu - (1 - t * t) / 2
    common = (sqrt(3) * 2 * mu - 4 / 3, sqrt(3) * delta - 1 / 3, sqrt(3) * delta - 1)
    return tuple(
        tuple(c * log(n) - cost for c, cost in zip(common, penalty, strict=True))
        for n, penalty in ((3, (4 / 3, 4 / 3, 0)), (2, (2, 1, 0)))
    )


def check():
    row = records()
    for t in (0.5, 0.75, 0.9, 0.99):
        f = objectives(row, t)
        coeff = coefficients(t)
        for i, j, k in product((-1, 0, 1), repeat=3):
            if (i, j, k) == (0, 0, 0):
                continue
            d = 0.0001
            pos = evaluate(row, t, i * d, j * d, k * d)
            neg = evaluate(row, t, -i * d, -j * d, -k * d)
            slopes = (
                i / sqrt(3),
                -t * t * j / sqrt(3),
                -i * log(3),
                j * log(3),
                -i * log(2),
                0,
            )
            for a, b, c in zip(pos, neg, slopes, strict=True):
                assert abs((a - b) / (2 * d) - c) < 2e-6
            fp = objectives(row, t, i * d, j * d, k * d)
            fm = objectives(row, t, -i * d, -j * d, -k * d)
            for a, b, c, (cu, cx, cy) in zip(fp, fm, f, coeff, strict=True):
                assert (
                    abs(
                        (a + b - 2 * c) / (2 * d * d)
                        - (cu * i * i + cx * j * j + cy * k * k)
                    )
                    < 1e-5
                )
        if t >= 0.75:
            assert max(max(q) for q in coeff) < 0
        else:
            assert min(q[2] for q in coeff) > 0
        # A strictly interior enrollment beats both local optima.
        if t == 0.75:
            other = objectives(row, t, 0.4)
            assert all(a > b for a, b in zip(other, f, strict=True))
            print("At cut", t, "reference", f, "remote enrollment", other)
    print("Slopes and curvatures checked in 26 directions at four cuts.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

"""Read one F and P history. Use only measured straight-writer responses."""

from collections import Counter
from fractions import Fraction
from functools import cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "meter.py"))
B = run_path(str(HERE / "forecast.py"))
ORBIT = run_path(str(HERE.parent / "read.py"))
T = run_path(str(HERE.parents[2] / "choice/trine/quarter/terminal/predict/read.py"))
A = T["TERMINAL"]
DIGESTS = {
    "books": "529d8abe5a77caa5ba10ad0486cdf199ab01bbcff1d1576206fb73bbe6632586",
    "slow": "db7d21a556fe405f04f0cb73dfac529f96a5664458539562ab9fbb84de572b21",
}
AXES = {"zero": 0, "home": 1, "one": 4, "two": 2, "three": 7, "four": 1, "leaf": 7}
SLOW = ((2, 6, 4, 3, 7), (2, 6, 4, 7, 3), (2, 4, 4, 3, 5), (2, 4, 4, 5, 3))


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def tickets(codes, orientations, toggles):
    assert sorted(orientations) == [0, 3, 5, 6]
    return tuple(
        (v, d ^ int(t))
        for v, t in zip(codes, toggles, strict=True)
        for d in orientations
    )


def opposite(pool):
    return tuple((v, d ^ 1) for v, d in pool)


def prepare(lab, key, chart, exterior, stats):
    p, h, d, s, x, f, y = lab["sites"]
    run = lab["runs"][key]
    name = key[2:]
    r, lag, orient, code, pay = M["read"](
        bytes.fromhex(run["words"][str(f)]), chart[f][0], y
    )
    assert tuple(
        (chart[f][0].index(p) in g, chart[f][0].index(d) in g) for g in pay[:104]
    ) == ORBIT["payees"](run["words"], chart, lab["sites"])
    slow = name.startswith("slow")
    if slow:
        k = int(name[-1])
        early = (8, 0, k, 3 - k)
    else:
        early = M["SETTINGS"][name][:2]
    signs = B["audit"](lab["sites"], chart, run, pay, early, exterior, stats)
    indices = [r + 20 + 9 * j for j in range(8)]
    raw = tuple(map(code, indices))
    codes = (code(r + 24), *raw[1:])
    if raw != codes:
        assert (slow or name == "four") and raw[0] in (3, 5) and codes[0] == 1
        stats["initial", slow, raw[0]] += 1
    if name == "zero":
        signs = (0,) * 8
    out = {name: tickets(codes, orient, signs)}
    if name == "home":
        assert tuple(v & 1 for v in codes) == signs
        periodic = [code(r + j % 4) & 1 for j in range(8)]
        out["periodic"] = tickets(codes, orient, periodic)
    if name in ("two", "zero"):
        # A second, retrospective reading of the very same stop.
        g = indices[5 if name == "two" else 3] + 2
        tt = (*range(g - 22, g - 5, 2), *range(g - 5, g + 8, 2))
        out["T"] = tickets(map(code, tt), orient, (1 - (code(j - 3) & 1) for j in tt))
        stats["T"] += 1
    if name == "free":
        # Four origins of the period, entirely before any grant.
        w = tuple(code(j) & 1 for j in indices)
        assert w == w[:4] * 2 and sum(w) == 4
        assert all(w[i] + w[i + 2] == 1 for i in range(6))
        assert [
            sum((2 * w[i] - 1) * (2 * w[i + j] - 1) for i in range(4)) for j in range(3)
        ] == [4, 0, -4]
    return out


def detector(lab, sources):
    outside = A["exterior"](lab)
    root, _, end, _ = A["audit"](lab, outside)

    @cache
    def records(v, d, s):
        pages = lab["records"][f"{v}{d}0{s}"]
        result = A["R"]["observe"](bytes.fromhex(pages[str(root)]))
        hit = A["observe"](bytes.fromhex(pages[str(end)])) == 5
        return tuple(pages[i] for i in outside), result, hit

    def row(pool):
        return tuple(sum(records(v, d, s)[1] == 1 for v, d in pool) for s in range(8))

    def clicks(pool):
        return sum(records(v, d, 7)[2] for v, d in pool)

    def exterior(pool, s):
        return Counter(records(v, d, s)[0] for v, d in pool)

    ref = sources["zero"]
    rows = {}
    for name, pool in sources.items():
        pos = row(pool)
        assert all(
            a + b == len(pool) for a, b in zip(pos, row(opposite(pool)), strict=True)
        )
        rows[name] = tuple(pos[s] for s in (0, 1, 2, 4, 7))
        for s in range(8):
            common = exterior(ref + opposite(ref), s)
            observed = exterior(pool + opposite(pool), s)
            assert observed == Counter(
                {k: n * (len(pool) // 32) for k, n in common.items()}
            )
        assert 4 * clicks(pool) == pos[7]
    assert rows["periodic"][:2] == (16, 24) and rows["free"][:2] == (8, 24)
    assert [
        clicks(sources[n]) for n in ("home", "one", "two", "three", "four", "leaf")
    ] == [5, 2, 5, 8, 5, 8]
    for k, expected in enumerate(SLOW):
        name = f"slow{k}"
        assert rows[name] == tuple(n * 4 for n in expected)
        assert clicks(sources[name]) == expected[-1]
        assert sum(rows[name][:3]) == (48 if k < 2 else 40)
    for s in range(8):
        a, b = (sources[n] for n in ("slow0", "slow1"))
        for transform in (tuple, opposite):
            assert (exterior(transform(a), s) == exterior(transform(b), s)) == (
                s not in (4, 7)
            )
    # Predict T from Z,L,M products and two calibration fractions at N.
    training = {}
    for axis, name in ((0, "zero"), (2, "two"), (7, "three"), ("T", "T")):
        pool = sources[name]
        training[axis] = tuple(
            Fraction(2 * rows[name][s], len(pool)) - 1 for s in (0, 1, 3)
        )
    n = sources["three"]
    cal = tuple(Fraction(clicks(t), len(t)) for t in (n, opposite(n)))
    forecast = T["predict"](training, cal)
    assert (
        forecast
        == tuple(
            Fraction(clicks(t), len(t)) for t in (sources["T"], opposite(sources["T"]))
        )
        == (Fraction(1, 64), Fraction(15, 64))
    )
    return root, end


def check():
    replay = run_path(str(HERE / "verify.py"))["replay"]
    stats = Counter()
    sources = {}
    old = archive(
        HERE.parents[1] / "books.json.gz",
        run_path(str(HERE.parents[1] / "read.py"))["DIGEST"],
    )
    for panel, digest in DIGESTS.items():
        for lab, base in zip(
            archive(HERE / (panel + ".json.gz"), digest), old, strict=True
        ):
            sites = lab["sites"]
            p, h, d, s, x, f, y = sites
            assert sites == base["sites"]
            chart = {int(i): ch for i, ch in lab["chart"].items()}
            assert base["chart"][str(d)] == chart[d]
            exterior = B["background"](
                bytes.fromhex(base["runs"]["free"]["words"][str(d)]), chart, d, f
            )
            qs, settings = (
                (range(8), M["SETTINGS"])
                if panel == "books"
                else ((0, 7), tuple(f"slow{k}" for k in range(4)))
            )
            assert set(lab["runs"]) == {
                f"{z}{q}{s}" for z, q, s in product(range(2), qs, settings)
            }
            for key in lab["runs"]:
                stats["payments"] += replay(lab, chart, key)
                for name, pool in prepare(lab, key, chart, exterior, stats).items():
                    counts = Counter(pool)
                    if name in sources:
                        assert Counter(sources[name]) == counts
                    else:
                        sources[name] = pool
    assert (stats["X"], stats["Y"], stats["alias"], stats["omitted"]) == (
        64,
        1024,
        24,
        128,
    )
    for slow in (False, True):
        assert (stats["initial", slow, 3], stats["initial", slow, 5], stats["T"]) == (
            8,
            4,
            64,
        )
    # Only here consult the former enrollment tables, for comparison.
    for name, axis in (AXES | {"T": "T"}).items():
        assert Counter(sources[name]) == Counter(A["Q"]["enroll"](axis))
        assert Counter(opposite(sources[name])) == Counter(A["Q"]["enroll"](axis, True))
    mounts = tuple(detector(lab, sources) for lab in A["archive"]())
    return stats, mounts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())

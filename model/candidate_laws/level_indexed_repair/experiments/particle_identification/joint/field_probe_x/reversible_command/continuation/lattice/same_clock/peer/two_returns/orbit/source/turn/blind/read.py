"""A masked local measurement, a budget bound and a second observer's reply dates."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "wheel.py"))
V = run_path(str(HERE / "verify.py"))
SOURCE = run_path(str(HERE.parents[1] / "read.py"))
REFERENCE = run_path(str(HERE.parents[1] / "disturbed" / "single.py"))
DIGESTS = {
    "books": "1fe2cd9685fe12764fe490dfc8d61a0cdbda2b10f70e2011b06563ca8a085f6d",
    "edge": "10221e3dcb5c5f52a8222f1029403d67bfaa94aa84122d7bce52d3a47ae2b9bc",
    "offset": "2160acf4b81c2bb5f1c8674923f9e6d8c07963b2c8f07f034fc0a6f5354ed647",
}
NAMES = ("U30", "W43", *(f"A{n}{k}" for n in (3, 4) for k in range(4)))


def receipts(run, p):
    word = bytes.fromhex(run["words"][str(p)])
    return [tuple(g) for incoming, g in groupby(word, lambda v: v >= 3) if incoming]


def table(chart, p, s, x, deposits):
    """Build a map before looking at any answers. Start after ordinary intake 48."""
    states, step = W["cycle"](chart, p, s, x, 1)
    index = {}
    for a, (q, r, i, k) in states.items():
        z = q + deposits, r, i, k
        counts = []
        for _ in range(13):
            z, (paid, _, _) = step(z)
            counts.append(2 + paid)
        assert z == states[(a + deposits + 13) % 8]
        index[tuple(counts)] = a
    assert len(index) == 8
    # The declared slow grants end on this cycle before the comparison.
    for n in (3, 4):
        for k in range(4):
            z = (0, 0, 0, 0)
            for t in range(1, 49):
                z = step(z)[0]
                if t == 22:
                    q, r, i, j = z
                    z = q + k, r + n - k, i, j
            assert z == states[(k + 3 * (n - k)) % 8]
    return index


def decode(index, counts):
    """Only thirteen sizes, plus the known mounting. No choice of branch label."""
    if tuple(counts) not in index:
        raise ValueError("No calibrated response")
    return index[tuple(counts)]


def dates(q0, a, slow, reference):
    return tuple(q for q in range(73, 89) if (q + a + slow - reference - q0) % 8 == 0)


def observe(lab, base, panel, stats, traces):
    p, h, d, s, x, f, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    assert lab["sites"] == base["sites"]
    assert all(chart[u] == base["chart"][str(u)] for u in lab["sites"])
    sizes = ((26,) if p == 662994 else (26, 27)) if panel == "offset" else (24, 25)
    names = ("B30", "B43") if panel == "edge" else NAMES
    assert set(lab["runs"]) == {f"{name}-{size}" for name in names for size in sizes}
    result = {}
    for size in sizes:
        shares = Counter(chart[p][0][j % 3] for j in range(size))
        slow, ref = shares[s], shares[h]
        assert shares[f] == (8 if size == 24 else 9)
        index = table(chart, p, s, x, slow)
        for name in names:
            key = f"{name}-{size}"
            run = lab["runs"][key]
            groups = receipts(run, p)
            if name in ("U30", "W43"):
                passive = receipts(base["runs"][name], p)
                assert groups[:48] == passive[:48]
                if p == 662994:
                    assert tuple(len(g) - 1 for g in passive[30:102]) == tuple(
                        map(int, "12112111" * 9)
                    )
            measured = tuple(map(len, groups[48:61]))
            learned = SOURCE["B"]["learned"]
            (q0,) = learned(run, p, h, chart, 9, 16)
            a = decode(index, measured) if measured in index else None
            prediction = dates(q0, a, slow, ref) if a is not None else ()
            # Now unblind the grants, senders and H's withheld answers.
            n, k = map(int, name[1:])
            shift = (3 * n - 2 * k) % 8
            assert len(groups) >= 104
            assert all(g.count(3 + chart[p][1].index(h)) == 1 for g in groups[:104])

            def labelled(v):
                return tuple(g.count(3 + chart[p][1].index(v)) for g in groups[48:61])

            assert index[tuple(2 + b for b in labelled(s))] == shift
            misses = tuple(i for i, b in enumerate(labelled(f), 1) if not b)
            actual = learned(run, p, h, chart, 73, 88)
            assert actual == dates(q0, shift, slow, ref)
            assert len(actual) == 2
            if size == 24 and panel == "edge" and ((p == 662994) == (name == "B30")):
                assert misses == (13,) and prediction != actual
                assert a == (6 if p == 662994 else None)
                stats["hidden" if a == 6 else "invalid"] += 1
            else:
                assert not misses and a == shift and prediction == actual
                stats[panel, size] += 2
                if ref == 9:
                    assert set(dates(q0, a, slow, 0)).isdisjoint(actual)
                    stats["missed if H omitted"] += 2
            paid, route = V["replay"](lab, chart, key)
            stats[panel] += paid
            assert tuple(q for q in route if q <= 88) == actual
            if size >= 25:
                wheel = W["wheel"](chart, p, s, x, 1)
                # Test every later indication and the particular ones carrying X.
                for t in range(62, 81):
                    paid_p, returned, _ = wheel[(t - 1 + a + slow) % 8]
                    assert (3 + chart[p][1].index(s) in groups[t - 1]) == paid_p
                    q = t + 1 + ref
                    if 73 <= q <= 89:
                        assert returned == (q in route)
                        if returned:
                            assert paid_p and route[q][0] == t
                stats["traced"] += len(actual)
                traces[p, name, size] = route
            result[p, name, size] = (measured, q0, actual)
    return result


def check():
    stats = Counter()
    base = SOURCE["archive"](REFERENCE["HERE"] / "single.json.gz", REFERENCE["DIGEST"])
    assert [lab["sites"][0] for lab in base] == [662994, 1728332]
    results, traces = {}, {}
    for panel, digest in DIGESTS.items():
        labs = SOURCE["archive"](HERE / f"{panel}.json.gz", digest)
        for lab, earlier in zip(labs, base, strict=True):
            results.update(observe(lab, earlier, panel, stats, traces))
    for p, first in ((662994, 25), (1728332, 26)):
        for name in NAMES:
            before, q0, r = results[p, name, first]
            after, early, t = results[p, name, first + 1]
            assert (before, q0) == (after, early)
            assert {(i + 1) % 8 for i in r} == {i % 8 for i in t}
            # Follow the actual same X receipts even if one leaves the window.
            for q in r:
                assert traces[p, name, first][q] == traces[p, name, first + 1][q + 1]
                stats["matched X"] += 1
                stats["crossed"] += q == 88
            stats["matched P"] += 1
    for size in (24, 25):
        u, _, ru = results[662994, "B30", size]
        w, _, rw = results[662994, "B43", size]
        assert (u == w) == (size == 24) and ru != rw
    return stats, results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(dict(check()[0]))

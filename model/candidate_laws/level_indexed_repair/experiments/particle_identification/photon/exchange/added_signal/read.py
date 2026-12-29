"""Read closed counters and compare one added issue with the linear-optical predictions."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DECODE = run_path(str(HERE.parent / "read.py"))["decode"]
METERS = (1301, 1311, 1291)
CLOSERS = (1394, 1308, 1294)


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        raw = json.load(f)
    assert raw["settings"] == [[42, 0], [13, 0], [0, 0], [2, 1]]
    near = {int(u): v for u, v in raw["doors"].items()}
    counts, paid = {}, {}
    for key, row in raw["cases"].items():
        word, n, b, late = map(int, key.split("/"))
        p, _, _ = DECODE(row["before"], near, 653)
        science, exits, od = DECODE(row["science"], near, 653)
        closed, final, _ = DECODE(row["closed"], near, 653)
        assert exits == final and len(exits) == n + b
        assert all(row["science"][s].startswith(k) for s, k in row["before"].items())
        assert all(row["closed"][s].startswith(k) for s, k in row["science"].items())
        assert [item[1] for item in p.get(1676, ())] == [1679] * n
        if not late:
            prefix = science.get(1676, [])[: n + b]
            assert all(x[0] for x in prefix)
            assert [x[1] for x in prefix] == [1679] * n + [1689] * b
        meter = Counter(e["gate"] for e in exits)
        assert set(meter) <= set(METERS)
        for det, closer in zip(METERS, CLOSERS, strict=True):
            prefix = science.get(det, [])
            end = closed[det][len(prefix) :]
            assert len(end) == 1 and end[0][:3] == (True, closer, 0)
            assert sum((not x[0]) and x[1] == 1306 for x in prefix) == meter[det]
        counts[word, n, b, late] = tuple(meter[d] for d in METERS)
        paid[word, n, b, late] = od
    assert len(counts) == 28
    values = {}
    for n, b in ((0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (2, 1)):
        hist = Counter(counts[w, n, b, 0] for w, _ in raw["settings"])
        values[n, b] = hist
        print(f"{n} reference + {b} signal: {dict(hist)}")
    singles = {(1, 0, 0): 2, (0, 1, 0): 2}
    twins = {(2, 0, 0): 1, (1, 1, 0): 2, (0, 2, 0): 1}
    assert values[0, 0] == {(0, 0, 0): 4}
    assert (
        values[1, 0] == values[0, 1] == singles
        and values[1, 1] == values[2, 0] == twins
    )
    assert values[2, 1] == {(2, 1, 0): 1, (1, 2, 0): 1, (1, 1, 1): 2}
    for w, _ in raw["settings"]:
        twin = raw["cases"][f"{w}/2/0/0"]["science"]
        late = raw["cases"][f"{w}/2/1/1"]["science"]
        assert all(late[s].startswith(prefix) for s, prefix in twin.items())
        for n in (0, 1, 2):
            assert paid[w, n, 0, 0] <= paid[w, n, 1, 0]
        assert paid[w, 2, 1, 1] == paid[w, 2, 1, 0]
    # Normalize the balanced output polynomial (c+d)^2(c-d)/4 on Fock kets.
    # The squared polynomial coefficients are all 1; Fock-norm factors are
    # k! (3-k)! /16. Partial overlap mixes matched and distinguishable outputs.
    from math import factorial, comb

    matched = [Q(factorial(k) * factorial(3 - k), 16) for k in range(4)]
    distinguishable = [Q(comb(3, k), 8) for k in range(4)]
    reference = [Q(1, 4), Q(1, 2), Q(1, 4)]
    assert matched == [Q(3, 8), Q(1, 8), Q(1, 8), Q(3, 8)]
    assert sum(matched) == sum(distinguishable) == sum(reference) == 1

    def quiet(ps, eta):
        return sum(p * (1 - eta) ** k for k, p in enumerate(ps))

    # Both sides are degree three in efficiency and affine in the overlap.
    for e in (Q(0), Q(1, 3), Q(2, 3), Q(1)):
        for overlap in (0, 1):
            ps = matched if overlap else distinguishable
            assert quiet(ps, e) - quiet(reference, e) == e * (1 - e / 2) / 2 * (
                overlap * e - (1 - e / 2)
            )
    print(
        "Held dark probability 0 vs 1/4 before the added signal at both primary counters; "
        "third-port mean 1/2 vs 0 on the two separate preparations."
    )


if __name__ == "__main__":
    assert __debug__
    main()

"""Bound the clock comparison by the paid tickets, allowing every optical travel time to vary."""

from fractions import Fraction
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
WITNESS = (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(1, 8))


def ordered_clock_bounds(measure):
    """Eliminate the affine origin from all strict E-before-C and C-before-E relations."""
    _, signal, marks, order = measure
    e, c = signal["request"][0][0], signal["request"][1][0]
    numbered = {n: i for i, n in enumerate(marks[e], 1)}
    before = {}
    after = {}
    seq = tuple(TopologicalSorter(order).static_order())
    for n in seq:
        before[n] = max([numbered.get(n, 0), *(before[p] for p in order[n])])
    sentinel = len(numbered) + 1
    for n in reversed(seq):
        after[n] = min(after.get(n, sentinel), numbered.get(n, sentinel))
        for p in order[n]:
            after[p] = min(after[n], after.get(p, sentinel))
    los = [(j, before[n]) for j, n in enumerate(marks[c], 1) if j >= 3 and before[n]]
    his = [
        (k, after[n])
        for k, n in enumerate(marks[c], 1)
        if k >= 3 and after[n] < sentinel
    ]
    low, high = Fraction(0), None
    for j, i in los:
        for k, h in his:
            if j == k:
                assert i < h
            else:
                edge = Fraction(i - h, j - k)
                if j > k:
                    low = max(low, edge)
                elif high is None or edge < high:
                    high = edge
    assert high is None or low < high
    return low, high


def main():
    for file, turns, prog in (("long", 307, "long"), ("paired", 313, "paired")):
        archive = R["M"]["load"](HERE / (file + ".json.gz"))
        assert archive["14"]["trials"] == archive["18"]["trials"]
        for width, p in archive.items():
            cases = (
                p["trials"]["blank"]["continuation"]
                | p["trials"]["direct"]["continuation"]
            )
            for a, b in (("late", "early"), ("vacant", "sham")):
                for program in (prog, "idle"):
                    for k in ("science", "prior", "words", "retired"):
                        assert cases[f"{a}/{program}"][k] == cases[f"{b}/{program}"][k]
            for name, x in cases.items():
                m = R["summary"](x, p["roster"], name, turns)
                if m is None:
                    continue
                assert R["fits"](m, *WITNESS)
                if file == "long":
                    first, second = (m[0][key] for key in ("request", "second"))
                    intervals = [
                        (y - x - 1, y - x + 1)
                        for x, y in zip(first, second, strict=True)
                    ]
                    lower = Fraction(intervals[0][0], intervals[1][1])
                    upper = Fraction(intervals[0][1], intervals[1][0])
                    assert (lower, upper) == (Fraction(299, 301), Fraction(301, 299))
                else:
                    q = (m[0]["reply"][0], m[0]["reply2"][0])
                    assert q in ((4, 304), (10, 310))
                    # Two direct handshake inequalities; no comparison of leg durations.
                    low = Fraction(303 - (q[0] + 1), (303 + 1) - q[0])
                    high = Fraction(q[1] + 1 - 3, q[1] - (3 + 1))
                    lower, upper = ordered_clock_bounds(m)
                    assert low <= lower < 1 < upper <= high
                    occupied = name.split("/")[0] in ("early", "late")
                    expected = (
                        (Fraction(152, 153), Fraction(151, 150))
                        if occupied
                        else (Fraction(149, 150), Fraction(154, 153))
                    )
                    assert (lower, upper) == expected
                    if width == "14" and occupied:
                        for q in (Fraction(4095, 4096), Fraction(4097, 4096)):
                            assert R["fits"](m, *WITNESS, post_rate=q)
                assert Fraction(127, 128) < lower < upper < Fraction(129, 128)
                if width == "14":
                    print(
                        file,
                        name,
                        "C/E period inside open interval",
                        str(lower),
                        str(upper),
                    )
    assert Fraction(152, 153) / Fraction(154, 153) == Fraction(76, 77)
    assert Fraction(151, 150) / Fraction(149, 150) == Fraction(151, 149)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    main()

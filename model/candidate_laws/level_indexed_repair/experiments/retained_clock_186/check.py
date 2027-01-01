"""A single live registration and two retained bits at 186."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "openRSI/switch/transit/intake/dial/returns"
TEST = run_path(str(SOURCE / "check.py"))
CASES = TEST["CASES"]


def latch(mark):
    return 2 * (mark <= 56) + (mark in (55, 59))


def inputs(marks, encode=latch):
    memory = 0
    for i, mark in enumerate(marks, 3):
        yield i, mark, memory
        if i == 10:
            memory = encode(mark)


def nondecreasing(a, b):
    return all(u <= v for u, v in zip(a, b, strict=True))


def audit(traces):
    # The common prefix fixes the two early dates even with unrestricted memory.
    assert set(tuple(m[:3]) for m in traces.values()) == {(25, 25, 33)}
    assert [traces[k][7] for k in CASES] == [55, 58, 57, 59, 56]
    assert [traces[k][10] for k in CASES] == [67, 65, 67, 67, 67]
    # X+Y in R units, using the earlier strict bounds, including the open B endpoints.
    bands = {}
    for key in CASES:
        n, m = TEST["EXPECTED"][key]
        bands[key] = (n + (TEST["EXPECTED"]["low"][1] if key == "B" else m), n + m)
    order = ("5", "14", "B", "A")
    assert [bands[k] for k in order] == [(58, 58), (61, 61), (65, 68), (70, 70)]
    assert all(bands[a][1] < bands[b][0] for a, b in zip(order, order[1:]))
    assert all(traces[k][10] == 67 for k in order)
    assert [latch(traces[k][7]) for k in order] == [0, 1, 2, 3]

    # The attainable example uses the equal-delay assignment checked in TEST.
    targets = {k: [0, 1, 6, 8, 20, 21, 32, 36] + TEST["TAIL"][k] for k in CASES}
    rows = [
        (a, t - 20)
        for k in CASES
        for a, t in zip(inputs(traces[k]), targets[k], strict=True)
    ]
    assert len(rows) == 65
    assert all(t == int(t) for a, t in rows)

    def read(a):
        return F(
            a[0]
            + max([-1000] + [20 * t - b[0] for b, t in rows if nondecreasing(b, a)]),
            20,
        )

    for k in CASES:
        dates = [read(a) for a in inputs(traces[k])]
        assert dates == [t - 20 for t in targets[k]]
        assert all(a < b for a, b in zip(dates, dates[1:]))
    # Drop either bit anywhere in the device. Two required dates now share the same input.
    for mask in (1, 2):
        assert len({(traces[k][10], latch(traces[k][7]) & mask) for k in order}) == 2

    # Swap A and +14 at the sampling credit only, keeping the fitted reader.
    def swapped(m):
        return latch({55: 59, 59: 55}.get(m, m))

    wrong = [read(list(inputs(traces[k], swapped))[10]) for k in ("A", "14")]
    assert wrong == [47, 56]
    return {
        k: [traces[k][7], latch(traces[k][7]), traces[k][10], targets[k][10] - 20]
        for k in CASES
    }


def main():
    # Includes the signed equalities, strict B bounds, expanded delay witness
    # and the independent 172 reconstruction from its three registered payers.
    TEST["main"]()
    pairs = TEST["archive"](
        "pairs.json", "fd6e8cd365c0301022df811c2b5970a2e1d51619da6393420245aec57f95558e"
    )
    trials = [
        audit({k: trial["186-131"][k]["186"] for k in CASES})
        for trial in pairs.values()
    ]
    assert len(trials) == 2 and trials[0] == trials[1]
    print("131 at 10, saved code, 131 at 13, fitted date at 13", trials[0])
    return trials[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()

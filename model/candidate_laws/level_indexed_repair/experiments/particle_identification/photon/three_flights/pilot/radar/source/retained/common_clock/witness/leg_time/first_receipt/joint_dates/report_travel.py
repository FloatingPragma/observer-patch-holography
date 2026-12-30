"""Time a paid report and the science payment back across the same contact."""

from bisect import bisect_left
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GUIDE = run_path(str(HERE / "guide.py"))
DATES = run_path(str(HERE / "guide_means.py"))
A, B = 417, 160


def reported_guide(key, funded, ordinary, original_book):
    books, partners = GUIDE["RELAY"]["L"]["signed"](funded["raw"], False)
    words = {
        u: [v if side == "out" else -v for side, v, _ in book]
        for u, book in books.items()
    }
    index, projected = {}, {}
    for home, raw in funded["raw"].items():
        data = bytes.fromhex(raw)
        added = set(funded["added"].get(home, []))
        keep = [j for j in range(len(data)) if j not in added]
        if keep:
            projected[home] = bytes(data[j] for j in keep).hex()
        for i, j in enumerate(keep):
            index[int(home), i] = (int(home), j)
    assert projected == original_book
    _, _, _, ordinary_clocks, ordinary_legs = ordinary
    clocks = {u: [index[u, i][1] for i in ids] for u, ids in ordinary_clocks.items()}
    legs = [(index[s], index[r], length) for s, r, length in ordinary_legs]
    (report,) = [i for i in funded["added"][str(B)] if words[B][i] == A]
    (accept,) = [j for j in funded["added"][str(A)] if words[A][j] == -B]
    assert partners[A, accept] == (B, report)
    ((issue, receipt, length),) = [
        leg for leg in legs if (leg[0][0], leg[1][0]) == (A, B)
    ]
    assert partners[receipt] == issue

    def marks(home, event):
        assert event not in clocks[home]
        return bisect_left(clocks[home], event)

    start = 13 if key == "-1/4/1/1603" else 12
    assert marks(B, report) == 12 and marks(B, receipt[1]) == 13
    assert marks(A, accept) == start - 1 and marks(A, issue[1]) == start + 1
    seq, pred = GUIDE["CLOCK"]["order"](words)
    tickets = [((B, report), (A, accept), length)]
    outward = [i for i in funded["added"].get(str(A), []) if words[A][i] == B]
    if outward:
        (sent,) = outward
        (received,) = [j for j in funded["added"][str(B)] if words[B][j] == -A]
        assert partners[B, received] == (A, sent)
        tickets.append(((A, sent), (B, received), length))
    return seq, pred, clocks, legs, tickets


def certify(row, gain, wait):
    seq, pred, clocks, legs, tickets = row
    anchor = DATES["Anchor"]
    pins = {
        e: anchor(("launch",), a, b)
        for e, (a, b) in GUIDE["science"](legs, gain, wait).items()
    }
    for u, indices in clocks.items():
        for n, i in enumerate(indices, 1):
            assert (u, i) not in pins
            pins[u, i] = anchor(("pilot", u), Q(n), Q(n))
    for n, (issue, receipt, (lo, hi)) in enumerate(tickets):
        assert issue not in pins and receipt not in pins
        pins[issue] = anchor(("report", n), Q(0), Q(0))
        pins[receipt] = anchor(("report", n), gain * lo, gain * hi)
    constraints = {}
    DATES["extend_constraints"](seq, pred, pins, constraints)
    origins = DATES["dates"](constraints)
    dated = {
        e: (origins[a.origin] + a.lo, origins[a.origin] + a.hi) for e, a in pins.items()
    }
    GUIDE["verify_order"](seq, pred, dated)


def check(path):
    load = GUIDE["SOURCE"]["load"]
    reports = load(path)
    ordinary = {r[0]: r for r in GUIDE["archive"]()}
    originals = load(HERE.parent / "labels.json.gz")
    assert set(reports) == {"-1/4/1/1603", "-1/4/2/189"}
    rows = [
        reported_guide(k, cases["3/1/12/16/160/one"], ordinary[k], originals[k]["3"])
        for k, cases in reports.items()
    ]
    near = [row[-1][0][2][0] for row in rows]
    twins = load(path.with_name("twin_reports.json.gz"))
    assert twins.keys() == reports.keys()
    rows.extend(
        reported_guide(k, cases["3/1"], ordinary[k], originals[k]["3"])
        for k, cases in twins.items()
    )
    assert [len(row[-1]) for row in rows] == [1, 1, 2, 2]
    assert min(1 / (2 * length) for length in near) < Q(615588, 10**6)
    assert sum(near) / 2 > Q(81116, 100000)
    print("Both flights and one full interval at 417 lie inside 160's marks 12 and 14.")
    print("Equal periods and reciprocal work pricing give gain < 0.615588.")
    print("If both offsets transfer, P160 - P417 > 0.81116 times the reciprocal gain.")
    for gain, wait in [(Q(61, 100), Q(1, 200)), (Q(1, 100), Q(49, 100))]:
        for row in rows:
            certify(row, gain, wait)
        assert GUIDE["compare"](gain, Q(1), wait, ordinary.values())
        print(
            f"All sixteen original guides and all four reported books fit gain {gain}, wait {wait}."
        )


if __name__ == "__main__":
    import sys

    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Enable assertions and optionally specify the report archive.")
    check(Path(sys.argv[1]) if sys.argv[1:] else HERE / "mark_reports.json.gz")

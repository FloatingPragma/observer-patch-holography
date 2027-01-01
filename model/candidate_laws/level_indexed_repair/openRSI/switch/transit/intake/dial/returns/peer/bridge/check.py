"""Test two nested returns using an earlier subset of signed payment records."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EARLY = run_path(str(HERE.parent / "early.py"))
PULSE = run_path(str(HERE.parents[3] / "pulse" / "next.py"))
TEST = EARLY["TEST"]

# Sender, credit, receiver, credit, signed multiplicity. Every entry is
# checked against the common past on each purchase where the proof applies.
CERTIFICATE = [
    (46, 149, 71, 102, 1),
    (46, 154, 71, 105, -1),
    (71, 93, 100, 71, 1),
    (71, 101, 46, 149, 1),
    (71, 102, 96, 79, 1),
    (71, 104, 46, 154, -1),
    (71, 105, 96, 81, -1),
    (71, 107, 100, 82, -1),
    (96, 58, 71, 78, -1),
    (96, 69, 71, 93, 1),
    (96, 69, 131, 40, -1),
    (96, 71, 131, 42, -1),
    (96, 75, 71, 101, 1),
    (96, 75, 131, 44, -1),
    (96, 77, 131, 46, -1),
    (96, 79, 71, 104, -1),
    (96, 81, 71, 107, -1),
    (96, 84, 71, 111, 1),
    (100, 58, 71, 78, 1),
    (100, 71, 135, 41, 1),
    (100, 82, 135, 49, -1),
    (100, 84, 71, 111, -1),
    (131, 31, 96, 58, -1),
    (131, 40, 96, 71, -1),
    (131, 42, 170, 33, -1),
    (131, 44, 96, 77, -1),
    (131, 46, 96, 79, -2),
    (131, 46, 170, 35, 1),
    (131, 49, 96, 84, 1),
    (135, 30, 170, 22, -1),
    (135, 30, 174, 17, 1),
    (135, 31, 100, 58, 1),
    (135, 41, 170, 33, 1),
    (135, 48, 170, 38, 1),
    (135, 49, 100, 84, -1),
    (170, 22, 131, 31, -1),
    (170, 35, 215, 18, 1),
    (170, 36, 135, 48, 1),
    (170, 38, 131, 49, 1),
    (174, 17, 135, 31, 1),
    (215, 18, 264, 12, 1),
    (215, 20, 170, 36, 1),
    (264, 12, 215, 20, 1),
]
WEIGHTS = {((u, i), (v, j)): n for u, i, v, j, n in CERTIFICATE}


def arrows(*paths):
    return {edge for path in paths for edge in pairwise(path)}


REFERENCE = arrows(
    [(96, 51), (71, 70), (96, 53)],
    [(96, 51), (131, 28), (96, 53)],
    [(96, 58), (71, 78), (96, 60)],
    [(96, 58), (69, 63), (96, 60)],
    [
        (96, 45),
        (71, 61),
        (96, 46),
        (69, 51),
        (96, 48),
        (131, 25),
        (96, 49),
        (69, 54),
        (96, 51),
    ],
    [(96, 45), (131, 24)],
    [(96, 51), (131, 28)],
)
CALIBRATION = set(WEIGHTS) | REFERENCE


def certify():
    assert len(WEIGHTS) == 43 and sum(map(abs, WEIGHTS.values())) == 44
    events, contacts = Counter(), Counter()
    for (a, b), n in WEIGHTS.items():
        events[b] += n
        events[a] -= n
        contacts[a[0], b[0]] += n
    assert not any(events.values())
    target = {(135, 170): 1, (135, 174): 1, (170, 215): 1, (215, 264): 1, (96, 131): -4}
    assert contacts == Counter(
        {(u, v): x for (a, b), x in target.items() for u, v in ((a, b), (b, a))}
    )


def within(pred, rc, stop, edges):
    past = TEST["R"]["reached"](pred, rc[stop])
    return all(rc[z] in past for edge in edges for z in edge)


def receipt(panel, u, n):
    w, row = panel
    index = n - row["start"][str(u)][0] - 1
    assert index >= 0
    return u, [j for j, (inc, _) in enumerate(w[u]) if inc][index]


def forecast(words, rc):
    # All the input needed after calibration. At the matching payment
    # to 131, which peer gave 96 its 92nd receipt?
    u, i = rc[96, 92]
    inc, v = words[u][i]
    assert inc and v in (69, 131)
    return 3 if v == 131 else 2


def check(key, panel, pred, rc, e):
    w, _ = panel
    assert within(pred, rc, (131, 53), CALIBRATION)
    assert all((131, 53) not in edge for edge in CALIBRATION)
    estimate = forecast(w, rc)
    # Keep the measured report separate from the inferred interval.
    y = receipt(panel, 170, 44)
    x = rc[131, 57]
    reached = TEST["R"]["reached"]
    assert y not in reached(pred, x)
    assert (x in reached(pred, y)) == (estimate == 3)
    assert ((131, x[1] + 1) in pred[y]) == (estimate == 3)
    # Check the matches of the later routes separately.
    (h,) = [i for i in (55, 56) if ((170, 43), (131, i)) in e]
    (j,) = [i for i in (44, 45) if ((135, 56), (170, i)) in e]
    full = arrows(
        [
            (170, 43),
            (135, 54),
            (174, 35),
            (135, 56),
            (170, j),
            (215, 24),
            (264, 16),
            (215, 25),
            (170, 46),
            (131, 58),
        ],
        [(170, 43), (131, h)],
    )
    paths = {
        1: [(131, h), (96, 92), (131, 57)],
        2: [(131, h), (96, 91), (69, 97), (96, 92), (131, 57)],
    }
    (cost,) = [t for t, path in paths.items() if arrows(path) <= e]
    prefix = arrows(paths[cost])
    assert full | prefix <= e and not (full | prefix) & CALIBRATION
    assert within(pred, rc, (131, 57), prefix)
    assert estimate == 4 - cost
    assert (estimate == 3) == (j == 45)
    # The second issue reaches the intake ending at 170[45].
    assert ((131, 57), (170, 45)) in e
    assert ((131, 54), (170, 43)) in e
    assert w[131][rc[131, 57][1] + 1] == (0, 170)
    live = EARLY["MEET"][key]
    EARLY["PEER"]["history"](
        panel,
        EARLY["RAW"]["opening"][key[0]],
        False,
        {(170, 131): live, (186, 5): EARLY["RAW"]["stress"][key]},
    )
    _, reports, marks = live
    assert reports[43] == (57 if estimate == 3 else 54)
    stop = rc[131, 57][1]
    local = (w[131][: stop + 1], tuple(marks[:57]))
    assert marks[h - 2 : h] == [40, 43] and marks[56:58] == [43, 46]
    return estimate, h, local


def main():
    certify()
    applied = {}
    tally = Counter()
    control = Counter()
    for name, w, row, _ in PULSE["records"]():
        key = name.removeprefix("plain/")
        u, i = receipt((w, row), 96, 92)
        control[w[u][i][1], EARLY["MEET"][key][1][43]] += 1
        pred, _, rc, matched = TEST["register"]((w, row))
        back = {event: k for k, event in rc.items()}
        e = {(back[x], back[y]) for x, y in matched}
        tally[WEIGHTS.keys() <= e, REFERENCE <= e] += 1
        if CALIBRATION <= e:
            applied[key] = check(key, (w, row), pred, rc, e)
    assert control == {(69, 57): 83, (69, 54): 27, (131, 57): 60, (71, 57): 28}
    assert tally == {(False, False): 88, (False, True): 100, (True, True): 10}
    assert applied.keys() == {
        f"{arm}/{v}-50" for arm in "AC" for v in (0, 5, 12, 14, 25)
    }
    for arm in "AC":

        def trial(v):
            return applied[f"{arm}/{v}-50"]

        assert trial(0)[2] == trial(12)[2] == trial(25)[2]
        assert trial(5)[2] == trial(14)[2]
        assert [trial(v)[:2] for v in (0, 5, 12, 14, 25)] == [
            (2, 56),
            (2, 55),
            (3, 56),
            (2, 55),
            (2, 56),
        ]
    print("Purchases, complete early calibrations", sum(tally.values()), len(applied))
    print("Predicted return in rounds and local receipt of the earlier reply")
    for k in sorted(applied):
        print(k, *applied[k][:2])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

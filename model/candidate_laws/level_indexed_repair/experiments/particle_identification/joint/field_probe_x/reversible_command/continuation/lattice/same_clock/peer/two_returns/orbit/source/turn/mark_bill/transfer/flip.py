"""Forecast F payments and Y reports on precisely the registered B,C trials."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "check.py"))
TURN = READ["SOURCE"]
REF = run_path(str(HERE.parents[1] / "calibration/modular/joint.py"))
EXTRA = list(range(32, 117, 12))


def count(rows):
    return tuple(rows.count((b, c)) for b in range(2) for c in range(2))


def test(lab):
    p, h, d, s, x, f, y = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    panels = []
    for key, run in sorted(lab["runs"].items()):
        if not key.endswith("1"):
            continue
        readings, extra, reports = READ["clock"](run, chart, p, h, f, Counter())
        assert extra == EXTRA
        initial = readings[24]
        deposits, replies, paid = READ["forecast"](p, *initial, EXTRA, start=24)
        words = run["record"]["words"]
        READ["check_start"](words, chart, lab["sites"], key, initial)
        assert {t: z for t, z in replies.items() if t > 32} == reports
        actual = TURN["reports"](run, chart, p, h, "Y")
        assert {t: k for t, k in actual.items() if t > 24} == {
            t: k for t, (_, k) in replies.items()
        }
        incomes, _ = TURN["at_p"](
            bytes.fromhex(words[str(p)]), chart[p][1], h, s, f, True
        )
        other = READ["intakes"](words, d)
        for i in range(25, 129):
            assert incomes[i - 1][1] == paid[i]
            assert deposits[i] == sum(
                r.count(3 + chart[d][1].index(f)) for r in other[:i]
            )
        for j in range(8):
            t = 25 + 12 * j
            panels.append(
                [(paid[i], int(i + j not in replies)) for i in range(t, t + 4)]
            )
    assert panels == [
        [row[1:3] for row in panel] for panel in REF["readings"](lab, True)
    ]
    # A later comparison, never a physical flip at the original contact.
    delayed = []
    for panel in panels:
        assert sum(1 - b for b, c in panel) == 1 and sum(1 - c for b, c in panel) == 1
        if panel[0][0] == 0:
            delayed.extend(panel[1:])
        else:
            (miss,) = (row for row in panel[1:] if not row[0])
            delayed.extend([miss] * 3)
    early = count([panel[0] for panel in panels])
    late = count(delayed)
    for k in range(4):
        assert count([panel[k] for panel in panels]) == early
    a, b, c, e = early
    assert late == (9 * a, 9 * b, c, e)
    assert late[1] + late[3] == (176 if p == 662994 else 112)
    return p, early, late


def check():
    labs = READ["ARCHIVE"](TURN["HERE"] / "books.json.gz", TURN["DIGEST"])
    return [test(lab) for lab in labs]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())

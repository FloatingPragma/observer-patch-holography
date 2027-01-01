"""Read the two payers at 54 and their joint report at 7 on the same arms."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RELAY = run_path(str(HERE.parents[2] / "loop_work/local/relay.py"))
R = RELAY["R"]


def check():
    data = R["data"]()
    assert len(data) == 2
    stats = Counter()
    for groups in data.values():
        assert set(groups) == {f"{n}/{e}" for n in (25, 26, 48) for e in (0, 1)}
        for key, panel in groups.items():
            tally = Counter()
            k, e = map(int, key.split("/"))
            for label, row in panel["arms"].items():
                # Inputs to the comparison are the two actual receiving books.
                incoming = RELAY["groups"](row, 54)[1]
                via, bypass = 4 in incoming, 5 in incoming
                record = R["credits"](row["journals"]["7"]["events"])
                before, mark, later = (
                    record[t]["latestForeignCredit"] for t in (261, 262, 263)
                )
                assert before == 146 and later == mark
                assert R["word"](row, 7)[12:15] == bytes((3, 4, 5))
                tally[via, bypass, mark] += 1
                # Only now check preparation, door order and the carrying paths.
                RELAY["paths"](panel, label, k, e)
            assert tally == {
                (False, False, 146): 5,
                (False, True, 148): 5,
                (True, False, 148): 4,
                (True, True, 149): 4,
            }
            stats[k] += tally.total()
    # Phases on transitions from 00 into the two-dimensional middle space.
    assert Fraction(9, 5) not in {Fraction(5, 5), Fraction(4, 5)}
    assert Fraction(4, 9) * Fraction(9, 5) == Fraction(4, 5)
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())

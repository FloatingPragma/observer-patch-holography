"""Check the enrolled count decoder and the additional source witness at opening 1502."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_recovery import analyze_opening, after_source, book, frame, load


def read():
    raw = load(HERE / "books.json.gz")
    record = analyze_opening(raw, raw["reports"], 1502)
    # Evaluate the actual count decoder fixed on 1499–1501. It does not take
    # fitted probabilities from this opening, including at the reference bias.
    sites = {int(h): s for h, s in raw["sites"].items()}
    for t in (Fraction(-1, 2), Fraction(1, 2)):
        actual = Counter()
        for m in range(16):
            sites_after = after_source(
                sites, book(raw["modes"]["location"]["runs"][str(m)]["words"])
            )
            grant = {
                h: sites_after[h]["debit"] - sites_after[h]["credit"] - 3
                for h in (0, 2, 4, 6)
            }
            x, y = grant[4] + grant[6], grant[0] + grant[2]
            actual[x, y] += (1 + t * (-1) ** (x + y)) / 16
        for x in range(3):
            for y in range(3):
                q = (1 + t * (-1) ** (x + y)) / 4
                conditional_x = 1 if x == 1 else Fraction(1, 2)
                conditional_y = 1 if y == 1 else Fraction(1, 2)
                assert actual[x, y] == q * conditional_x * conditional_y
    witness = {}
    for m in (0, 3):
        cursor = after_source(
            sites, book(raw["modes"]["location"]["runs"][str(m)]["words"])
        )
        for window in raw["reports"][f"1502/{m}"]["both"]["frames"]:
            cursor, _, dates = frame(cursor, window)
        witness[str(m)] = dates[30]
    assert [row[2][1] for row in witness["0"]] == [1867, 1868]
    assert [row[2][1] for row in witness["3"]] == [1867]
    record["heldWitnessAt15"] = witness
    return record


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(read(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print(
        "Transferred count decoder, four journal ranks and held recovery errors verified."
    )

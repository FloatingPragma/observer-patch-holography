"""Check one post-hoc clock-sensitive meter against all 76 source comparisons."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from analyze import load, read


def score(ticket):
    return int(ticket["site"] == 34 and ticket["credit"] in (65, 67))


def main():
    rows = read([load("calibration")]) + read([load("held-reference"), load("held-double")])
    assert len(rows) == 76
    for row in rows:
        tickets = row["endpoints"]
        shifts = tuple(score(tickets[name + "R"]) - score(tickets[name + "L"]) for name in ("m", "p"))
        if (row["seed"], row["donor"]) == (1879, 34):
            fields = ("site", "side", "ordinal", "entry", "credit")
            stamps = [tuple(tickets[k][f] for f in fields) for k in ("mL", "pL", "mR", "pR")]
            assert stamps == [(35, 1, 23, 133, 65), (34, 1, 24, 139, 67),
                              (34, 1, 23, 134, 65), (35, 1, 23, 133, 65)]
            assert shifts == (1, -1)
        else:
            assert shifts == (0, 0)
    print("Donor 34 on seed 1879 gives (+1, -1). All 75 other comparisons give (0, 0).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    main()

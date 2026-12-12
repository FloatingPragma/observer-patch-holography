"""Read a pair of yes/no observations from an unlabelled exchange menu."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SETTINGS = set(product((4, 5), range(7)))


def require(ok, why):
    if not ok:
        raise ValueError(why)


def compare(steps):
    """Use only equality and comparison with opposites, ignoring order and labels."""
    if len(steps) != 14:
        raise ValueError("incomplete exchange menu")
    classes = Counter(steps)
    odd = any(n % 2 for n in classes.values())
    folded = len({abs(x) for x in classes})
    drop = len(classes) - folded
    return dict(
        multiplicities=sorted(classes.values()),
        signed=len(classes),
        folded=folded,
        odd=odd,
        opposite_pairs=drop,
        certifies_whole=odd and drop == 1,
    )


def menu(upper, lower, colours, d=None):
    refs = [0, *colours, upper, lower, upper + lower if d is None else d]
    return [r - q for q in (upper, lower) for r in refs]


def prepare(panel):
    require(
        len(panel) == 14 and {(x["product"], x["receiver"]) for x in panel} == SETTINGS,
        "incomplete or repeated settings",
    )
    for x in panel:
        a, b, c = x["source_copy"]
        require(
            a == c and x["step"] == b - a and x["receiver_copy"] == [-a, -b, -c],
            "copied step",
        )
    return [x["step"] for x in panel]


def inspect(data):
    # No correspondence between a step and a material label reaches compare.
    first, last = data["panel"], data["held"]
    require({r["id"] for r in first}.isdisjoint(r["id"] for r in last), "overlap")
    summaries = [compare(prepare(panel)) for panel in (first, last)]
    require(all(x["certifies_whole"] for x in summaries), "no certificate")
    # Open the labels afterwards. The two vacancy exchanges on the first panel
    # establish orientation and gain. The next three comparisons calibrate the
    # three remaining letters. Predict the other nine and the whole last panel.
    first_map = {(x["product"], x["receiver"]): x["step"] for x in first}
    upper, lower = -first_map[4, 0], -first_map[5, 0]
    q = [0, *(first_map[4, k] + upper for k in (1, 2, 3)), upper, lower, upper + lower]
    require(
        upper != lower and upper * lower == 0, "direct vacancy comparison disagrees"
    )
    predicted = {}
    for key, rows in [("panel", first), ("held", last)]:
        transfers = births = 0
        for row in rows:
            p, r = row["product"], row["receiver"]
            if key == "held" or (p, r) not in {(4, 0), (5, 0), (4, 1), (4, 2), (4, 3)}:
                require(row["step"] == q[r] - q[p], "held booking")
                transfers += 1
            birth = q[p] - q[3 * row["source_load"]]
            require(row["birth"] == [birth, -birth], "formation")
            births += 1
        predicted[key] = dict(bookings=transfers, births=births)
    return dict(
        first=summaries[0], last=summaries[1], calibrated=q, held_matches=predicted
    )


def controls():
    c = [1, 1, 1]
    trials = {
        "halves": menu(F(-3, 2), F(-3, 2), c),
        "quarters": menu(F(-3, 4), F(-9, 4), c),
        "thirds": menu(-1, -2, c),
        "reversed_gain": menu(0, 15, [-5] * 3),
        "zero_parent": menu(-1, 1, c),
        "distinct_colours": menu(-3, 0, [1, F(2, 5), F(7, 8)]),
        "unresolved_small_share": [round(s) for s in menu(F(-1, 10), F(-29, 10), c)],
        "nonadditive": menu(-1, 0, [1, 1, 1], d=3),
    }
    results = {name: compare(values) for name, values in trials.items()}
    for key in ("halves", "quarters", "thirds", "zero_parent"):
        require(not results[key]["certifies_whole"], key)
    for key in (
        "reversed_gain",
        "distinct_colours",
        "unresolved_small_share",
        "nonadditive",
    ):
        require(results[key]["certifies_whole"], key)
    return results


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = dict(
        measurements=inspect(json.loads((HERE / "panel.json").read_text())),
        controls=controls(),
    )
    file = HERE / "verdict.json"
    data = json.dumps(result, indent=2) + "\n"
    if args.write:
        file.write_text(data)
    else:
        require(data == file.read_text(), "comparison differs")
    print(result["measurements"])

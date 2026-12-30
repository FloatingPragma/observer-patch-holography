"""Make the registered joint count forecast solely from the previous one-grant surveys."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
KEY = "1477/0"
LEAVES = (7, 33, 65)


def total_variation(aa, bb):
    total = sum(
        abs(a - b)
        for ra, rb in zip(aa, bb, strict=True)
        for a, b in zip(ra, rb, strict=True)
    )
    return str(Q(total, 108))


def forecast():
    panels = BASE["load"](HERE.parent.parents[2] / "books.json.gz")
    measured = BASE["load"](HERE.parent / "books.json.gz")
    panel = panels[KEY]
    moves, _ = BASE["transitions"](panel, measured[KEY])
    recurrent, _ = BASE["partition"](panel, moves)
    predictions = {}
    for h in LEAVES:
        i = panel["sites"].index(h)
        tables = {}
        for donor in (None, 0, *(v for v in LEAVES if v != h)):
            matrix = [[0] * 3 for _ in range(3)]
            for before in recurrent:
                after_first = moves[before][h]
                second = after_first if donor is None else moves[after_first][donor]
                matrix[before[i]][second[i]] += 1
            totals = list(map(sum, matrix))
            assert totals == list(map(sum, zip(*matrix, strict=True)))
            tables["blank" if donor is None else str(donor)] = matrix
        assert {tuple(map(sum, m)) for m in tables.values()} == {tuple(totals)}
        controls = [v for v in LEAVES if v != h]
        assert tables[str(controls[0])] == tables[str(controls[1])]
        predictions[str(h)] = dict(
            counts=tables,
            eachDate=totals,
            sourceVsBlankTV=total_variation(tables["0"], tables["blank"]),
            sourceVsMatchedTV=total_variation(tables["0"], tables[str(controls[0])]),
        )
    return dict(
        trainingPanel=KEY,
        predictedPanels=sorted(panels),
        measuredSettings=len(recurrent),
        probes=predictions,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(forecast(), indent=2) + "\n"
    path = HERE / "forecasts.json"
    if args.record:
        with path.open("x") as out:
            out.write(raw)
    assert path.read_text() == raw
    print(
        "Registered counts for every donor and detector verified against the earlier surveys."
    )

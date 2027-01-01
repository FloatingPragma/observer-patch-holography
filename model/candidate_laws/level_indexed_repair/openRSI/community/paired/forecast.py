"""Read 156 bits on a rooted cycle or 157 from arbitrary separated starts."""

import argparse
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("predict.py")))


def forecast(level, bits):
    if not __debug__:
        raise SystemExit("Enable assertions")
    if len(bits) not in (156, 157) or set(bits) - {"0", "1"}:
        raise ValueError("Supply 156 or 157 binary digits.")
    key = bytes(map(int, bits[-156:]))
    charts = json.loads(decompress((P["THREE"] / "books.json.gz").read_bytes()))
    row = next(
        r
        for r in charts
        if r["level"] == level and r["kind"] == "work" and not r["priority"]
    )
    # Only use the contact chart. The later books in four_cycles.gz are not inputs.
    doors, slots = P["R"]["contacts"](row)
    d = [[v if v < 12 else -1 for v in sides] for sides in doors]
    answers = set()
    for (xs, x, y, cond, bit, up), words in P["catalogue"](d, slots):
        for word, line in P["forecasts"](d, slots, words, 156, True):
            if word == key:
                answers.add((cond, line))
    if not answers:
        raise ValueError("No compatible window on this placement and protocol.")
    assert len(answers) == 1
    cond, (wait, line) = answers.pop()
    ids = row["sites"]
    result = dict(
        level=level,
        X=ids[0],
        Y=ids[3],
        markedPayer=ids[1],
        interveningPairsAtX=wait,
        payersAndPayeesAtY=[
            [row["incoming"][3][v - 3], row["doors"][3][u]]
            for v, u in zip(line[::2], line[1::2], strict=True)
        ],
    )
    if len(bits) == 156:
        result["orderedNeighboursOfY"] = [ids[j] for j in (6, 8, 0)]
        result["conditionalFrequencies"] = [
            [triple, ids[payee], str(prob)] for (triple, payee), prob in cond
        ]
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level", type=int, choices=[2, 202])
    cli.add_argument("bits", help="1 for a receipt from the primary buyer, 0 otherwise")
    args = cli.parse_args()
    print(json.dumps(forecast(args.level, args.bits)))

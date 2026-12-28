"""Compare fixed terminal clock gates and all common local scores at higher doses."""

import argparse
from dataclasses import asdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from clock_readers.check import PARTS, characterize, decode, gate, read


def run():
    prior = read()
    books = {}
    for part, expected in PARTS.items():
        content = (HERE.parent / (part + ".json.gz")).read_bytes()
        assert sha256(content).hexdigest() == expected
        archive = json.loads(gzip.decompress(content))
        for arm in archive["arms"]:
            if arm["dose"] == 2 and arm["donor"] in (32, 34, 37):
                books[archive["seed"], arm["donor"], arm["background"], 2] = decode(arm)
    extra = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert extra["planSHA256"] == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
    for arm in extra["arms"]:
        key = arm["seed"], arm["donor"], arm["background"], arm["dose"]
        assert key not in books
        books[key] = decode(arm)
    assert len(books) == 132
    rows = {(seed, donor, 1): r for (seed, donor), r in prior.items()}
    ladders = []
    for seed in (1901, 1879):
        for donor in (32, 34, 37):
            first = prior[seed, donor]
            steps = [
                {side: first[kind + side] for side in ("L", "R")} for kind in ("m", "p")
            ]
            for dose in range(3, 13):
                step = {}
                for side in ("L", "R"):
                    old = books[seed, donor, side, dose - 1]
                    new = books[seed, donor, side, dose]
                    assert old[0] == new[0] and old[2].keys() < new[2].keys()
                    (key,) = new[2].keys() - old[2].keys()
                    step[side] = dict(site=key[0], absolute=new[2][key])
                rows[seed, donor, dose - 1] = dict(
                    mL=steps[-1]["L"], mR=steps[-1]["R"], pL=step["L"], pR=step["R"]
                )
                steps.append(step)
            gates = []
            for home, credits in [(34, (65, 67)), (37, (65, 66))]:
                measured = [
                    gate(step["R"], home, credits) - gate(step["L"], home, credits)
                    for step in steps
                ]
                predicted = [measured[0] * (-1) ** i for i in range(len(steps))]
                assert measured[:2] == predicted[:2]
                gates.append(dict(home=home, measured=measured, predicted=predicted))

            def stamp(t):
                return dict(site=t["site"], **asdict(t["absolute"]))

            tickets = [{k: stamp(v) for k, v in step.items()} for step in steps]
            equal = [i for i, pair in enumerate(tickets, 1) if pair["L"] == pair["R"]]
            ladders.append(
                dict(
                    seed=seed,
                    donor=donor,
                    steps=tickets,
                    identicalAtDose=equal,
                    gates=gates,
                )
            )
    fields = ("credit", "entry", "ordinal")
    exact = characterize(rows, "absolute", fields)
    variable = characterize(rows, "absolute", fields, variable_gain=True)
    return dict(
        ladders=ladders, equations=len(rows), commonGain=exact, zeroPropagation=variable
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    result = run()
    raw = json.dumps(result, indent=2) + "\n"
    path = HERE / "results.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print("constraints", result["equations"])
    for row in result["ladders"]:
        print(
            row["seed"],
            row["donor"],
            "identical stamps",
            row["identicalAtDose"],
            [g["measured"] for g in row["gates"]],
        )
    print(result["commonGain"], result["zeroPropagation"])

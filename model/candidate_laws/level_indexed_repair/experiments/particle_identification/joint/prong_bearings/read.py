"""Read the two-prong cohorts from bilateral tickets and independent paid assays."""

import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "target_sign/read.py"))
U, F, DOORS = prior["U"], prior["F"], prior["DOORS"]
PARK = prior["PARK"][0]
payments = prior["payments"]


def main():
    with gzip.open(HERE / "books.json.gz") as stream:
        records = json.load(stream)
    with gzip.open(HERE.parent / "recurring_charge/books.json.gz") as stream:
        calibration = json.load(stream)
    assert len(records) == 2
    for priority, cases in enumerate(records):
        (panel,) = [
            p
            for p in calibration["panels"]
            if p["priority"] == priority and not p["gap"]
        ]
        roster = panel["roster"]
        charge, offsets = prior["meter"](
            roster, calibration["support"], calibration["reporters"]
        )
        assert charge[U] == 1 and len(offsets) == 85
        order = roster[str(F)][0]
        returns = set()
        for held in (1, 2):
            for j in range(3):
                c = cases[f"{held}/{j}"]
                captures = held + j
                sequence = [
                    order[(order.index(U) + i) % 3] for i in range(3 * captures)
                ]
                assert c["grants"] == [F] * len(sequence) + [PARK] * (
                    12 - len(sequence)
                )
                payments(roster, c["source"], F, sequence, 0)
                assert sequence.count(U) == captures
                payments(roster, c["prep"], U, DOORS[:j], 0)
                assert captures - j == held
                hands = prior["assay"](c["assay"], roster, offsets)
                assert hands[U] == j
                assert c["work"]["free"] == held - 1 and c["work"]["cost"] == 1
                initial = [DOORS[(j + k) % 3] for k in range(held)]
                payments(roster, c["work"]["words"], U, initial, 0)
                for v, shot in zip([*DOORS, None], c["shots"], strict=True):
                    assert shot["payer"] == v and shot["refusal"] == 8
                    payments(
                        roster, shot["incident"], v, [U] if v is not None else [], 0
                    )
                    exits = initial if v is not None else initial[:-1]
                    payments(roster, shot["out"], U, exits, 0)
                    if held == 2 and v == exits[0]:
                        returns.add((v, exits[1]))
        assert returns == {(v, DOORS[(j + 1) % 3]) for j, v in enumerate(DOORS)}
    print(
        "24 matched branches per priority. Two exits, one retained origin guaranteed."
    )
    print(
        "A reflected prong and a second outlet occur on all three pairs in the cycle."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

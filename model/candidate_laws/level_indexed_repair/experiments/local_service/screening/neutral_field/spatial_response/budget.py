"""Compare narrow and mixed patterns at an equal total of 120 grants per arm."""

import argparse
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "read.py"))
profiles = reader["profiles"]()
native = runpy.run_path(str(HERE / "acquire.py"))["native"]
# 30 is a multiple of 3 and 15 of 5, so these drives clear in matched whole turns.
DOSES = {"3": 30, "sum": 15, "difference": 15}


def acquire():
    mesh = native["prepare"](0, seed=6267, placement=1, stock=4, reverse_priority=False)
    bank = native["Settlement"](mesh).advance()
    n = 38
    assert bank.settled and (bank.stock[:n] == 1).all()
    record = {
        "doors": [
            [n if v == mesh.sink else int(v) for v in row] for row in bank.near[:n]
        ],
        "intake": bank.priority[:n].tolist(),
        "startingHands": mesh.hand[:n].tolist(),
        "cold": native["books"](bank, [0] * n),
        "arms": {},
    }
    for name, dose in DOSES.items():
        record["arms"][name] = []
        for sign in (1, -1):
            funds = reader["grants"](profiles[name], dose, sign)
            assert sum(funds.values()) == 120
            _, tape = native["funded"](bank, funds)
            record["arms"][name].append(tape)
    return record


def check(record):
    contacts = reader["contacts"]
    doors, intake = record["doors"], record["intake"]
    hands = record["startingHands"].copy()
    cold = contacts(record["cold"], doors, intake, hands)
    assert all(4 + sum(row[3:]) - sum(row[:3]) == 1 for row in cold)
    reader["prove_forest"](doors, hands)
    calibrated = reader["calibration"](doors)
    result = {}
    for name, dose in DOSES.items():
        f = profiles[name]
        arms = []
        ends = []
        for sign, tape in zip((1, -1), record["arms"][name], strict=True):
            end = hands.copy()
            rows = contacts(tape, doors, intake, end)
            funds = reader["grants"](f, dose, sign)
            observed = [sum(row[:3]) - sum(row[3:]) for row in rows]
            assert observed == [funds.get(u, 0) for u in range(len(rows))]
            assert sum(observed) == 120
            arms.append(rows)
            ends.append(end)
        assert ends[0] == ends[1]
        diff = [
            [a - b for a, b in zip(x[:3], y[:3], strict=True)]
            for x, y in zip(*arms, strict=True)
        ]
        assert all(
            row == [dose * w] * 3 for row, w in zip(diff, calibrated[name], strict=True)
        )
        counted = []
        for u in (7, 1):
            slot = 3 + intake[u].index(2)
            counted.append(arms[0][u][slot] - arms[1][u][slot])
        assert counted == [{"3": 10, "sum": 9, "difference": 6}[name]] * 2
        pooled = F(
            sum(z * row[0] for z, row in zip(f, diff, strict=True)),
            dose * sum(z * z for z in f),
        )
        assert pooled == (F(1, 3) if name == "3" else F(3, 5))
        result[name] = [counted[0], str(pooled)]
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--acquire", action="store_true")
    opts = cli.parse_args()
    path = HERE / "budget.json.gz"
    if opts.record or opts.acquire:
        data = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
        if opts.record:
            with path.open("xb") as output:
                output.write(gzip.compress(data, mtime=0))
        assert data == gzip.decompress(path.read_bytes())
    measured = check(json.loads(gzip.decompress(path.read_bytes())))
    readings = HERE / "budget-readings.json"
    raw = json.dumps(measured, indent=2) + "\n"
    if opts.record:
        readings.write_text(raw)
    assert readings.read_text() == raw
    print(measured)

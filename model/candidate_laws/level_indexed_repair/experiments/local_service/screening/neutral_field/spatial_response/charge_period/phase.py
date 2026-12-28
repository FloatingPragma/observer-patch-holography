"""Decode source-dose differences from late probes, then lift them with one receipt counter."""

import argparse
from fractions import Fraction as F
import gzip
from itertools import combinations
import json
from math import gcd
from pathlib import Path
import runpy

from sympy import Matrix

HERE = Path(__file__).resolve().parent
reports = runpy.run_path(
    str(HERE.parents[1] / "probe/fixed_sites/blind_meter/meter.py")
)["reports"]
DONOR = 28
METER = 2


def book(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def offsets(doors):
    roster = book(HERE.parents[2] / "books-1879.json.gz")["neighbours"]
    assert [sorted(row) for row in doors] == [sorted(row) for row in roster]
    n = len(roster)
    L = Matrix(n, n, lambda u, v: 3 * int(u == v) - roster[u].count(v))
    assert L == L.T
    e = Matrix.eye(n)[:, METER]
    column = L.inv() * e
    assert L * column == e
    w = [F(int(x.p), int(x.q)) for x in column] + [F(0)]
    assert w[DONOR] == F(497, 2160)
    # Each real offset gains w[u]-w[v] on a payment. Subtract one at
    # the single witnessed door to make this table close in real numbers.
    table = []
    for u, row in enumerate(doors):
        phase = F(0)
        current = []
        for v in row:
            current.append(phase)
            phase += w[u] - w[v] - int(u == METER and v == 7)
        assert phase == 0
        table.append(current)
    return w[DONOR], table


def decode(bundle, extra=None):
    unit, table = offsets(bundle["doors"])
    modulus = unit.denominator
    assert gcd(unit.numerator, modulus) == 1
    inverse = pow(unit.numerator, -1, modulus)
    observers = set(range(len(table)))
    phases = {}
    for case, train in bundle["trials"].items():
        first = reports(train, observers, first=True)
        assert set(first) == observers
        phases[case] = sum(row[first[u]] for u, row in enumerate(table))
    if extra is not None:
        assert (extra["payer"], extra["receiver"]) == (METER, 7)
        extra = extra["receiptCounts"]
    answers = {}
    for earlier, later in combinations(sorted(phases), 2):
        phase = phases[later] - phases[earlier]
        ticks = modulus * (phase % 1)
        assert ticks.denominator == 1
        value = {"mod2160": (int(ticks) * inverse) % modulus}
        if extra is not None:
            lifted = (phase + extra[later] - extra[earlier]) / unit
            assert lifted.denominator == 1
            value["integer"] = int(lifted)
            assert int(lifted) % modulus == value["mod2160"]
        answers[earlier + later] = value
    return answers


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--blind-only", action="store_true")
    cli.add_argument(
        "--with-witness",
        action="store_true",
        help="Include only observer 7’s count of receipts from 2.",
    )
    cli.add_argument(
        "--record", action="store_true", help="Save the combined forecasts."
    )
    opts = cli.parse_args()
    windows = book(HERE / "probes.json.gz")
    witness = (
        json.loads((HERE / "witness.json").read_text()) if opts.with_witness else None
    )
    decoded = decode(windows, witness)
    if opts.record and not opts.with_witness:
        cli.error("--record uses the combined probes and witness")
    if opts.with_witness:
        path = HERE / "differences.json"
        raw = json.dumps(decoded, indent=2, sort_keys=True) + "\n"
        if opts.record:
            path.write_text(raw)
        assert path.read_text() == raw
    print(json.dumps(decoded, sort_keys=True))
    if not opts.blind_only:
        truth = book(HERE / "source-key.json.gz")["trials"]
        if witness is not None:
            slot = 3 + windows["intake"][7].index(METER)
            for case, shot in truth.items():
                count = sum(
                    word % 8 == slot for word in bytes.fromhex(shot["source"][7])
                )
                assert count == witness["receiptCounts"][case]
        for (a, b), result in decoded.items():
            delta = truth[b]["dose"] - truth[a]["dose"]
            assert result["mod2160"] == delta % 2160
            if witness is not None:
                assert result["integer"] == delta
        print("All ten differences match the withheld source key.")

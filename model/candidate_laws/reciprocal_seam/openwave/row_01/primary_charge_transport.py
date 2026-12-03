"""Check the regional charge changes allowed by a completed primary service."""

import argparse
from collections import Counter
from hashlib import sha256
from inspect import getsourcefile
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from .regional_moments import calibrated_turns


OUT = Path(__file__).with_name("primary-charge-transport.json")
INPUTS = tuple(product(range(len(LOADS)), repeat=2))
LABELS = ("vacant", "red", "green", "blue", "upper", "lower", "double")


def registered_operations():
    columns = [charged_write(*pair) for pair in INPUTS]
    labels = sorted(set().union(*columns))
    index = {word: i for i, word in enumerate(labels)}
    write = sp.SparseMatrix(len(labels), len(INPUTS), {
        (index[word], j): amplitude
        for j, column in enumerate(columns)
        for word, amplitude in column.items()
    })
    assert write.H * write == sp.eye(len(INPUTS))
    quiet_rows = [i for i, (_, d, _, _) in enumerate(labels) if abs(d) < 2]
    strict_rows = [i for i, (_, d, _, _) in enumerate(labels) if abs(d) == 2]
    assert len(quiet_rows) + len(strict_rows) == len(labels)
    quiet = write.extract(quiet_rows, list(range(len(INPUTS))))
    return quiet.H * quiet, write, [(i, labels[i][-2:]) for i in strict_rows]


def independent_prediction(a, b, swap):
    if {a, b} == {VACANT, DOUBLE}:
        return {(WEAK_UP, WEAK_DOWN): sp.S.Half, (WEAK_DOWN, WEAK_UP): sp.S.Half}
    if swap and LOADS[a] == LOADS[b] == 1:
        return {(b, a): sp.S.One}
    return {(a, b): sp.S.One}


def local_table(return_gate, write, strict_words, swap):
    table = {}
    for j, (a, b) in enumerate(INPUTS):
        outcomes = Counter()
        for i, (x, y) in enumerate(INPUTS):
            prob = sp.Abs(return_gate[i, j])**2
            if prob:
                result = (y, x) if swap and LOADS[x] == LOADS[y] == 1 else (x, y)
                outcomes[result] += prob
        for i, after in strict_words:
            prob = sp.Abs(write[i, j])**2
            if prob:
                outcomes[after] += prob
        assert sum(outcomes.values()) == 1
        assert outcomes == independent_prediction(a, b, swap)
        table[a, b] = outcomes
    return table


def record_table(table, charges):
    rows, differences, fractional_inputs = [], set(), []
    for before, outcomes in table.items():
        record = {"before": [LABELS[i] for i in before],
                  "before_load": [LOADS[i] for i in before], "outcomes": []}
        for after, p in sorted(outcomes.items()):
            delta = tuple(charges[x] - charges[a] for a, x in zip(before, after, strict=True))
            differences.update(delta)
            assert sum(delta) == 0
            record["outcomes"].append({
                "after": [LABELS[i] for i in after],
                "after_load": [LOADS[i] for i in after],
                "probability": str(p),
                "delta_in_thirds": delta,
            })
        if any(item["delta_in_thirds"][0] % 3 for item in record["outcomes"]):
            fractional_inputs.append(record["before"])
        rows.append(record)
    return {"endpoint_changes_in_thirds": sorted(differences),
            "fractional_transfer_inputs": fractional_inputs, "local_records": rows}


def load_probabilities(arm):
    by_load = Counter()
    for item in arm["outcomes"]:
        by_load[tuple(item["after_load"])] += sp.Rational(item["probability"])
    return by_load


def run():
    _, _, charges = calibrated_turns()
    return_gate, write, strict_words = registered_operations()
    assert sp.trace(return_gate) == 47 and return_gate**2 == return_gate
    native = record_table(local_table(return_gate, write, strict_words, False), charges)
    control = record_table(local_table(return_gate, write, strict_words, True), charges)
    assert native["endpoint_changes_in_thirds"] == [-3, 0, 3]
    assert not native["fractional_transfer_inputs"]
    assert len(control["fractional_transfer_inputs"]) == 12
    for a, b in zip(native["local_records"], control["local_records"], strict=True):
        assert a["before"] == b["before"]
        assert load_probabilities(a) == load_probabilities(b)
    write_source = Path(getsourcefile(charged_write))
    return {
        "law": "Reciprocal Seam",
        "domain": "Completed, undriven, seven-level primary services, including strict writes and quiet returns. No terminal service.",
        "calibration_q_in_thirds": dict(zip(LABELS, charges, strict=True)),
        "registered_write_source_sha256": sha256(write_source.read_bytes()).hexdigest(),
        "ordered_inputs": len(INPUTS),
        "quiet_inputs": int(sp.trace(return_gate)),
        "native_primary": native,
        "changed_quiet_equal_load_swap": control,
        "scope": "Exact finite probabilities. The apparatus reads the calibrated additive code charge. No released topological flux is identified.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, ensure_ascii=False) + "\n"
    if args.verify:
        if OUT.read_text() != text:
            raise SystemExit("Stored primary charge receipt differs from replay")
    else:
        OUT.write_text(text)
    print(OUT)


if __name__ == "__main__":
    main()

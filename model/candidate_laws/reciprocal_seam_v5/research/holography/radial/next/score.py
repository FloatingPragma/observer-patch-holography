"""Open the held reports after checking the frozen forecast for every pair."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np

from .forecast import HERE, contract, forecasts, independent, source

LOCK = "292704d1a51685d9bd6d54f74cf01a16a854cef8d0458e38b14a4a54d97e7c0d"


def committed(root):
    raw = (HERE / "predictions.json").read_bytes()
    assert sha256(raw).hexdigest() == LOCK
    tables = forecasts(root)
    decision = contract(tables)
    assert decision == json.loads(raw)
    return tables, decision


def identify(X, y):
    """Exact square solve and signed determinant."""
    A = [[Fraction(v) for v in row + [rhs]] for row, rhs in zip(X, y, strict=True)]
    det = 1
    for k in range(len(A)):
        pivot = next(i for i in range(k, len(A)) if A[i][k])
        if pivot != k:
            A[pivot], A[k] = A[k], A[pivot]
            det *= -1
        q = A[k][k]
        det *= q
        A[k] = [v / q for v in A[k]]
        for i in range(len(A)):
            if i != k:
                A[i] = [a - A[i][k] * b for a, b in zip(A[i], A[k], strict=True)]
    assert det.denominator == 1
    return [r[-1] for r in A], int(det)


def active(p):
    return len(p["arms"]) == 2 and all(
        x != y for x in p["left"]["loads"] for y in p["right"]["loads"]
    )


def changed(p):
    return any(q["previous"] not in q["loads"] for q in [p["left"], p["right"]])


def read_tape(root, level, pin):
    path = f"level{level}/material/visits.u8"
    manifest = (root / f"level{level}/manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == pin
    entry = json.loads(manifest)["files"][path]
    data = (root / path).read_bytes()
    assert len(data) == entry["bytes"] and sha256(data).hexdigest() == entry["sha256"]
    return np.frombuffer(data, dtype="u1").reshape(-1, 12)


def measure(source_data, p, tape):
    _, _, _, rows, _, electric = source_data
    i, s, j, t = p["pair"]
    x, y = (int(rows[j, 4 + t]) >> 2) & 3, (int(rows[i, 4 + s]) >> 2) & 3
    assert (x, y) == (int(rows[i, 4 + s]) & 3, int(rows[j, 4 + t]) & 3)
    assert x in p["left"]["loads"] and y in p["right"]["loads"]
    transfers = [int(electric[i, s]), int(electric[j, t])]
    assert transfers[0] in p["arms"] and transfers[0] + transfers[1] == 0
    if x == y:
        assert transfers[0] == 0
    # Test the pre-contact charges against a table the forecast never opens.
    charge = [0, 1, 1, 1, 0, -3, -3]
    observed = [charge[int(tape[k, 2 + h])] for k, h in [(i, s), (j, t)]]
    assert observed == [p["left"]["before"], p["right"]["before"]]
    assert (
        observed[0] + transfers[0] == electric[i, 6]
        and observed[1] + transfers[1] == electric[j, 6]
    )
    # A second reading of the change in charge at each endpoint. The
    # terminal-minus-opening entries are not consumed by the predictor.
    total = sum(int(electric[k, 6]) - int(electric[k, 5]) for k in [i, j])
    assert total == int(electric[i, :3].sum() + electric[j, :3].sum())
    return {"loads": [x, y], "charges": observed, "transfers": transfers, "sum": total}


def score(root):
    tables, decision = committed(root)
    train = decision["train"]
    assert len(train) == 5
    rows, targets = {}, {}
    results = {}
    for level, panel in tables.items():
        data = source(root, level)
        tape = read_tape(root, level, panel["manifest_sha256"])
        pairs = panel["targets"]
        # Choose examples by pre-contact criteria only.
        first = pairs[0]
        special = next((p for p in pairs if changed(p) and active(p)), None)
        info = {
            "targets": len(pairs),
            "exact_charges": 0,
            "changed_charges": 0,
            "exact_loads": 0,
            "ambiguities": 0,
            "changed_loads": 0,
            "certain_zero": 0,
            "joint_fair": 0,
            "fired": 0,
            "uncertain_law": 0,
            "angular": 0,
            "named": [],
        }
        for p in pairs:
            event = measure(data, p, tape)
            info["exact_charges"] += 2
            for k, q in zip(p["pair"][::2], event["charges"], strict=True):
                info["changed_charges"] += int(data[-1][k, 5] != q)
            if p is first or p is special:
                info["named"].append({"forecast": p, "observed": event})
            for end in [p["left"], p["right"]]:
                if len(end["loads"]) == 1:
                    info["exact_loads"] += 1
                    info["changed_loads"] += int(end["previous"] not in end["loads"])
                else:
                    info["ambiguities"] += 1
            if len(p["arms"]) == 1:
                info["certain_zero"] += 1
            elif active(p):
                info["joint_fair"] += 1
                info["fired"] += int(event["transfers"][0] != 0)
            else:
                info["uncertain_law"] += 1
            if p["angular"] is not None:
                idx = (level, p["pair"][0])
                rows[idx] = p["angular"]
                targets[idx] = event["sum"]
                info["angular"] += 1
        results[level] = info

    def fit(indices):
        weights, det = identify(
            [rows[tuple(k)] for k in indices], [targets[tuple(k)] for k in indices]
        )
        assert weights == decision["pair_sum_prediction"]
        return det

    train_det = fit(train)
    for level, doc in tables.items():
        basis = independent({level: doc})
        info = results[level]
        info["angular_train"] = sum(t[0] == level for t in train)
        info["local_rank"] = len(basis)
        if len(basis) == 5:
            info["local_determinant"] = fit(basis)
            X = [rows[tuple(k)] for k in basis]
            weights, _ = identify(
                list(map(list, zip(*X, strict=True))), [1, 3, 0, 0, 0]
            )
            support = [(tuple(k), w) for k, w in zip(basis, weights, strict=True) if w]
            observed = sum(w * targets[k] for k, w in support)
            assert observed == 1
            info["normalized_test"] = {
                "terms": [
                    {
                        "pair": next(
                            p["pair"] for p in doc["targets"] if p["pair"][0] == k[1]
                        ),
                        "weight": str(w),
                        "row": rows[k],
                        "held_sum": targets[k],
                    }
                    for k, w in support
                ],
                "held_combination": int(observed),
                "wave_without_net_drive": 3,
                "min_worst_pair_error": str(2 / sum(map(abs, weights))),
                "required_drive": int(observed) - 3,
            }
        info["angular_tested"] = 0
        for (lev, i), v in rows.items():
            if level != lev or [lev, i] in train:
                continue
            guess = sum(
                a * b for a, b in zip(v, decision["pair_sum_prediction"], strict=True)
            )
            assert guess == targets[lev, i]
            info["angular_tested"] += 1
    return {
        "contract_sha256": LOCK,
        "determinant": train_det,
        "coefficients": decision["pair_sum_prediction"],
        "levels": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observations", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = score(args.observations)
    text = json.dumps(result, indent=2) + "\n"
    if args.check:
        if (HERE / "held.json").read_text() != text:
            raise SystemExit("Held result changed")
        print("Frozen predictions, all held reports and five angular tests verified.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()

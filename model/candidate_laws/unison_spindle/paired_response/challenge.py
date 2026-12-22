"""Separate a physical impulse in the model from a matching first meter offset."""

import argparse
import json
from pathlib import Path
import numpy as np

from ...unison_loom import balance
from ..electric_response.records import Panel
from .read import delivery
from .returns import summarise, tracks
from .run import SOURCES, CHALLENGE, HANDS, polarity


def identify(opening, first_close, drive):
    """Single history. Neither the source label nor any hand or later result."""
    return float(drive @ (opening - first_close + drive / 2) / 6)


def third(meter, drive):
    """Predict all third field-arm words from its matched offset control."""
    m = meter.mesh
    D = balance.design(meter.info)[0]
    loops = balance.loops(meter.info, D)
    B = loops * (2 / abs(loops).sum(axis=0))
    rate = meter.tape["rate"][1]
    pressure = B @ ((2 * rate[:, 1] - 3 * rate[:, 3]) / 5)
    v = 3 * (1 + (13 / 25) * (B * B).sum(axis=1))
    score = meter.close[1] / 3 + (meter.opening[1] + meter.flux[1] - pressure) / v
    contrast = (
        meter.contrast[2] + np.tanh(score) - np.tanh(score + drive * (1 / 3 + 1 / v))
    )
    if not np.all(np.isfinite(contrast)) or np.min(abs(contrast)) < 1e-10:
        raise ArithmeticError("Unresolved threshold")
    loads = meter.words[:, 1, -1] // 3 % 3
    words = np.full((m.n, 3), -1)
    for k in m.visits:
        left, right = m.pair[k].T
        a, b = loads[left], loads[right]
        total = a + b
        x = total // 2 + (total % 2) * (contrast[k] > 0)
        y = total - x
        words[left, m.slot[k, 0]] = 27 * a + 9 * b + 3 * x + y
        words[right, m.slot[k, 1]] = 27 * b + 9 * a + 3 * y + x
        loads[left], loads[right] = x, y
    return words, contrast


def compare(field, meter, direction):
    drive = meter.drive() * direction
    for name in ("faces", "neighbors", "ballots", "initial_loads", "partners"):
        if field.info[name] != meter.info[name]:
            raise ValueError("Unmatched preparation")
    for key in ("lo", "hi", "close", "rate"):
        np.testing.assert_allclose(
            field.tape[key][0], meter.tape[key][0], atol=1e-12, rtol=0.0
        )
    np.testing.assert_array_equal(field.words[:, :2], meter.words[:, :2])
    np.testing.assert_array_equal(field.signs[:2], meter.signs[:2])
    for key in ("lo", "hi", "close", "rate"):
        delta = 0 if key == "rate" else drive
        np.testing.assert_allclose(
            field.tape[key][1] - meter.tape[key][1], delta, atol=1e-12, rtol=0.0
        )
    if min(len(field.close), len(meter.close)) < 3:
        if len(field.close) != len(meter.close):
            raise ValueError("Different early stops")
        return {"contacts": 0, "direct": 0, "propagated": 0}
    words, contrast = third(meter, drive)
    np.testing.assert_allclose(field.contrast[2], contrast, atol=1e-12, rtol=0.0)
    np.testing.assert_array_equal(field.words[:, 2], words)
    homes = field.mesh.pair[:, 0]
    slots = field.mesh.slot[:, 0]
    a = field.words[homes, 2, slots]
    b = meter.words[homes, 2, slots]
    same = a // 9 == b // 9
    changed = (a != b) & same
    delta = field.flux[2] - meter.flux[2]
    if np.any((drive * delta)[changed] >= 0):
        raise ValueError("Wrong direction")
    return dict(
        contacts=len(same), direct=int(changed.sum()), propagated=int((~same).sum())
    )


def read(root):
    ledger = json.loads((root / "manifest.json").read_bytes())
    rows = {}
    comparisons = {}
    if len(ledger) != len(CHALLENGE) * len(SOURCES) * len(HANDS):
        raise ValueError("Unexpected trials")
    for level, seed in CHALLENGE:
        tag = f"L{level}-{seed}"
        controls = {}
        for hand in HANDS:
            pair = {}
            for arm in SOURCES:
                name = f"{tag}-{hand}-{arm}"
                info, tape, signs = delivery(
                    root / "records" / name, ledger[name], level, seed
                )
                for col in ("home.json", "pass.npz"):
                    digest = ledger[name]["files"][col]
                    if controls.setdefault((arm, col), digest) != digest:
                        raise ValueError("Different hand controls")
                if info["passes"] < 2:
                    raise ValueError(
                        "No second visit. Report the early stop separately."
                    )
                p = Panel(info, tape, signs)
                pair[arm] = p
                score = identify(p.opening[1], p.close[0], polarity(seed) * p.drive())
                row = dict(
                    writes=info["passes"],
                    score=score,
                    returns=tracks(info, tape, signs, skip=2),
                )
                if rows.setdefault(f"{tag}-{arm}", row) != row:
                    raise ValueError("Different score")
            result = compare(pair["field"], pair["meter"], polarity(seed))
            if comparisons.setdefault(tag, result) != result:
                raise ValueError("Different predictions")
    return rows, comparisons


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    rows, comparisons = read(args.root)
    for arm in SOURCES:
        scores = [v["score"] for k, v in rows.items() if k.endswith("-" + arm)]
        print(arm, len(scores), min(scores), max(scores))
    for k in ("contacts", "direct", "propagated"):
        print(k, sum(x[k] for x in comparisons.values()))
    summarise(rows, SOURCES)
    (args.root / "report.json").write_bytes(
        (json.dumps(dict(rows=rows, comparisons=comparisons), indent=2) + "\n").encode()
    )

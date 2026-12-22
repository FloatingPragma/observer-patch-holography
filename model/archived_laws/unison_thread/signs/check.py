"""Check both transmitted closing shifts and signed range profiles."""

from pathlib import Path
import sys
import json
import numpy as np
from . import priority, follow, select, read
from ..compass import archive

HERE = select.HERE


def check(ref, root, chosen):
    key = chosen["key"]
    forecast = json.loads((HERE / "priority.json").read_bytes())
    expected = forecast["forecasts"][key][str(chosen["even"])]
    info, tape = archive.inputs(key)
    with np.load(HERE / "closing.npz") as z:
        model, change, final = priority.carry(info, tape, z[key], chosen["even"])
    h = model["through"]
    if (h, model["first_homes"]) != (expected["through"], expected["first_homes"]):
        raise ValueError("changed forecast")
    original, first = read.deliver(ref / key, archive.cases()[key])
    case = json.loads((root / "manifest.json").read_bytes())["cases"]["even"]
    altered, second = read.deliver(root / "even", case)
    if min(original["passes"], altered["passes"]) < len(change) + 1:
        raise ValueError("insufficient window")
    np.testing.assert_array_equal(first["lab"][:h], second["lab"][:h])
    np.testing.assert_array_equal(read.journal(original)[:h], read.journal(altered)[:h])
    np.testing.assert_array_equal(final, second["lab"][len(change)])
    error = float(
        np.max(
            abs(second["close"][: len(change)] - first["close"][: len(change)] - change)
        )
    )
    if error > 1e-7:
        raise ArithmeticError("wrong change")
    return dict(
        key=key, through=h, error=error, manifest=select.digest(root / "manifest.json")
    )


def report():
    return read.report(HERE / "long", follow.choice())


if __name__ == "__main__":
    if len(sys.argv) == 1:
        data = report()
    else:
        ref, a, b = map(Path, sys.argv[1:])
        data = [
            check(ref, a, select.report()["choice"]),
            check(ref, b, follow.choice()),
        ]
    print(json.dumps(data, indent=1, allow_nan=False))

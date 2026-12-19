"""Hold out the transported hand signs on the same L3 survey."""

import json
from pathlib import Path
import sys

import numpy as np

from .. import records
from ..turn_test import read
from . import larger

LIMIT = np.log(3 / 0.01)


def examine(info, tape, hands):
    width = min(info["passes"], read.WIDTH)
    first = tape["lo"][:width] - tape["hi"][:width]
    shifted = first.copy()
    shifted[0] = np.nextafter(first[0], np.copysign(np.inf, first[0]))

    def predict(d, native):
        return read.forecast(info, tape["lab"], d, native)

    values, mask, moved = predict(first, True)
    checks = [predict(first, False), predict(shifted, False)]
    # Only the sign evaluation below has access to the withheld detector.
    np.testing.assert_array_equal(mask, abs(hands[:width]))
    observed = hands[:width][mask]
    use = np.where(mask)[0] > 0
    alias = read.maximum(values[:, 0] - values[:, 4])
    fixed = (~use) | (~moved)
    unmoved = read.maximum(values[fixed, 1:4] - values[fixed, :1])
    if max(alias, unmoved) > 1e-9:
        raise ArithmeticError("phase control")
    score = read.compare(values[use, :4], observed[use])
    diagnostics = []
    for alt, other, travelling in checks:
        np.testing.assert_array_equal(mask, other)
        np.testing.assert_array_equal(moved, travelling)
        test = read.compare(alt[use, :4], observed[use])
        diagnostics.append(
            dict(
                max_error=read.maximum(alt[:, :4] - values[:, :4]),
                max_log_change=max(
                    abs(test[k]["advantage"] - score[k]["advantage"])
                    for k in read.NAMES
                ),
                ratios=[test[k]["advantage"] for k in read.NAMES],
            )
        )
    return dict(
        prefix=width,
        alias=alias,
        unmoved=unmoved,
        moved=int(moved[use].sum()),
        limit=LIMIT,
        controls=diagnostics,
        **score,
    )


def run(root, home=0):
    meta = json.loads((root / "manifest.json").read_bytes())
    folder = root / larger.KEY
    pin = meta["cases"][larger.KEY]
    if any(records.booking.digest(folder / k) != v for k, v in pin["files"].items()):
        raise ValueError("changed archive")
    log = json.loads((folder / "home.json").read_bytes())
    with (
        np.load(folder / "pass.npz") as meters,
        np.load(folder / "versions.npz") as versions,
    ):
        info, tape, hands, receipt = records.deliver(
            log, dict(meters), dict(versions), home
        )
    if receipt not in json.loads((root / "receipts.json").read_bytes())[larger.KEY]:
        raise ValueError("wrong receiver")
    return dict(
        manifest=records.booking.digest(root / "manifest.json"),
        reading=examine(info, tape, hands),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))

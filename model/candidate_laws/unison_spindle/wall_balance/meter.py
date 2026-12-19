"""An order test using recorded increments, with no reconstruction of the links."""

import json

import numpy as np
from scipy.linalg import solveh_banded

from ...unison_loom import relativity as kg
from ..causal_clock import records
from . import power, order

CUT = np.log(2 * 36 / 0.01)


def smooth(close, change, ratio):
    # D is the backward difference from zero. Solve
    # (D.T D + ratio I) p = D.T change + ratio close.
    n = len(change)
    out = np.empty_like(close)
    for i, a in enumerate(ratio):
        matrix = np.empty((2, n))
        matrix[0] = 2 + a
        matrix[0, -1] = 1 + a
        matrix[1] = -1
        rhs = change[:, i] + a * close[:, i]
        rhs[:-1] -= change[1:, i]
        out[:, i] = solveh_banded(matrix, rhs, lower=True)
    return out


def design(info, closing, loops):
    inst = kg.instrument(info)
    mesh = kg.layout(info)
    words = records.words(info, mesh)
    J = (words[:, :, 2] - words[:, :, 0]) @ inst["P"][:, :8]
    G = (((2 * loops[:, :, 1] - 3 * loops[:, :, 3]) / 5) * inst["sgn"]) @ inst["V"][
        :, :8
    ]
    k = kg.H * inst["k"][:8]
    c = closing @ inst["P"][:, :8]
    ratio = inst["alpha"][:8] * k**2
    predicted = smooth(c, J - k * G, ratio)
    return (
        predicted[:-1],
        inst["P"][:, :8],
        np.repeat(power.calibration(inst)["mean_square"], [3, 5]),
    )


def run():
    panels = {}
    for name in [*power.PINS, "clock"]:
        cases = {}
        records_panel = records.receipts() if name == "clock" else power.receipts(name)
        for key, info, tape, *_ in records_panel:
            selector, P, c = design(info, tape["close"], tape["rate"])
            y = (tape["lo"][1:] + tape["hi"][1:]) @ P / 2
            row = cases[key] = order.select(selector, y, c, 3.0)
            print(key, *(round(float(row[s]["log_bound"]), 2) for s in row), flush=True)
        panels[name] = dict(
            cases=cases,
            pool={
                s: sum(r[s]["log_bound"] for r in cases.values())
                for s in ("rise", "fall")
            },
        )
    return dict(cut=CUT, pins=power.PINS, clock=records.PINS, panels=panels)


if __name__ == "__main__":
    results = run()
    (power.HERE / "meter.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    print({k: v["pool"] for k, v in results["panels"].items()})

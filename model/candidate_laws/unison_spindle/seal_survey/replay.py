"""Fresh complete Spindle runs to check the origin of the L3 comparison."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ...unison import observer, versions
from .. import law
from . import active, direction, larger, records


def check(job):
    root, key = job
    info, tape, signs, receipts = larger.read(root, "spindle", key)
    log, data, book = law.settle(3, int(key.split("-")[1]))
    versions.audit(log, data, book)
    result = {}
    for h, receipt in zip((0, 1279), receipts, strict=True):
        meta, analog, hand, packet = observer.delivered(
            log, data, book, h, corner_bundle=True
        )
        if meta != info:
            raise ValueError("transaction mismatch")
        np.testing.assert_array_equal(hand != 0, signs != 0)
        np.testing.assert_array_equal(
            analog["lo"] > analog["hi"], tape["lo"] > tape["hi"]
        )

        def first(mask):
            indices = np.flatnonzero(np.any(mask.reshape(len(mask), -1), axis=1))
            return int(indices[0] + 1) if len(indices) else None

        result[str(h)] = dict(
            receipt_match=packet == receipt,
            writes=len(hand),
            first_changed_sign=first(hand != signs),
            first_changed_setting=first(analog["lo"] != tape["lo"]),
            first_large_difference=first(abs(analog["lo"] - tape["lo"]) > 1e-6),
            first_24_max_error={
                k: float(np.max(abs(analog[k][:24] - tape[k][:24]))) for k in tape
            },
            max_contrast_error=float(
                abs((analog["lo"] - analog["hi"]) - (tape["lo"] - tape["hi"])).max()
            ),
            changed_first_24=int(np.count_nonzero(hand[:24] != signs[:24])),
            changed_total=int(np.count_nonzero(hand != signs)),
            max_error={k: float(np.max(abs(analog[k] - tape[k]))) for k in tape},
        )

    def evaluate(t, i, target, v, port, x, bra, sign):
        result["refinement"] = {}
        for name in ("slots", "ports"):
            data = direction.data((v, port, x, bra, sign > 0), name == "slots")
            finer = direction.mesh_bound(*data, size=(73, 145))
            result["refinement"][name] = direction.result(finer)

    result["calibration"] = active.inspect(meta, analog, hand, calibration=evaluate)[
        "calibration"
    ]
    return key, result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    root = p.parse_args().root
    out = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for key, result in pool.map(check, [(root, z) for z in larger.KEYS]):
            out[key] = result
            print(key, result["0"], flush=True)
    (records.HERE / "replay.json").write_text(
        json.dumps(out, indent=1, allow_nan=False) + "\n"
    )

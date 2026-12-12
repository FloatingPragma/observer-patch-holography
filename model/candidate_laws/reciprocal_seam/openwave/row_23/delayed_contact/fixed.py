"""Replace the uniform bank by its first split without changing the launch schedule."""

import argparse
import json
from pathlib import Path

import numpy as np

from drive import (
    AGE,
    ARRIVAL,
    DIV,
    HERE,
    PAIR,
    calibrate,
    measure,
    counts,
    reduce_history,
    schedules,
)


def collect(ldc, manifest):
    f, pairs, source = measure.preparation(ldc, manifest)
    old = json.loads((PAIR / "readings.json").read_text())
    assert all(old[k] == x for k, x in json.loads(json.dumps(source)).items())
    optics = json.loads((PAIR / "modes.json").read_text())
    inst = measure.Instrument(f, pairs)
    calibration = json.loads((HERE / "controls.json").read_text())
    pulse = np.array(calibration["single_source"]) / DIV
    earlier = json.loads((HERE / "drive.json").read_text())
    results = []
    for bank in earlier["banks"]:
        A, M, B = bank["AMB"]
        n = bank["N"]
        T = n + ARRIVAL
        gap = calibrate(M, old, optics)[0]
        times = T + AGE - np.arange(n)
        base = np.r_[pulse[times, B, A] - pulse[times - 1, B, A], 0]
        all_splits = reduce_history(inst, A, M, n, base, keep_splits=True)
        assert counts(all_splits.mean(axis=0)) == bank["launch_index_means"]
        first = all_splits[0]
        rows = []
        for shot, (rate, w) in zip(
            bank["shots"], schedules(pulse[:, M, A], n, gap), strict=True
        ):
            assert shot["scale"] == rate
            mixtures = []
            for item, weight in zip(
                shot["mixtures"], (w.real, -w.real, w.imag, -w.imag), strict=True
            ):
                p = np.maximum(weight, 0)
                assert item["pulse_probability"] == counts(p.sum())
                probs = np.r_[p, 1 - p.sum()]
                mixtures.append(counts(probs @ first))
            rows.append(dict(scale=rate, means=mixtures))
        results.append(dict(AMB=bank["AMB"], N=n, shots=rows))
    return dict(
        split=ARRIVAL,
        design_sha256=measure.sha(HERE / "FIXED_DESIGN.md"),
        drive_sha256=measure.sha(HERE / "drive.json"),
        banks=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=measure.LDC)
    parser.add_argument("--manifest", type=Path, default=measure.MANIFEST)
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = collect(args.ldc.resolve(), None if args.archive_only else args.manifest)
    dest = HERE / "fixed.json"
    if args.write:
        with dest.open("x") as target:
            json.dump(data, target, separators=(",", ":"))
            target.write("\n")
    elif data != json.loads(dest.read_text()):
        raise SystemExit("Fixed-contact records differ")
    print("Replayed the same pulse schedules and every k=2 split.")

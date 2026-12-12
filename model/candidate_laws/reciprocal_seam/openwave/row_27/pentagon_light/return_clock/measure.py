"""Test the return clock against its local optical record and a held pulse interval."""

from hashlib import sha256
from pathlib import Path
import argparse
import json

import numpy as np

from ..measure import Survey, receipt, Detector
from ..atlas import require
from .path import Modes, route, amplitude, secular
from .echo import compare_echo
from .readout import (
    COPIES,
    LIMIT,
    N,
    SEED,
    TAIL,
    UNIT,
    decode,
    forecast,
    optical,
    sample,
)

HERE = Path(__file__).resolve().parent
FACES = (4, 9, 43, 21, 16, 429, 31)


def report(value):
    if isinstance(value, dict):
        return {str(k): report(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [report(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return round(float(value), 11)
    return value


def magnitude_ratio(outer, inner):
    lo, hi = outer
    a, b = inner
    require(hi < 0 and b < 0, "Opposite senses")
    return np.array([hi / a, lo / b])


def comparison(table, optic):
    results = []
    for q in (-3, 1):
        for d in (1, 2):
            near, far = [table[f][q, d, -1] for f in (4, 9)]
            ratio = magnitude_ratio(far["held"], near["held"])
            predicted = far["secular"] / near["secular"]
            require(ratio[0] <= predicted <= ratio[1], "Incompatible held rate")
            results.append(
                dict(
                    tag=q,
                    spacing=d,
                    outer_over_inner=ratio.tolist(),
                    predicted=predicted,
                    equivalent_coefficient=(np.log(ratio) / np.sqrt(3)).tolist(),
                )
            )
    require(
        results[1]["outer_over_inner"][1] < results[0]["outer_over_inner"][0] < 1,
        "Common lapse not resolved",
    )
    require(
        results[1]["outer_over_inner"][1] < 1 and results[3]["outer_over_inner"][1] < 1,
        "Charge check",
    )
    require(
        abs(results[3]["predicted"] - results[1]["predicted"]) < 1e-12,
        "Nonquadratic clock",
    )
    # Hold fixed the two fourteen-comparison echo protocols already on file.
    short = next(v for v in optic["charts"][0]["trials"] if v["receiver"] == 429)
    spans = []
    for ref in (short, optic["shorter_arc_control"]):
        a, b = ref["source"], ref["receiver"]
        require(
            ref["observed"][-1]["at"] == 14 and ref["opening_degrees"] == 30,
            "Changed echo duration or bearing",
        )
        for f in (a, b):
            other = b if f == a else a
            for d in (1, 2):
                lo, hi = magnitude_ratio(
                    table[f][-3, d, -1]["echo"], table[other][-3, d, -1]["echo"]
                )
                require(lo <= 1 <= hi, "A matched partner disagrees")
        spans.append(
            dict(
                endpoints=[a, b],
                angle=30,
                appointments=14,
                home=ref["home"]["radians"],
                away=ref["other"]["radians"],
            )
        )
    offsets = []
    for d in (1, 2):
        x, y = [table[f][-3, d, -1]["echo"] for f in (9, 16)]
        offsets.append([y[0] - x[1], y[1] - x[0]])
    require(offsets[0][1] < 0 < offsets[1][0], "Unresolved reversal of echo contrast")
    return dict(
        gradient=results, intervals=spans, near_minus_regular_magnitudes=offsets
    )


def run(raw=None):
    s = Survey(4)
    source = receipt(s)
    det = Detector(s)
    book = (HERE.parent / "measurements.json").read_bytes()
    optic = json.loads(book)
    require(
        optic["source"] == source and optic["chart_sha256"] == det.digests,
        "Chart mismatch",
    )
    modes = Modes(det)
    rng = np.random.default_rng(SEED)
    readings = {}
    limit = 0
    out = {}
    for face in FACES:
        radar = optical(det, face)
        if raw is not None:
            raw[face] = dict(pulse=radar.tolist(), counts=[])
        row = readings[face] = {}
        setup = [(-3, 1, -1), (-3, 2, -1)]
        if face in (4, 9):
            setup.extend([(1, 1, -1), (1, 2, -1), (-3, 1, 1)])
        if face == 4:
            setup.append((0, 2, -1))
        signals = {
            q: modes.signals(det, face, q) for q in sorted({cfg[0] for cfg in setup})
        }
        h = sha256()
        h.update(radar.astype("<i8").tobytes())
        for tag, spacing, sign in setup:
            # Predict the entire phase before collecting the two stock quadratures.
            pred = forecast(radar, tag, spacing, sign)
            if sign == 1:
                require(
                    max(abs(np.diff(pred))) < 1.5,
                    "Needs a phase reference for wrapping",
                )
            signal = signals[tag]
            rate = secular(modes, signal, spacing, sign)
            if sign == 1:
                require(
                    abs(
                        rate
                        - 3 * tag**2 / 36 * (1 - 1 / np.sum(det.ch.area("corners")))
                    )
                    < 1e-10,
                    "Zero mode sum",
                )
            z = amplitude(N, spacing, sign, modes, signal)
            ct = sample(z, rng)
            limit += ct.size
            h.update(ct.astype("<i8").tobytes())
            if raw is not None:
                raw[face]["counts"].append(
                    dict(tag=tag, spacing=spacing, sign=sign, bins=ct.tolist())
                )
            item = decode(ct, pred, tag, spacing, sign, rate)
            row[tag, spacing, sign] = dict(tag=tag, spacing=spacing, sign=sign, **item)
        loop, b = route(det, face)
        out[face] = dict(
            rim=loop, park=b, data_sha256=h.hexdigest(), readings=list(row.values())
        )
    marked, extra = compare_echo(det, modes, optic, readings, rng)
    limit += extra
    require(limit <= LIMIT, "Trial limit")
    audit = comparison(readings, optic)
    return report(
        dict(
            source=source,
            chart_sha256=det.digests,
            echo_sha256=sha256(book).hexdigest(),
            optical_divisions=UNIT,
            appointments_per_pulse=2 * N,
            settings=limit,
            max_settings=LIMIT,
            trials_per_setting=COPIES,
            family_tail=TAIL,
            seed=SEED,
            samples=N,
            comparison=audit,
            marked=marked,
            faces=out,
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group()
    group.add_argument("--verify", action="store_true")
    group.add_argument("--counts", action="store_true")
    args = cli.parse_args()
    raw = {} if args.counts else None
    data = run(raw)
    answer = json.dumps(raw if args.counts else data, indent=1, allow_nan=False) + "\n"
    if args.verify:
        require((HERE / "readings.json").read_text() == answer, "Changed readings")
        print(
            "Verified optical predictions, return clocks, held slopes and fourteen-comparison echoes."
        )
    else:
        print(answer, end="")

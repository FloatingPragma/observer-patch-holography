"""Fixed contact, fixed observation time, all optical scales of the three-pair source."""

import argparse
from itertools import product
import json
import math

import numpy as np

if __package__:
    from . import measure
else:
    import measure

TICK = 11
COUNTER = 10**10


def quantize(x):
    return np.rint(np.asarray(x) * COUNTER).astype(np.int64)


def meter(inst, order, a, contact, mark):
    """The held signed electric mean, computed by tracing the actual final branches."""
    A, M, B = order
    f = inst.f
    lift = (f.C @ (f.U / f.sA[:, None])) * np.sqrt(measure.KAPPA / (2 * f.Om))
    total = np.zeros(f.chart.S, dtype=complex)
    for b, j in product(range(2), range(3)):
        y = [0] * 3
        y[A], y[M], y[B] = a, int(j == 2), b
        hist = []
        for m in range(2):
            x = y.copy()
            x[M] = m
            hist.append(inst.path(x, y, TICK, TICK))
        for n, m in product(range(2), repeat=2):
            if mark and n != m:
                continue
            coeff = (
                contact[j, n + 1] * contact[j, m + 1] * inst.inner(hist[n], hist[m]) / 4
            )
            total += coeff * (
                inst.kicks @ y + lift @ (hist[m][1] + hist[n][1].conjugate())
            )
    assert np.max(abs(total.imag)) < 1e-11
    return quantize(total.real)


def templates(inst):
    f = inst.f
    r = (f.C @ (f.U / f.sA[:, None])) / np.sqrt(f.w)
    for y in r.T:
        if y[np.argmax(abs(y))] < 0:
            y *= -1
    # One independent matched free probe for each transverse line.
    watched = np.arange(f.chart.S)
    pulse = f.classical(r, 3, watch=watched)[0]
    obs = quantize(np.einsum("teq,eq->tq", pulse, r))
    momenta = []
    for k, x in enumerate(obs.T):
        v = quantize(pulse[0, :, k]) / COUNTER
        curl = f.Ct @ v
        spatial = math.sqrt(np.sum(curl**2 / f.A) / (v @ v))
        angle = math.acos((int(x[0]) + int(x[2])) / (2 * int(x[1])))
        equivalent = 2 * math.sin(angle / 2) / f.h
        assert abs(spatial - equivalent) < 1e-8
        momenta.append(
            {
                "mode": k,
                "amplitudes": x.tolist(),
                "incident_counts": quantize(pulse[0, :, k]).tolist(),
                "inverse_pitch": round(spatial, 8),
                "angle": round(angle, 8),
            }
        )
    return r, momenta


def run(inst, archive):
    f = inst.f
    r, momenta = templates(inst)
    bare = f.classical(inst.kicks, 2 * TICK + 1, watch=np.arange(f.chart.S))[0]
    delayed, early = [quantize(bare[n]) for n in (TICK, 2 * TICK)]
    modes = archive["trials"]
    rows = []
    shape_error = 0.0
    for sample in modes:
        if sample["t"] != TICK or sample["s"] != TICK:
            continue
        order = sample["AMB"]
        A, M, B = order
        actual = {}
        for name, gate, mark in [
            ("echo", measure.J, False),
            ("marked", measure.J, True),
            ("parked", np.eye(3), False),
        ]:
            x, y = [meter(inst, order, a, gate, mark) for a in (0, 1)]
            actual[name] = [x.tolist(), y.tolist()]
            if name != "echo":
                assert np.max(abs(y - x - early[:, A])) <= 2
        a0, a1 = map(np.array, actual["echo"])
        moved = [
            sample[arm]["M_echo_blank_kept_moved"][2] / archive["divisions"]
            for arm in ("A0", "A1")
        ]
        dp = moved[1] - moved[0]
        diff = a1 - a0
        error = np.max(abs(diff - early[:, A] - dp * delayed[:, M]))
        assert error < 3
        d, m, received = [r.T @ v / COUNTER for v in (early[:, A], delayed[:, M], diff)]
        good = np.minimum(abs(d), abs(m)) > 0.001
        assert good.sum() >= 3
        disp = (received[good] - d[good]) / m[good]
        shape_error = max(shape_error, float(np.max(abs(disp - dp))))
        assert np.max(abs(disp - dp)) < 4e-6
        assert np.max(abs(received[good] - d[good])) > 1e-6
        bands = [
            {
                "mode": k,
                "ratio": round(float(received[k] / d[k]), 8),
                "induced_current": round(float((received[k] - d[k]) / m[k]), 8),
            }
            for k in range(len(good))
            if good[k]
        ]
        rows.append(
            {
                "AMB": order,
                "charge_difference": round(dp, 12),
                "bands": bands,
                "observations": actual,
            }
        )
    return {
        "design_sha256": measure.sha(measure.HERE / "MODES.md"),
        "readings_sha256": measure.sha(measure.HERE / "readings.json"),
        "arms": [TICK, TICK],
        "divisions": COUNTER,
        "seams": np.asarray(f.chart.seams).tolist(),
        "modes": momenta,
        "one_source_echo_age": delayed.tolist(),
        "one_source_total_age": early.tolist(),
        "modes_read": sum(len(x["bands"]) for x in rows),
        "maximum_projection_error_ceiling": math.ceil(shape_error * 10**10) * 1e-10,
        "results": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=measure.Path, default=measure.LDC)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Please enable assertions")
    field, pairs, source = measure.preparation(args.ldc.resolve(), None)
    data = run(
        measure.Instrument(field, pairs),
        json.loads((measure.HERE / "readings.json").read_text()),
    )
    dst = measure.HERE / "modes.json"
    text = json.dumps(data, indent=1) + "\n"
    if args.write:
        dst.write_text(text)
    elif dst.read_text() != text:
        raise SystemExit("Momentum response mismatch")
    print(data["modes_read"], data["maximum_projection_error_ceiling"])
    for v in data["results"]:
        print(
            v["AMB"],
            v["charge_difference"],
            len(v["bands"]),
            min(x["ratio"] for x in v["bands"]),
            max(x["ratio"] for x in v["bands"]),
        )

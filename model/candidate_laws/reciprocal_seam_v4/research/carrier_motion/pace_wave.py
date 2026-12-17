"""Infer the monitored trajectories from terminal electric histories.

Use two disjoint sets of readout ends, with no common training delay.
Recover a return on the seven uniform fibres, up to the private phases
of the seven marker vectors. This suffices for products of local charge
questions interleaved with the return.
"""

import json
from math import sqrt

import numpy as np
from scipy.linalg import qr

from . import dial_clock as d
from . import pace_clock as r
from . import pace_track as t

SCALE = d.c.SCALE
SIGNALS = t.HERE / "pace_taps.json"
SIZE = 2 * d.c.N


def phases(start, values):
    if start < d.c.WAIT:
        raise ValueError("Training window includes held appointments")
    if len(values) != SIZE:
        raise ValueError("A return window is missing")
    # At the launch leaf the blank link means the visitor is home.
    x = SCALE - np.asarray(values)
    report = d.calibrate(x, SCALE, x)
    error = report["certificate"]["root_error"]
    f = np.zeros((7, 7))
    for (i, j), a in zip(d.PAIRS, report["angles"], strict=True):
        f[i, j] = f[j, i] = a
    phi = f[0].copy()
    for i in range(2, 7):
        (s,) = [
            s
            for s in (-1, 1)
            if abs(d.fold(f[0, 1] - s * f[0, i]) - f[1, i]) < 4 * error
        ]
        phi[i] *= s
    return phi, report["certificate"]


def design(phi, days):
    delta = np.array([phi[i] - phi[j] for i, j in d.PAIRS])
    z = np.exp(1j * np.outer(days, delta))
    return np.column_stack([np.ones(len(days)), 2 * z.real, -2 * z.imag])


def generate():
    from . import axis_tapes as at
    from . import axis_words as w

    src, sec, launch, _ = w.apparatus()
    U = at.native_period()
    x = launch.sum(1) / sqrt(20)
    psi = x
    edges = list(sec.edges)
    bits = np.asarray(sec.fluxes) != 0
    rates = []
    for _ in range(d.c.WAIT + 2 * SIZE):
        p = abs(psi) ** 2
        rates.append((p @ bits) / p.sum())
        psi = U @ psi
    counts = np.rint(SCALE * np.array(rates)).astype(np.int64)
    m = src["holders"]
    ref = edges.index((m[2], m[6]))

    def phase_reference(lag):
        y = U @ x
        z = np.linalg.matrix_power(U, lag) @ (np.where(bits[:, ref], 1, 1j) * y)
        return round(float(SCALE * (abs(z) ** 2 @ (~bits[:, ref]))))

    result = []
    for group, subset in enumerate([(1, 3, 5, 6), (0, 2, 4)]):
        a = d.c.WAIT + group * SIZE
        baseline = counts[a : a + SIZE, ref]
        phi, _ = phases(a, baseline)
        D = design(phi, np.arange(a, a + SIZE))
        rows = sorted(int(x) for x in qr(D.T, mode="economic", pivoting=True)[2][:43])
        transmissions = []
        for j, (i, k) in enumerate(edges):
            if j == ref:
                continue
            reporter, peer = (i, k) if m.index(i) in subset else (k, i)
            transmissions.append(
                {
                    "home": reporter,
                    "peer": peer,
                    "changed": counts[np.array(rows) + a, j].tolist(),
                }
            )
        result.append(
            {
                "origin": a,
                "reference": [m[6], m[2]] if group == 0 else [m[2], m[6]],
                "baseline": baseline.tolist(),
                "offsets": rows,
                "other": transmissions,
                "pilot_delay": 1 + group,
                "pilot": phase_reference(1 + group),
            }
        )
    return {
        "source": src,
        "scope": "Calculated nonzero rates on fresh terminal copies. Delays count matched local returns from launch. The optional signed pilot applies a phase i on the blank launch link one return after launch.",
        "scale": SCALE,
        "teams": result,
    }


def recover(record, names, launch):
    # Treat a calibrated rank bound of seven and a single visitor as inputs.
    origin = record["origin"]
    phi, cert = phases(origin, record["baseline"])
    edges = [record["reference"]] + [[q["home"], q["peer"]] for q in record["other"]]
    names_to_cuts = t.signature(names, edges, launch)
    if not np.array_equal(
        names_to_cuts[:, 0], np.array([int(x != launch) for x in names])
    ):
        raise ValueError("Reference is not the calibrated leaf")
    delays = np.array(record["offsets"])
    strikes = np.array(
        [
            np.asarray(record["baseline"])[delays],
            *[s["changed"] for s in record["other"]],
        ]
    ).T
    B = np.column_stack([np.ones(7), names_to_cuts])
    measured = np.column_stack([np.ones(len(delays)), strikes / SCALE]) @ np.linalg.inv(
        B
    )
    basis = design(phi, origin + delays)
    sigma = np.linalg.svd(basis, compute_uv=False)[-1]
    if sigma < 0.05:
        raise ValueError("Unresolved electric delays")
    coeff = np.linalg.solve(basis, measured)
    C = np.zeros((7, 7, 7), dtype=complex)
    for k, (i, j) in enumerate(d.PAIRS):
        C[:, i, j] = coeff[k + 1] + 1j * coeff[k + 22]
        C[:, j, i] = C[:, i, j].conj()
    products = abs(C[:, 0, 1] * C[:, 0, 2] / C[:, 1, 2])
    b = C[:, :, 0] / np.sqrt(products)[:, None]
    b[:, 0] = np.sqrt(products)
    seed = names.index(launch)
    V = b / np.sqrt(abs(b[seed]))
    error = float(np.linalg.norm(V.conj().T @ V - np.eye(7), ord=2))
    if error > 1e-6:
        raise ValueError("Release does not fit the seven-mode comparison")
    a, _, c = np.linalg.svd(V)
    V = a @ c
    w = abs(V) ** 2
    # The conjugation choice has no effect on the monitored positions.
    hypotheses = [
        r.response(w, s * phi, 1, record["pilot_delay"])[seed] for s in (1, -1)
    ]
    (s,) = [
        v
        for v, y in zip((1, -1), hypotheses, strict=True)
        if abs(record["pilot"] / SCALE - y) < 1e-7
    ]
    if s < 0:
        V = V.conj()
        phi = -phi
    p, weights = r.prepare(w, phi)
    if min(p) < 0:
        raise ValueError("Unattainable clock reference")
    # Apply the modular step from the inferred hit lottery and exact
    # stationary diagonal. Relative mode phases only, no common energy.
    U = (V * np.exp(-1j * r.TEST * np.log(w.T @ p))) @ V.conj().T
    return U, {
        "training_interval": [origin, origin + SIZE - 1],
        "reporters": sorted({i for i, j in edges}),
        "least_sample_singular": float(sigma),
        "root_error": cert["root_error"],
        "minimum_coefficient": float(min(abs(C[:, i, j]).min() for i, j in d.PAIRS)),
        "unitarity_error_before_projection": error,
        "pilot_alternatives": hypotheses,
        "hit_lottery": p.tolist(),
        "duration": r.TEST,
        "phase": phi.tolist(),
        "weight_floor": float(min(weights)),
    }


def predict(U, paths):
    a = abs(np.linalg.matrix_power(U, 19)[:, 6]) ** 2
    T = abs(U.T) ** 2
    return a[paths[:, 0]] * np.prod(T[paths[:, :-1], paths[:, 1:]], axis=1)


def run():
    data = json.loads(SIGNALS.read_bytes())
    source = data["source"]
    records = t.load("pace_track")
    clock = t.load("pace_clock")
    assert source == records["source"] == clock["source"] and data["scale"] == SCALE
    possible = t.domain(source)
    results = []
    fields = []
    for i, q in enumerate(data["teams"]):
        U, info = recover(q, source["holders"], source["holders"][6])
        fields.append(U)
        # The terminal inversions are complete before opening the other checks.
        prob = predict(U, possible)
        g = t.load("pace_frame")["panels"][i]
        eq, always, _, _ = t.classification(possible, g)
        checks = {
            k: float(prob[m].sum())
            for k, m in (("equal", eq), ("any_positive_durations", always))
        }
        err = max(
            abs(np.asarray(info["hit_lottery"]) - clock["example"]["hit_lottery"])
        )
        results.append(
            {
                **info,
                "law_mass": float(prob.sum()),
                "predictions": checks,
                "held_lottery_max_error": float(err),
            }
        )
    assert not set(results[0]["reporters"]) & set(results[1]["reporters"])
    return {
        "source": source,
        "scope": "Predictions from disjoint delays and receivers on the calibrated symmetric sector. The integer lift and t=10 specify the chosen modular clock. No duration in SI is implied.",
        "input_sha256": t.digest(SIGNALS),
        "panels": results,
        "largest_word_discrepancy": float(
            np.max(abs(predict(fields[0], possible) - predict(fields[1], possible)))
        ),
    }


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            generate() if "--sample" in sys.argv else run(), indent=1, allow_nan=False
        )
    )

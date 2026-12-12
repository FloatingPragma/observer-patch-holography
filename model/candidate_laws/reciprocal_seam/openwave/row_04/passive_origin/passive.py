"""Calibrate a phase at the source, then predict independent distant counts."""

from itertools import combinations
from math import acos, ceil, cos, exp, log, sqrt
from pathlib import Path
import argparse
import json
import numpy as np

from ..equal_visit import acquire as src
from ..local_flight import local
from ..source_resolve import resolve

HERE = Path(__file__).resolve().parent
PRECISION = 0.003
ANGLE = 0.005
SD = 0.01
ERR = local.ERR + local.CAL + 3e-6


def sharp(f, key):
    # Record the receiver contrast after each sharp history and c1 stay.
    e = f.edges.index(key)
    E = np.zeros(len(f.edges))
    phi = np.zeros(len(f.area))
    E[e] = 3

    def advance():
        phi[:] -= f.c.T @ E / 3
        E[:] += f.c @ (phi / f.area) / 3

    advance()
    E[e] -= 3
    out = []
    for _ in range(local.SLOTS[-1] + max(src.WAITS) + 1):
        out.append(E[f.edges.index(local.PAIR)])
        advance()
    return np.array(out)


def one(s, coherence=1.0, projection=1.0):
    # Probability of one in the nominated mode. May include other quanta
    # for projection < 1, furnishing the upper test for mismatched copies.
    return s * projection * exp(-s * projection) / (2 * (1 - exp(-s / 2) * coherence))


def lower(p):
    return local.bounds(p / local.W1, 1 / local.W0, ERR)[0]


def upper(p):
    return local.bounds(p / local.W1, 0, ERR)[1]


def record(f, edge, D, key, pulses, calibration):
    G, J, cross = calibration
    e = f.edges.index(key)
    x, y = key
    pool = [k for k in range(80) if k not in key]
    guards = np.array(list(combinations(pool, 3)))
    # Unit dipole susceptibility. Its three-arm background can vary on
    # every opening. Only the simulated source pointer sees the response.
    B = D.toarray()
    p = np.linalg.solve((B @ B.T)[1:, 1:], B[1:, e])
    p = np.r_[0.0, p]
    stationary = p[guards].sum(axis=1) - 3 * p[x]
    phase = -(9 + 6 * stationary) / 108
    assert -3 <= stationary.min() <= stationary.max() <= 0
    d = pulses[key]
    s = float(np.vdot(d, d).real)
    visibility = exp(-s / 2)
    blank = (1 + visibility * np.sin(phase)) / 2
    applied = -(2 * blank - 1)
    residual = phase + applied
    assert np.max(abs(residual)) + PRECISION + 0.0004 < ANGLE
    assert s < 0.03514 and 2 * sqrt(s) > 0.14 and s / (2 * (1 - visibility)) < 2
    # Largest admissible angular discrepancy to reach 94% even ideally.
    limit = acos((1 - s * exp(-s) / 1.88) / visibility)
    lo = int(phase.argmin())
    hi = int(phase.argmax())
    span = phase[hi] - phase[lo]
    midpoint = span / 2
    assert 2 * limit < span
    uncovered = one(s, np.cos(phase))
    fixed = one(s, cos(midpoint))
    assert fixed < 0.94
    good = one(s, cos(ANGLE))
    late = exp(-0.5 * (SD / 18) ** 2)
    probs = one(s)
    # Coherent incoming write with no inverse. Even on the transferred
    # branch alone its single-quantum probability cannot exceed 1/e.
    alpha = 3 * f.write[:, e]
    bare = np.vdot(alpha, alpha).real
    trace = sharp(f, key)
    h = trace[local.SLOTS].round(13)
    A = f.field[edge] * f.phase[None, :] ** local.SLOTS[:, None]
    assert np.max(abs(h - 2 * (A @ d).real)) < 1e-10
    moved = []
    for n in src.WAITS:
        frame = local.calibration(G, J, cross[n], h)
        estimated = A.conj().T @ frame
        target = d * f.phase**n / sqrt(s)
        np.testing.assert_allclose(
            estimated[:, :2], np.column_stack((target, 1j * target)), atol=1e-8, rtol=0
        )
        np.testing.assert_allclose(
            trace[n + local.SLOTS], cross[n] @ np.linalg.solve(G, h), atol=1e-9, rtol=0
        )
        a = abs(np.vdot(target, d)) ** 2 / s
        moved.append(up(upper(one(s, 1.0, a))))
    wrong = max(
        upper(
            one(
                float(np.vdot(z, z).real),
                1.0,
                abs(np.vdot(z, d)) ** 2 / (s * np.vdot(z, z).real),
            )
        )
        for k, z in pulses.items()
        if k != key
    )
    assert moved[2] < 0.31 and wrong < 0.06 and lower(good) > 0.96
    return dict(
        owners=list(key),
        placements=len(guards),
        extrema=[
            dict(
                guards=guards[k].tolist(),
                steady=rd(stationary[k]),
                phase=rd(phase[k]),
                blank_quarter=rd(blank[k]),
            )
            for k in [lo, hi]
        ],
        norm_squared=rd(s),
        visibility=rd(visibility),
        calibration_bias_upper=up(max(abs(residual))),
        fixed_phase_best=rd(fixed),
        unadjusted_below_94=int(np.sum(uncovered < 0.94)),
        rate_min=down((1 - visibility) / 4),
        rate_max=up((1 - visibility * cos(ANGLE)) / 4),
        exactly_one=rd(probs),
        one_sign_min=down(good / local.W1),
        packet_lower=down(lower(good)),
        late_rate=rd((1 - visibility * late) / 8),
        late_packet_lower=down(lower(one(s, late))),
        frozen_upper=moved,
        other_upper=up(wrong),
        marked_upper=up(upper(one(s, 0))),
        unclosed_any_one=rd(bare * exp(-bare) / 2),
    )


def rd(x):
    return round(float(x), 10)


def down(x):
    return rd(x - 1e-10)


def up(x):
    return rd(x + 1e-10)


def run(mounted=False):
    src.check_operations()
    t, c, a, D, strict, sha = src.chart(1, mounted)
    prev = resolve.HERE / "result.json"
    old = json.loads(prev.read_bytes())
    assert sha == old["archive_sha256"] and old["manifest_sha256"] == src.PINS[0]
    assert strict == {(1, 3): 1, (10, 11): 1, (25, 66): 1}
    assert PRECISION + 0.0004 + 0.03514 / 24 + 1 / (6 * 12**3) < ANGLE
    f = local.Field(c.toarray(), a, t.seams, 1)
    edge = t.seams.index(local.PAIR)
    calibration = local.decode(*local.pulse_bank(f, edge))
    pulses = {
        pair: 3 * (f.phase - 1) * f.write[:, t.seams.index(pair)] for pair in strict
    }
    rows = [record(f, edge, D, k, pulses, calibration) for k in sorted(strict)]
    return dict(
        release=old["release"],
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        filter_sha256=src.digest(prev),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        receiver=list(local.PAIR),
        waits=src.WAITS,
        source_sign_error=PRECISION,
        phase_error=ANGLE,
        calibration_trials=ceil(2 * log(6 / 0.01) / PRECISION**2),
        late_pointer_sd=SD,
        detector_sign_error=rd(ERR),
        empty_sign=0.5,
        records=rows,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    report = run(args.archive)
    path = HERE / "result.json"
    if args.write:
        path.write_text(json.dumps(report, indent=2) + "\n")
    assert report == json.loads(path.read_bytes())
    print("Three controlled single-return sources checked.")

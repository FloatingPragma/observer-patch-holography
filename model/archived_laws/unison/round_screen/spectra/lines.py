"""Conditional optical poles of the equatorial covariance, see ../LATITUDE.md.

Each row is one sorted constituent tuple and one angular coefficient.
Indistinguishable permutations are summed. Near-coincident frequencies from
different tuples remain explicit predictions, not separately resolved peaks.
No continuum frequency or expected strength is used in this decoder.
"""

from math import fsum, isfinite, pi, prod

import numpy as np

from .. import bands, geometry, latitude, response


def _check(data, delta, ell, training=64):
    """Practical screens for a single-line fit, not statistical error bars."""
    rows = [data[name][ell] for name in ("rate", "close")]
    if not all(isfinite(float(r[key])) for r in rows
               for key in ("energy", "power", "early", "late")):
        raise ValueError(f"nonfinite response fit at degree {ell}")
    flags = []
    if any(not 0 < delta * r["energy"] < pi for r in rows):
        flags.append("frequency_out_of_band")
    if any(r["power"] <= 0 for r in rows):
        flags.append("nonpositive_power")
    if any(not 0 <= r["early"] <= 0.05 for r in rows):
        flags.append("training_error")
    if any(not 0 <= r["late"] <= 0.05 for r in rows):
        flags.append("held_error")
    if min(delta * r["energy"] for r in rows) * training < 0.3:
        flags.append("short_phase_span")
    for key, limit in (("energy", 0.02), ("power", 0.10)):
        a, b = [r[key] for r in rows]
        if abs(a - b) > limit * max(abs(a), abs(b)):
            flags.append("detector_" + key)
    return flags


def read(data, delta, *, ages=None, max_degree=4, training=64):
    """Decode response.read(log,tape,offset), with delta = H SPEED / radius.

    omega is in radians per active write. weight multiplies the Legendre
    polynomial at the equator, in units 1/(4π²R²) for alpha, 1/(4π²R⁴)
    for the normal derivative beta. The primary readers are rate for alpha,
    closing pin for beta. The swapped values use the opposite detector
    on the same trial. early and late are worst constituent waveform errors.
    Report every tuple, including failed screens. Unknown sample depth is
    flagged. Count launch as age one. The default training window is 64.
    """
    delta = float(delta)
    if not isfinite(delta) or delta <= 0:
        raise ValueError("need a positive optical step from the supplied chart")
    if not isinstance(max_degree, int) or not 0 <= max_degree <= latitude.LIMIT:
        raise ValueError("requested degrees exceed calibrated angular support")
    if training < 12:
        raise ValueError("need at least 12 training ages")
    if ages is not None and ages <= training:
        raise ValueError("no held ages after training writes")
    if any(len(data[k]) <= max_degree for k in ("rate", "close")):
        raise ValueError("too few fitted harmonics")
    checks = [_check(data, delta, j, training) for j in range(max_degree + 1)]
    out = []
    for order, parity, channel, primary, swap in (
        (2, "even", "alpha", "rate", "close"),
        (4, "odd", "beta", "close", "rate"),
    ):
        indices, coupling, _, groups = latitude._table(order)
        for group in np.unique(groups):
            selected = groups == group
            modes = sorted(map(int, indices[selected][0]))
            degree = sum(modes) + order // 2 - 1
            if degree > max_degree:
                continue
            # _table contains only angular Legendre products and fixed Wick
            # normalizations in these columns. Discard its latitude profiles.
            total = coupling[selected].sum(axis=0)
            fits = [data[k][j] for k in (primary, swap) for j in modes]
            flags = {flag for j in modes for flag in checks[j]}
            if ages is None:
                flags.add("unknown_held_length")
            elif ages < training + 8:
                flags.add("short_holdout")
            omega, omega_swap = [
                delta * fsum(data[k][j]["energy"] for j in modes)
                for k in (primary, swap)
            ]
            if max(omega, omega_swap) >= pi:
                flags.add("sum_above_nyquist")
            for (_, ell), c in zip(latitude.LINES, total):
                if c <= 0:
                    continue
                weight, weight_swap = [
                    float(c) * prod(float(data[k][j]["power"]) for j in modes)
                    for k in (primary, swap)
                ]
                if not all(map(isfinite, (omega, omega_swap, weight, weight_swap))):
                    raise ValueError("nonfinite inferred line")
                out.append(dict(
                    degree=degree, ell=int(ell), parity=parity, channel=channel,
                    modes=modes, omega=omega, weight=weight,
                    omega_swap=omega_swap, weight_swap=weight_swap,
                    early=max(float(r["early"]) for r in fits),
                    late=max(float(r["late"]) for r in fits),
                    valid=not flags, flags=sorted(flags),
                ))
    return sorted(out, key=lambda r: (r["degree"], r["ell"], r["modes"]))


def measure(log, tape, offset=0, *, max_degree=4):
    """Convenience entry point for verified, delivered rate packets."""
    ages = len(tape["rate"]) - offset
    if offset < 0 or ages <= 64:
        raise ValueError("need a launch and more than 64 active writes")
    delta = bands.H * bands.SPEED / geometry.chart(log["faces"]).radius
    return read(response.read(log, tape, offset), delta,
                ages=ages, max_degree=max_degree)

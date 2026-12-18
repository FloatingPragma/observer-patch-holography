"""Calibrate the local optical step from delivered pins and rates."""

import json
from hashlib import sha256
from math import exp, sqrt
from statistics import NormalDist

import numpy as np
from scipy.special import eval_legendre

from ..unison import record_law
from ..unison.round_screen import bands, field, latitude, quiet, radar, response
from ..unison.round_screen import receive as arc
from . import receive

WIDTH = 32


def step(tape, coverage=0.95):
    """One predictable projection per commit. Requires only the rate bundle."""
    if not 0 < coverage < 1:
        raise ValueError("invalid confidence level")
    rate = tape["rate"]
    launches = np.flatnonzero(np.any(rate[:, :, 3] != 0, axis=1))
    if not len(launches):
        raise ValueError("no impulse")
    offset = int(launches[0])
    block = rate[offset : offset + WIDTH]
    if len(block) != WIDTH or not np.isfinite(block).all():
        raise ValueError("incomplete optical window")
    directions = np.vstack((block[0, :, 3], block[:-1, :, 1]))
    size = np.linalg.norm(directions, axis=1)
    directions[size == 0, 0] = 1.0
    w = directions / np.where(size == 0, 1.0, size)[:, None]
    x = float(np.sum(w * block[:, :, 1]))
    y = float(np.sum(w * (block[:, :, 2] - block[:, :, 0])))

    def interval(level):
        z = NormalDist().inv_cdf((1 + level) / 2)
        c = z * z * WIDTH
        den = x * x - 3 * c
        if den <= 0:
            raise ValueError("unbounded optical interval")
        center = 2 * x * y / den
        error = 2 * sqrt(c * (6 * den + 3 * y * y)) / den
        return [center - error, center + error]

    return dict(
        launch=offset + 1,
        width=WIDTH,
        rate=x,
        pin_difference=y,
        interval95=interval(0.95),
        coverage=coverage,
        interval=interval(coverage),
        du=2 * y / x,
    )


def _field_digest(tape):
    """One diagnostic digest. The transfer itself compares all bytes directly."""
    digest = sha256()
    for name in sorted(tape):
        array = tape[name]
        digest.update(str((name, array.shape, array.dtype.str)).encode())
        digest.update(array.tobytes())
    return digest.hexdigest()


def _same(log, tape, base, reference):
    if log != base or set(tape) != set(reference):
        raise ValueError("different repairs or fields")
    for name, array in tape.items():
        other = reference[name]
        if (
            array.dtype != other.dtype
            or array.shape != other.shape
            or array.tobytes() != other.tobytes()
        ):
            raise ValueError(f"different {name} records")


def _false_alarm(k, force, contrast, a, b):
    """Probability upper bound before replies, at fixed exogenous load path."""
    s = bands.S
    x, p = np.zeros_like(k), np.zeros_like(k)
    xx, xp, pp = np.full_like(k, 1.5), np.zeros_like(k), np.full_like(k, 1.5)
    distances = []
    for d in force:
        p = p + a * x + d
        pp = pp + 2 * a * xp + a * a * xx + s * k / 4
        xp = xp + a * xx
        sd = sqrt((contrast**2) @ (pp + 1 / (2 * s)))
        distances.append((radar.TRIGGER - abs(p @ contrast)) / sd)
        x = x + b * p
        xx = xx + 2 * b * xp + b * b * pp + s / 2
        xp = xp + b * pp
        p = p + a * x
        pp = pp + 2 * a * xp + a * a * xx + s * k / 4
        xp = xp + a * xx
    z = float(min(distances))
    return min(1.0, 2 * len(force) * exp(-(max(0.0, z) ** 2) / 2))


def _prefix(log, tape, offset, surface):
    system = bands.modes(surface)
    k, v, B = system
    y, p, z, d, launch = bands.project(log, tape, surface, system)[1:]
    if launch[:offset].any():
        raise ValueError("active drive before prefix ended")
    stream = np.stack((y, p, z, d))[:, :offset]
    raw = field.panel(k[: bands.N], surface.radius, [stream])
    flux = arc.loads(log, tape)[:offset]
    forcing = (flux @ B[: flux.shape[1]]) @ v
    i, j = log["faces"][radar.B][:2]
    contrast = v[i] - v[j]
    a, b = -bands.H * k / 2, np.full_like(k, bands.H)
    alarm = _false_alarm(k, forcing, contrast, a, b)
    rows = []
    for row in raw["rows"]:
        if row["passes"] != [offset]:
            continue
        count = (1 + row["degree"]) ** 2
        aa, bb = a.copy(), b.copy()
        aa[:count], bb[:count] = record_law.rotation(
            field.frequencies(surface.radius, count)
        )
        other = _false_alarm(k, forcing, contrast, aa, bb)
        rows.append(
            dict(
                **row,
                comparison_alarm_upper=other,
                adaptive_tv_upper=min(
                    1.0,
                    float(
                        np.nextafter(row["wave"]["tv_upper"] + alarm + other, np.inf)
                    ),
                ),
            )
        )
    result = quiet.read(log, tape, None)
    q = result["quiet"][-1]
    checks = [
        dict(
            dof=c["dimensions"],
            chi2=c["chi2"],
            lower_tail=1 - c["upper_tail"],
            excess_upper95=c["extra_one_sided_95"],
        )
        for c in result["check"]
    ]
    return dict(
        prefix=offset,
        source_alarm_upper=alarm,
        comparison=rows,
        occupation=q["total"],
        max_quadrature_error=q["max_quadrature_error"],
        vacuum_tv_upper=q["vacuum_tv_upper"],
        later=checks,
    )


def _fits(log, tape, surface, cal, train):
    """Two separate angular fits, requiring no scalar or presumed width."""
    offset = cal["launch"] - 1
    rate = tape["rate"][offset:]
    source = log["faces"][0][0]
    impulse = rate[0, source, 3]
    if impulse <= 0:
        raise ValueError("no positive impulse at home 0")
    x = surface.xyz @ surface.xyz[source]
    projection = np.array([eval_legendre(ell, x) for ell in range(5)]) * np.sqrt(
        surface.area / surface.area[source]
    )
    data = {}
    for channel, key in [(1, "rate"), (2, "close")]:
        rows = []
        for signal in (rate[:, :, channel] @ projection.T / impulse).T:
            theta, amp, first, held = response.fit(signal, channel == 2, training=train)
            rows.append(dict(theta=theta, amplitude=amp, train=first, held=held))
        data[key] = rows
    return data


def _readings(fits, du, scale=1.0):
    """Infer the two Wick families from different fitted response columns."""
    data = {}
    for key, rows in fits.items():
        out = []
        for ell, row in enumerate(rows):
            e = row["theta"] / du
            gain = (ell + 0.5) / e if key == "rate" else (2 * ell + 1) * scale
            out.append(dict(energy=e, power=gain * row["amplitude"]))
        data[key] = out
    n, ell = np.array(latitude.LINES).T
    factor = (n + 1) * (n + 2) - ell * (ell + 1)
    for tag, f, g in (("forward", "rate", "close"), ("reverse", "close", "rate")):
        square, u = response.line(data, f, 2)
        fourth, v = response.line(data, g, 4)
        data[tag] = dict(
            ratio=(fourth / (square * factor)).tolist(), depth=(u + v).tolist()
        )
    return data


def _report(log, tape, train):
    cal = step(tape, coverage=0.995)
    surface = bands.chart(log["faces"])
    nominal = bands.H * bands.SPEED / surface.radius
    fits = _fits(log, tape, surface, cal, train)
    # Discrete two-line spacing removes a common squared pin contribution.
    spacing = {}
    for name, rows in fits.items():
        w = np.array([a["theta"] for a in rows[:2]])
        spacing[name] = float(sqrt(2 * np.diff(np.sin(w / 2) ** 2)[0]))
    measured = _readings(fits, cal["du"])
    declared = _readings(fits, nominal)
    wrong = _readings(fits, cal["du"], 1.125)

    def discrepancy(data):
        return max(
            abs(x - 1) for key in ("forward", "reverse") for x in data[key]["ratio"]
        )

    return dict(
        calibration=cal,
        nominal=nominal,
        spacing=spacing,
        training=train,
        held=log["passes"] - cal["launch"] + 1 - train,
        fits=fits,
        measured=measured,
        nominal_inference=declared,
        mismatch=discrepancy(measured),
        interval_mismatch=max(
            discrepancy(_readings(fits, d)) for d in cal["interval95"]
        ),
        interval995_mismatch=max(
            discrepancy(_readings(fits, d)) for d in cal["interval"]
        ),
        wrong_gain_forward_min=min(wrong["forward"]["ratio"]),
        wrong_gain_reverse_max=max(wrong["reverse"]["ratio"]),
    )


def audit():
    log0, tape0, pair = arc.both("series")
    base = dict(
        receipts=pair,
        records_sha256=log0["records_sha256"],
        field_sha256=_field_digest(tape0),
    )
    evidence = dict(arc=base)
    for name in ("rise", "vacuum", "early", "late", "horizon"):
        log, tape, _, receipts, *_ = receive.load(name)
        shared = name in ("early", "late", "horizon")
        if shared:
            _same(log, tape, log0, tape0)
        elif name == "rise":
            original = log, tape
        else:
            _same(log, tape, *original)
        evidence[name] = dict(
            receipts=receipts,
            records_sha256=log["records_sha256"],
            field_sha256=_field_digest(tape),
            same_as_arc=shared,
        )
        if name == "rise":
            first = _report(log, tape, 24)
        if name == "early":
            common = _report(log, tape, 64)
            prefix = _prefix(
                log,
                tape,
                common["calibration"]["launch"] - 1,
                bands.chart(log["faces"]),
            )
    return dict(
        inboxes=evidence, rise=first, early_late=common, early_late_quiet=prefix
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))

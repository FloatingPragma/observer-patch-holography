"""A two-meter measurement of the source, without computing the source trajectory."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import spherical_jn
from scipy.stats import chi2, ncx2

from ...unison import versions
from ...unison_loom import relativity as kg
from .. import clock_trial, trial_booking
from ..causal_clock import placement
from ..dipole_clock import radius, validation, wall

HERE = Path(__file__).parent
FRESH = "d8e4e47415ddb7027f316b901c6c3793da80dee05be96cf9b97e47ffe25c14a1"
LOOM = "4c55fa997e261e58d8292a86bb419410ae24ace64e9db4fa3e357d69efffe49a"
PINS = dict(neutral=radius.PIN, check=validation.PIN, fresh=FRESH)
TAIL = 0.01 / (23 * 2 * 5)
SHAPE = 6 * np.sqrt(5) / 7


def manifest(base, pin):
    if trial_booking.digest(base / "manifest.json") != pin:
        raise ValueError("changed preparation")
    return json.loads((base / "manifest.json").read_bytes())


def receipts(panel):
    if panel != "fresh":
        yield from radius.receipts(panel, PINS[panel])
        return
    bases = [HERE / "fresh" / n for n in ("spindle", "loom")]
    a, b = [manifest(base, pin) for base, pin in zip(bases, (FRESH, LOOM), strict=True)]
    if list(a) != list(b):
        raise ValueError("unpaired openings")
    for key in a:
        readings = []
        for base, book in zip(bases, (a, b), strict=True):
            row = book[key]
            folder = base / "records" / key
            info, tape, signs = clock_trial.read(base, key, row)
            with (
                np.load(folder / "pass.npz") as t,
                np.load(folder / "versions.npz") as r,
            ):
                versions.audit(
                    json.loads((folder / "home.json").read_bytes()), dict(t), dict(r)
                )
            readings.append((info, tape, signs))
        (info, tape, signs), (control, other, hands) = readings
        if (
            info != control
            or tape.keys() != other.keys()
            or set(info["final_loads"]) != {1}
        ):
            raise ValueError("control histories")
        for col, v in tape.items():
            np.testing.assert_array_equal(v, other[col], strict=True)
        np.testing.assert_array_equal(signs == 0, hands == 0)
        *_, seals = placement.inspect(bases[0] / "records" / key, a[key])
        seals.update(changed_signs=int((signs != hands).sum()))
        yield key, info, tape, seals


def calibration(inst):
    k = np.array([inst["k"][kg.band(d)].mean() for d in (1, 2)])
    model = wall.calibrate(k)
    factors = []
    for ell, q in enumerate(model["roots"][:2], 1):
        phase = q * model["speed"]
        B2 = k[ell - 1] ** 2 * phase / np.sin(phase)
        r2 = quad(lambda r: (r * spherical_jn(ell, r * q)) ** 2, 0.0, 1.0)[0]
        factors.append(spherical_jn(ell, q) ** 2 / (4 * np.pi * r2 * B2))
    return dict(model=model, mean_square=factors)


def projected(info, tape):
    # Project only electric samples, with the layout delivered by each receiver.
    inst = kg.instrument(
        dict(
            faces=info["faces"],
            neighbors=info["neighbors"],
            level=info["level"],
            partners=info["partners"],
        )
    )
    P = inst["P"][:, :8]
    np.testing.assert_allclose(P.T @ P, np.eye(8), atol=1.0e-11)
    close = tape["close"] @ P
    before = (tape["lo"] + tape["hi"]) @ P / 2
    return calibration(inst), close[:-1], before[1:], before[0]


def measure(a, b, blank):
    if not len(a) or a.shape != b.shape:
        raise ValueError("no pairs or mismatched shapes")
    return dict(
        labels=len(a),
        df=a.size,
        blank_df=blank.size,
        close=np.sum(a * a) / 3,
        following=np.sum(b * b) / 3,
        cross=np.sum(a * b),
        signal=np.sum((a + b) ** 2) / 6,
        difference=np.sum((a - b) ** 2) / 6,
        blank=np.sum(blank**2) / 3,
    )


def limits(score, df, tail=TAIL):
    """Invert a noncentral chi-square at fixed observed statistic."""
    if score <= chi2.ppf(tail, df):
        # An unusually small score rejects even zero on the low side.
        return 0.0, None
    high = max(score * 2, df, 1)
    while ncx2.cdf(score, df, high) > tail:
        high *= 2
    hi = brentq(lambda nc: ncx2.cdf(score, df, nc) - tail, 0.0, high)
    lo = 0.0
    if chi2.sf(score, df) < tail:
        lo = brentq(lambda nc: ncx2.sf(score, df, nc) - tail, 0.0, high)
    return lo, hi


def summarize(rows, scale, ell):
    x = {k: sum(r[k] for r in rows) for k in rows[0]}
    df = x["df"]
    low, hi = limits(x["signal"], df)
    if hi is None:
        raise ArithmeticError("empty power interval")
    gain = 1.5 * scale / x["labels"]
    diff = x["difference"]
    return dict(
        raw=x,
        cross_mean=scale * x["cross"] / x["labels"],
        power=[gain * low, gain * hi],
        required=SHAPE * gain * low if ell == 2 else None,
        p_zero=chi2.sf(x["signal"], df),
        p_noise=min(chi2.cdf(diff, df), chi2.sf(diff, df)),
        p_blank=chi2.sf(x["blank"], x["blank_df"]),
    )


def report():
    out = dict(pins=PINS, loom=LOOM, tail=TAIL, panels={})
    for panel in PINS:
        cases = {}
        for key, info, tape, seals in receipts(panel):
            cal, a, b, blank = projected(info, tape)
            if "calibration" not in out:
                out["calibration"] = cal
            np.testing.assert_allclose(
                cal["mean_square"], out["calibration"]["mean_square"], rtol=1.0e-12
            )
            bands = {}
            for ell, scale in enumerate(cal["mean_square"], 1):
                cut = kg.band(ell)
                bands[str(ell)] = summarize(
                    [measure(a[:, cut], b[:, cut], blank[cut])], scale, ell
                )
            cases[key] = dict(coverage=seals, bands=bands)
            print(key, len(a), bands["2"]["power"], flush=True)
        pool = {
            str(ell): summarize(
                [r["bands"][str(ell)]["raw"] for r in cases.values()], scale, ell
            )
            for ell, scale in enumerate(cal["mean_square"], 1)
        }
        out["panels"][panel] = dict(cases=cases, pool=pool)
    return out


if __name__ == "__main__":
    result = report()
    (HERE / "power.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )

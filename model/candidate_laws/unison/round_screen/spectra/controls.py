"""Arc frequency controls from the two delivered time profiles in campaign JSON.

Only the reports, trial identifiers, window lengths and receipt metadata enter.
No chart radius, stored frequency, spectral weight or accepted line is read.
All angular frequencies are in radians per active write. With one write set to
one Planck time, a squared rest-frequency intercept is in Planck mass squared.
"""

from functools import lru_cache
from itertools import combinations_with_replacement
from math import fsum, pi, sin
from statistics import median

import numpy as np
from scipy.optimize import minimize_scalar


@lru_cache(maxsize=8)
def _bank(train, pin):
    age = np.arange(1, train + 1) - (0 if pin else 0.5)
    theta = np.arange(1, 4096) * (pi / 4096)
    bank = (np.sin if pin else np.cos)(theta[:, None] * age)
    return age, theta, bank / np.linalg.norm(bank, axis=1)[:, None]


def _frequency(y, train, pin):
    """Matched-filter search over the open Nyquist interval. Free signed gain."""
    x = y[:train]
    tail = y[train:]
    if not np.linalg.norm(x) or not np.linalg.norm(tail):
        return None
    age, grid, bank = _bank(train, pin)
    j = int(np.argmax(abs(np.einsum("ij,j->i", bank, x))))
    if j in (0, len(grid) - 1):
        return None
    wave = np.sin if pin else np.cos

    def loss(omega):
        u = wave(omega * age)
        d = x - u * ((u @ x) / (u @ u))
        return d @ d

    opt = minimize_scalar(loss, method="bounded", bounds=(grid[j-1], grid[j+1]),
                          options={"xatol": 1e-13})
    if not opt.success:
        return None
    omega = float(opt.x)
    u = wave(omega * age)
    amplitude = float((u @ x) / (u @ u))
    pred = amplitude * wave(omega * (age[-1] + np.arange(1, len(tail) + 1)))
    return dict(theta=omega, amplitude=amplitude,
                training_error=float(np.sqrt(opt.fun) / np.linalg.norm(x)),
                held_error=float(np.linalg.norm(tail - pred) / np.linalg.norm(tail)))


def _profiles(reports, train):
    out = []
    for ell, (r, c) in enumerate(zip(*reports, strict=True)):
        rate = _frequency(r, train, False)
        close = _frequency(c, train, True)
        pair = (rate, close)
        flags = []
        if None in pair:
            flags.append("unresolved")
        else:
            if any(v["amplitude"] <= 0 for v in pair):
                flags.append("sign")
            if min(v["theta"] for v in pair) * train < 0.3:
                flags.append("short_phase")
            if max(v["training_error"] for v in pair) > 0.05:
                flags.append("training")
            if max(v["held_error"] for v in pair) > 0.05:
                flags.append("held")
            a, b = (v["theta"] for v in pair)
            if abs(a-b) > 0.02 * max(a, b):
                flags.append("detector")
        out.append(dict(ell=ell, rate=rate, close=close, flags=flags))
    return out


def _poles(modes):
    """Keep each usable constituent tuple once, irrespective of angular projections."""
    out = {}
    for order in (2, 4):
        for js in combinations_with_replacement(range(len(modes)), order):
            n = sum(js) + order // 2 - 1
            if n > 4 or any(modes[j]["flags"] for j in js):
                continue
            rate, close = (fsum(modes[j][k]["theta"] for j in js)
                           for k in ("rate", "close"))
            if max(rate, close) >= pi:
                continue
            key = ("alpha" if order == 2 else "beta") + "_" + "".join(map(str, js))
            out[key] = dict(n=n, rate=rate, close=close)
    return out


def _trial(row):
    n, train = row["passes"], row["train"]
    first, last = (row["receipts"][k] for k in ("first", "last"))
    if not first["active_sha256"] or first["active_sha256"] != last["active_sha256"]:
        raise ValueError("different active histories")
    reports = np.asarray([row["reports"][k] for k in ("rate", "close")], dtype=float)
    if reports.shape != (2, 5, n) or not np.isfinite(reports).all():
        raise ValueError("expected two finite five-degree profiles")
    out = dict(level=row["level"], seed=row["seed"], passes=n, train=train,
               active_sha256=first["active_sha256"], profiles=[], shuffled=[],
               delta_from_monopole=None, poles={}, gap_squared=None)
    if train < 12 or n - train < 8:
        return dict(out, reason="short record")
    rng = np.random.default_rng([row["level"], row["seed"], 19037])
    # Common permutation preserves each contemporaneous vector, the detector
    # pairing, and the training/held boundary. Refit from scratch.
    perm = np.r_[rng.permutation(train), train + rng.permutation(n - train)]
    modes = out["profiles"] = _profiles(reports, train)
    out["shuffled"] = _profiles(reports[:, :, perm], train)
    poles = out["poles"] = _poles(modes)
    if not modes[0]["flags"]:
        # Arc's uniform mode obeys theta_0 = 2 asin(delta/4). This one
        # calibration never sets a frequency in either profile fit.
        delta = out["delta_from_monopole"] = 4 * sin(modes[0]["rate"]["theta"] / 2)
        for m in modes[1:]:
            if m["close"] is not None:
                measured = m["close"]["theta"] / delta
                m["held_optical_frequency"] = measured
                m["fractional_departure"] = measured / (m["ell"] + 0.5) - 1
    # Eliminate the unknown optical size between *disjoint* angular inputs.
    # k=1 and k=3 in omega_k² = k² delta² + gap². The monopole calibration
    # above plays no part in this test. Both columns belong to one launch.
    if "alpha_00" in poles and "alpha_11" in poles:
        out["gap_squared"] = {
            k: (9 * poles["alpha_00"][k]**2 - poles["alpha_11"][k]**2) / 8
            for k in ("rate", "close")
        }
    return out


def _level(level, trials):
    eligible = [r for r in trials if r["profiles"]]
    values = [r["delta_from_monopole"] for r in eligible if r["delta_from_monopole"]]
    poles = {}
    for key in sorted({k for r in eligible for k in r["poles"]}):
        rows = [r["poles"][key] for r in eligible if key in r["poles"]]
        # Detector spread is a diagnostic. It is not a confidence interval.
        poles[key] = dict(n=rows[0]["n"], count=len(rows),
                          rate=median(r["rate"] for r in rows),
                          close=median(r["close"] for r in rows))
    return dict(level=level, trials=len(trials), eligible=len(eligible),
                profiles=5 * len(eligible),
                passed=sum(not m["flags"] for r in eligible for m in r["profiles"]),
                shuffled_passed=sum(not m["flags"] for r in eligible for m in r["shuffled"]),
                median_delta=median(values) if values else None, poles=poles)


def _contrast(coarse, fine):
    ratio = fine / coarse
    return dict(ratio=ratio, constant_error=abs(ratio - 1),
                halving_error=abs(ratio - 0.5),
                gap_squared=(4 * fine**2 - coarse**2) / 3)


def audit(rows):
    """Compare adjacent levels at fixed write duration. Keep all failed screens."""
    rows = sorted(rows, key=lambda r: (r["level"], r["seed"]))
    if len({(r["level"], r["seed"]) for r in rows}) != len(rows):
        raise ValueError("duplicate trial")
    trials = [_trial(r) for r in rows]
    levels = [_level(i, [r for r in trials if r["level"] == i])
              for i in sorted({r["level"] for r in trials})]
    adjacent = []
    for a, b in zip(levels, levels[1:]):
        if b["level"] != a["level"] + 1:
            continue
        common = sorted(a["poles"].keys() & b["poles"].keys())
        ratios = {key: {d: _contrast(a["poles"][key][d], b["poles"][key][d])
                        for d in ("rate", "close")} for key in common}
        adjacent.append(dict(coarse=a["level"], fine=b["level"], poles=ratios))
    return dict(
        trials=trials, levels=levels, adjacent=adjacent,
        units="radians per active write. Gap squared in Planck mass squared if one write is one Planck time.",
        scope="Derived sums of positive frequencies under the quiet Gaussian interpretation. Shared inputs give dependent lines.",
        control="Screen each degree on positive amplitude, phase span >= 0.3 rad, training and held errors <= 5%, detector theta difference <= 2%. No amplitude normalization test here.",
        interpretation="A fixed gap predicts a common positive squared intercept for the same modes. Pure size scaling predicts halving. Signed deviations also include lattice dispersion and finite fit errors.",
    )

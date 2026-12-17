"""Directed susceptibility in the two Wick channels of a regular patch.

Use a real order-six time pulse, full angular integral over planar
azimuth and positive q/E. No flight length or arrival time enters the
quadrature. The separate cardinal comparison checks every response.
"""

import json

import numpy as np
from scipy.special import j0, j1, roots_legendre

from .registration import HERE, digest

H = 1 / 8
BAND = 128
DIGITS = 10**7
LOCAL_DIGITS = 10**10
SCANS = np.arange(19, 44)
# Private lead of the second clock, planar separation, and two gains.
PAIRS = {"R": (3 / 128, 13 / 4, (3 / 4, 5 / 8)), "S": (-1 / 32, 4, (1 / 2, 7 / 8))}
FILTERS = {
    "plain": (0, 0),
    "left": (0.5, 0),
    "right": (0, 0.875),
    "same": (0.5, 0.875),
    "flip": (0.5, -0.875),
    "even": (0.5, 0.875),
}
WRITES = {"L": 2**76, "R": 3 * 2**74, "S": 5 * 2**73}


def branches(rho, n, m):
    e, w = roots_legendre(n)
    mu, v = roots_legendre(m)
    e = (1 + e) * BAND / 2
    mu = (1 + mu) / 2
    radial = w * (BAND / 2) * e * np.sinc(e * H / (2 * np.pi)) ** 12
    q = e[:, None] * mu
    p = e[:, None] * np.sqrt(1 - mu**2)
    base = j0(rho * p) * v / 2
    out = {}
    for k, (a, b) in FILTERS.items():
        # The derivative-pair measure carries q² relative to the
        # square pair. Each odd filter divides out one factor of q.
        f = np.cos(q * a) * np.cos(q * b)
        if k != "even":
            f += np.sin(q * a) * np.sin(q * b)
        out[k] = radial * np.sum(base * f, axis=1)
    return e, out


def transverse(rho, times, gain):
    # Two independent planar legs. For each leg integrate the azimuth
    # with weight sin²(phi), giving J1(r*rho)/(r*rho).
    e, w = roots_legendre(1792)
    u, v = roots_legendre(808)
    e = (1 + e) * 128
    r = e[:, None] * (1 + u) / 2
    t = e[:, None] - r
    radial = e * np.sum(v * r * t * j1(r * rho) * j1(t * rho), axis=1) / (2 * rho * rho)
    out = (
        2
        * gain
        * np.sin(times[:, None] * e)
        @ (128 * w * radial * np.sinc(e * H / (2 * np.pi)) ** 12)
    )
    return np.rint(LOCAL_DIGITS * out).astype(int).tolist()


def make(n=1024, m=352):
    trials = {}
    for h, (lead, rho, gains) in PAIRS.items():
        freq, functions = branches(rho, n, m)
        runs = {}
        for j, (sender, receiver) in enumerate([("L", h), (h, "L")]):
            times = SCANS * H - (-1) ** j * lead
            phases = np.exp(-1j * times[:, None] * freq)
            runs[sender] = {
                "receiver": receiver,
                "means": {},
                "correlation_control": {},
            }
            if sender == "L":
                runs[sender]["transverse"] = transverse(rho, times, gains[j])
            for k, f in functions.items():
                # Opposite nonselective kicks measure the first
                # derivative -2 Im W; Re W is a separate comparison.
                w = phases @ f
                response = -2 * gains[j] * w.imag
                runs[sender]["means"][k] = (
                    np.rint(DIGITS * response).astype(int).tolist()
                )
                runs[sender]["correlation_control"][k] = int(
                    np.rint(DIGITS * w[0].real)
                )
        trials[h] = runs
    return {
        "domain": "regular planar limit; signed derivatives of unconditional means",
        "input": digest(HERE / "seam_window.py"),
        "sectors": digest(HERE / "../conformal_path/normal_translation.py"),
        "order": 6,
        "quadrature": [n, m],
        "terminal_frequency": BAND,
        "digits": DIGITS,
        "local_digits": LOCAL_DIGITS,
        "local_writes_per_unit": WRITES,
        "local_waits": {h: [int(j) * w // 8 for j in SCANS] for h, w in WRITES.items()},
        "trials": trials,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))

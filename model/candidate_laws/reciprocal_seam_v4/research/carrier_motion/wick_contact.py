"""Read two independent Wick transitions with the launch phase held out."""

import json
from math import exp

import numpy as np

from . import inner_plan as ip
from . import outer_echo as outer
from .light_wait import times
from .outer_check import read
from .registration import HERE, digest

PIN = "0479883601e3c1467969c91e5757fca32e89c91a0e106332e70fad2c50f2331b"
H = 0.75
N = 2**68
R = 16
REAL = 1e-9
DU = 2.3e-5
DB = 0.0022


def signs(data):
    x = np.asarray(data, object)
    if x.min() < 0 or x.max() > N:
        raise ValueError("Bad sign totals")
    return np.asarray(x - N // 2, float) * (2 / N)


def complex_sign(data):
    y = signs(data)
    return y[..., 0] + 1j * y[..., 1]


def pairs(z):
    return np.stack([z.real, z.imag], axis=-1).tolist()


def parked():
    old = read("inner_pilots")
    p = old["pilots"]
    assert old["labels"][:8] == outer.EDGES
    # The measured P-minus-V stationary contrast. For an initially
    # electric difference the lag -1 extension is the first value.
    f = (ip.means(p["P"]) - ip.means(p["V"]))[:, :8]
    y = np.vstack([f[0], f])
    return -9 * np.diff(y, n=2, axis=0) + 3j * np.diff(y, axis=0)[:5]


def gain(q, ports):
    h = q[:2].real
    assert abs(q.imag).max() < 2e-7 and min(h) > 0.105
    # Displacement order [-2h,-h,0,h,2h]. Normalize the physical
    # interferometer by the sum of the absolute weights.
    even = np.array([1, -16, 30, -16, 1]) / (24 * H**2)
    fourth = np.array([1, -4, 6, -4, 1]) / (24 * H**4)
    c = (even + 1j * fourth) / np.r_[h[::-1], 1, h]
    s = abs(c).sum()
    c /= s
    phase = np.r_[1, q]
    index = np.arange(5)[None, :] - np.arange(5)[:, None]
    g = np.where(index >= 0, phase[abs(index)], phase[abs(index)].conj())
    bright = [(v.conj() @ g @ v).real for v in (c, c.conj())]
    dephased = sum(abs(c) ** 2)
    measured = (signs(ports) + 1) / 2
    assert abs(measured - [bright, [dephased] * 2]).max() < 4e-9
    assert s < 10 and min(bright) > 0.04 and dephased - max(bright) > 0.16
    return float(s), measured.tolist()


def curvature(u):
    # At any fixed receiver in the analytic plane family, 1/U is
    # quadratic in the elapsed clock mark for every fixed phase gain.
    values = u[:, :4, 8:10]
    assert min(abs(values).ravel()) > DU
    error = DU / (abs(values) * (abs(values) - DU))
    d = np.abs(np.diff(1 / values, n=3, axis=1))[:, 0]
    e = np.einsum("j,ijk->ik", np.array([1, 3, 3, 1]), error)
    assert np.min(d - e) > 22
    return {"modulus": d.tolist(), "radius": e.tolist()}


def decode(data):
    assert data["limit"] == R and data["step"] == H and data["trials"] == N
    assert data["detectors"][:8] == outer.EDGES and data["input"] == "PV"
    q = complex_sign(data["calibration"])
    scale, ports = gain(q, data["ports"])
    paths = complex_sign(data["ordered"])
    assert paths.shape == (5, 16, 5, 3)
    base, one, first, second, quiet = np.moveaxis(paths, 2, 0)
    assert abs(quiet).max() < 2e-9
    powers = R ** np.array([1, 2, 4])
    mean, v, m4 = (base * powers).real.transpose(2, 0, 1)
    assert abs(mean).max() < 3e-7 and 0.1 < v.min() and v.max() < 2.8
    excess = m4 - 3 * v**2
    assert abs(excess).max() < 0.00015
    # Signed single-pulse reading kept separate from both superpositions.
    z = R * one[..., 0] / (1j * H * q[0])
    weights = np.asarray(data["weights"])
    assert np.max(abs(weights).sum(axis=1)) <= 2.00001
    prior = parked() @ weights.T
    assert np.max(abs(z - prior)) < 2.3e-5 and np.max(abs(z)) < 2.4
    m0 = complex_sign(data["overlap"])
    assert abs(m0).max() < 5e-9
    m2, m4 = (np.stack([first, second]) * powers)[..., 1:].transpose(3, 0, 1, 2)
    u = scale * (m2 - v * m0[:, None, None])
    b = scale * (m4 - 6 * v * m2 + 3 * v**2 * m0[:, None, None])
    assert abs(u - z**2).max() < DU
    # One delayed fourth comparison at P determines each unknown phase.
    a = outer.EDGES.index("PV")
    choices = np.array([1, -1])
    home = data["detectors"].index("P1")
    possible = abs(b[:, 1, home, None] - 1j * choices * z[1, home] ** 4) < DB
    if not np.all(possible.sum(axis=1) == 1):
        raise ValueError("Launch phase unresolved")
    phase = choices[possible.argmax(axis=1)]
    assert set(phase) == {-1, 1}
    pred = 1j * phase[:, None, None] * z**4
    assert abs(b - pred).max() < DB
    matches = abs(2 * pred) > 2 * DB
    assert int(matches.sum()) >= 100
    assert np.all(abs(b + pred)[matches] > DB)
    assert np.max(abs(b[0] + b[1])) < 2 * DB
    assert np.max(abs(u[0] - u[1])) < 2 * DU
    assert abs(u - prior**2).max() < 0.00024
    assert abs(b - 1j * phase[:, None, None] * prior**4).max() < 0.0048
    # Stationary transfer test, insensitive to a fixed detector gain.
    assert v[0, a] - v[1, a] > 1.5
    # A wrong subtraction uses the launch width throughout.
    fixed = scale * (m4 - 6 * v[0] * m2 + 3 * v[0] ** 2 * m0[:, None, None])
    false = abs(fixed - pred)[:, 1, a].min()
    assert false > 5
    # Two noise records with equal mean and variance but unequal fourth.
    noise = signs(data["controls"]) * powers
    residual = noise[:, 2] - 3 * noise[:, 1] ** 2
    assert abs(noise[:, 1] - (1 + v[1, a])).max() < 2e-6
    assert abs(residual - [-2, 0]).max() < 0.0002
    return {
        "scale": scale,
        "ports": ports,
        "inverse_third": curvature(u),
        "source_phase": phase.tolist(),
        "variance": v.tolist(),
        "background_excess": float(abs(excess).max()),
        "noise_variances": noise[:, 1].tolist(),
        "noise_excess": residual.tolist(),
        "fixed_variance_failure": float(false),
        "dephased_bound": float(abs(quiet).max()),
        "first": pairs(z),
        "square": pairs(u),
        "fourth": pairs(b),
        "resolved_fourth": int(matches.sum()),
        "resolved_by_contact": matches.sum(axis=(0, 1)).tolist(),
        "stationary_pilot_error": float(abs(z - prior).max()),
        "square_forecast_error": float(abs(u - z**2).max()),
        "fourth_forecast_error": float(abs(b - pred).max()),
        "opposite_fourth_sum": float(abs(b[0] + b[1]).max()),
        "square_difference": float(abs(u[0] - u[1]).max()),
        "allowance": [DU, DB],
    }


def make():
    d = read("wick_contact_signs")
    assert digest(HERE / "wick_contact_signs.json") == PIN
    assert digest(HERE / "inner_pilots.json") == d["pilot"]
    del d["key"]
    clock = {h: times(q) for h, q in d["clocks"].items()}
    assert all(r["stops"] == [1, 2, 3, 4] for r in clock.values())
    assert max(z["idle"][0] for z in clock.values()) < min(
        z["idle"][1] for z in clock.values()
    )
    n = sum(
        np.size(d[k])
        for k in ["ports", "ordered", "calibration", "controls", "overlap"]
    )
    risk = 2 * n * exp(-N * REAL**2 / 2)
    assert risk < 1e-59
    return {
        "manifest_sha256": d["manifest_sha256"],
        "receipt": PIN,
        "clocks": clock,
        "settings": int(n),
        "sampling_risk": risk,
        "detectors": d["detectors"],
        **decode(d),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":"), allow_nan=False))

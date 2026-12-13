"""Infer a retarded action from local charge-return comparisons and forecast a separate experiment."""

from hashlib import sha256
import json
from math import asin, sqrt, log, pi
from scipy.special import roots_hermitenorm
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.histories import paths
from .meter import decode, fringe, mask, prediction

HERE = Path(__file__).parent


def infer(blank, pairs, idle, active):
    g = decode(blank, pairs)
    # A is visited on interval 3, returning at count four. No field price supplied.
    delta = active - idle[4][0]
    chi = float(g[6, 8].imag / (-3 * delta))
    assert chi > 0 and delta < 0
    return g, chi


def density(v, g, mu):
    """Causal phase from earlier visits, with the static price paid during waits."""
    return ((v @ np.triu(g.imag, 1)) * v).sum(axis=1) - v @ mu


def occupation(n, odd, degree, m, chi, baseline):
    g = m[: 2 * n, : 2 * n]
    mu = chi * (9 + 6 * baseline[:n, :2].ravel())
    inputs = np.column_stack((np.eye(3), np.array([1, -1, 0]) / sqrt(2)))
    out = []
    for v, weight in paths(n, odd, degree):
        phase = density(v, g, mu)
        q = ((v @ g.real) * v).sum(axis=1)
        amplitude = np.exp(1j * phase - q / 2)[:, None] * (weight @ inputs)
        result = np.zeros(4, complex)
        for first in range(0, len(v), 128):
            ix = slice(first, first + 128)
            influence = np.exp((v[ix] @ g) @ v.T)
            result += np.sum(amplitude[ix].conj() * (influence @ amplitude), axis=0)
        assert max(abs(result.imag)) < 1e-10
        out.append(result.real)
    out = np.array(out)
    np.testing.assert_allclose(out.sum(axis=0), 1, atol=1e-9, rtol=0)
    return out


def compare(g, chi, base, n, degree):
    p = occupation(n, False, degree, g, chi, base)
    q = occupation(n, True, degree, g, chi, base)
    return dict(
        strict=((p[:, 3] + q[:, 3]) / 2).tolist(),
        sharp=((p[:, 0] + q[:, 0]) / 2).tolist(),
        erased=p[:, 3].tolist(),
        uniform=p[:, :3].mean(axis=1).tolist(),
    )


def drift(r, g, chi, angle_error, chi_error):
    """Prediction for the proposed simultaneous field and charge service, with the
    electric/exchange factor first. Use only local phase and visibility on A."""
    price = g[6, 8].imag
    gain = pi / 4
    var = g[0, 0].real / 4
    x, weights = roots_hermitenorm(32)
    w = np.hypot(gain, sqrt(var) * x + 4.5 * chi)
    sinc = np.sinc(w / pi)
    kernel = (gain / w) ** 2 * sinc * (sinc - np.cos(w)) / 4
    expected = price * np.average(kernel, weights=weights)
    # A stationary Gaussian connects the one-arm visibility to the variance.
    vmax = -log(abs(fringe(r["blank"][0])) - 2 * sqrt(2) * 0.0001) / 2
    bad = (vmax + (4.5 * (chi + chi_error)) ** 2) / (1 - 0.78552**2)
    floor = (price - angle_error) * ((1 - bad) * 25 * 0.78527**2 / 432 - bad / 16)
    assert 0 < floor < expected
    return dict(
        mean=float(expected),
        variance=float(var),
        variance_cap=vmax,
        tail_cap=float(bad),
        lower=float(floor),
    )


def read(mounted=False):
    receipt = (HERE / "meter.json").read_bytes()
    r = json.loads(receipt)
    assert r["setup"] == check_chart(mounted)
    base = np.array(r["baseline"])
    g, chi = infer(r["blank"], r["pairs"], base, r["calibration"]["active"])
    p, y = prediction(g, r["control"], chi)
    ab = mask(r["control"])
    incoherent = float(sum(ab[i] * g[i, i + 2].imag for i in range(8)))
    fits = [compare(g, chi, base, n, 5) for n in (1, 2, 3, 4)]
    blind = compare(g.real.astype(complex), chi, base, 4, 5)
    np.testing.assert_allclose(blind["uniform"], 1 / 3, rtol=0, atol=2e-11)
    # Read the separate oscillator results only after the forecast.
    old = HERE.parent / "joint_field"
    flight = json.loads((old / "flight.json").read_bytes())
    bal = json.loads((old / "balance.json").read_bytes())
    assert flight["setup"] == r["setup"]
    errors = []
    for k, trial in enumerate(fits):
        for key, outcomes in trial.items():
            target = (
                bal["joint"][k]["means"][0]
                if key == "uniform"
                else flight["cases"]["joint"][k]["location"][key]
            )
            errors.append(float(np.max(abs(np.array(outcomes) - target))))
    assert max(errors) < 1e-8
    visibility = min(
        abs(fringe(t)) for t in r["blank"] + [row[-1] for row in r["pairs"]]
    )
    assert visibility > 0.96
    angle_error = 3 * asin(2 * sqrt(2) * 1e-4 / 0.96)
    delta = abs(r["calibration"]["active"] - base[4, 0])
    error = (angle_error + 3 * chi * 0.001) / (3 * (delta - 0.001))
    heating = drift(r, g, chi, angle_error, error)
    reference = json.loads((old / "energy.json").read_bytes())
    assert abs(heating["mean"] - reference["mixed"]) < 1e-11
    return dict(
        heating=heating,
        level1=r["setup"]["manifest_sha256"],
        source_sha256=sha256(receipt).hexdigest(),
        held={
            name: sha256((old / name).read_bytes()).hexdigest()
            for name in ("flight.json", "balance.json", "energy.json")
        },
        chi=chi,
        smallest_fringe=visibility,
        angle_error=angle_error,
        chi_error=float(error),
        itinerary=r["control"],
        price=p,
        omit_interference=incoherent,
        terminal=y[-1].tolist(),
        quadrature=5,
        visits=fits,
        real_part_only=blind,
        comparison_max=max(errors),
    )


if __name__ == "__main__":
    cli(read, __file__)

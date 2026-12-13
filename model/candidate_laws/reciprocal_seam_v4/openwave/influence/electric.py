"""Infer the coherent fluctuation prediction from two sharp electric impulse responses."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np
import sympy as sp

from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.vacuum import CHI, J
from ..local_energy.invariant import chart
from . import meter, predict

HERE = Path(__file__).parent


def margins():
    """Exact bounds on the positive eigenvalues of K, restricted to range(C)."""
    c = chart()
    incidence = sp.Matrix([[f.get(i, 0) for f in c.curl] for i in range(len(c.seams))])
    assert incidence * sp.ones(c.faces, 1) == sp.zeros(len(c.seams), 1)
    h = incidence.T * incidence
    k = (h * sp.diag(*(1 / sp.Rational(a) for a in c.areas)) * h) / 9
    out = {}
    for name, m in [("lower", k - h / 8), ("upper", h - k)]:
        m = m[:-1, :-1]
        p = []
        while m.rows:
            assert m[0, 0] > 0
            p.append(m[0, 0])
            m = m[1:, 1:] - m[1:, 0] * m[0, 1:] / m[0, 0]
        assert len(p) == 26
        out[name] = str(min(p))
    return out


def weights(n):
    """Sine coefficients of sin(x) times the first n terms for 1/sqrt(1-cos²x)."""
    a = [Q(0) for _ in range(n)]
    for k in range(n):
        for j in range(k + 1):
            d = comb(2 * k, k - j) - (comb(2 * k, k - j - 1) if j < k else 0)
            a[j] += Q(comb(2 * k, k) * d, 16**k)
    assert all(x > 0 for x in a)
    return a


def recover(delta, n, chi=CHI, stops=5):
    """Use only the differences at stops 0 to 4n-2+stops-1."""
    r = -chi * J * np.asarray(delta)
    assert len(r) >= 4 * n - 2 + stops
    assert np.max(abs(r[0])) < 1e-12
    a = weights(n)

    def signed(t):
        return r[t] if t >= 0 else -r[-t]

    def block(lag):
        real = sum(
            float(v) * (signed(4 * j + 2 + lag) + signed(4 * j + 2 - lag)) / 2
            for j, v in enumerate(a)
        )
        return real + 1j * signed(lag)

    blocks = {k: block(k) for k in range(1 - stops, stops)}
    return np.block([[blocks[j - i] for j in range(stops)] for i in range(stops)])


def bound(n, epsilon):
    # The maximum of cos²(2θ) is at λ=1/8 or λ=1.
    rho = max((2 * (1 - lam / 2) ** 2 - 1) ** 2 for lam in [Q(1, 8), Q(1)])
    cap = 2 * CHI * J**2 / np.sqrt(3)
    return dict(
        last=4 * n + 2,
        weight=float(sum(weights(n))),
        tail=float(cap * float(rho**n)),
        noise=CHI * J * epsilon * float(sum(weights(n))),
    )


def tolerance(response_error=0.001, idle_error=0.001, excess_cap=0.0000135):
    """Compare two physical Gaussian kernels, then allow a preparation defect."""
    b = bound(16, response_error)
    # Difference between two true kernels, both approximated with n=16.
    en = 2 * b["tail"] + b["noise"]
    er = CHI * J * response_error
    em = 2 * CHI * J * idle_error
    action = 16 * en + 24 * er + 4 * em
    total = action + excess_cap**0.5 + 0.00000282
    return {
        k: float(x)
        for k, x in dict(
            N=en, R=er, mu=em, action=action, input=excess_cap**0.5, with_cutoff=total
        ).items()
    }


def responses(count):
    step, rows, initial = meter.collider()

    def run(ch):
        return meter.signal(step, rows, ch + "." * (count - 1), initial)[-1][:, :2]

    blank = run(".")
    return blank, np.stack([run(key) - blank for key in "AB"], axis=1)


def read(mounted=False):
    setup = check_chart(mounted)
    pivots = margins()
    idle, change = responses(194)
    # All construction choices precede opening the comparison receipts.
    forecasts = {n: recover(change, n) for n in (4, 8, 16, 48)}
    g = forecasts[48]
    prior = [predict.compare(g, CHI, idle, k, 5) for k in range(1, 5)]
    visibility = np.exp(-np.diag(g[:2, :2]).real / 2)
    touched = ["meter.json", "predict.json"]
    raw = [(HERE / name).read_bytes() for name in touched]
    m, p = map(json.loads, raw)
    reference = meter.decode(m["blank"], m["pairs"])
    assert m["setup"] == setup
    results = {}
    for n, z in forecasts.items():
        b = bound(n, 0.001)
        err = float(abs(z.real - reference.real).max())
        assert err < b["tail"] + 1e-13
        assert abs(z.imag - reference.imag).max() < 1e-13
        results[str(n)] = {**b, "max_real_error": err}
    discrepancy = max(
        float(abs(np.array(u[key]) - v[key]).max())
        for u, v in zip(prior, p["visits"], strict=True)
        for key in u
    )
    assert discrepancy < 1e-10
    return dict(
        manifest=setup["manifest_sha256"],
        positive_pivot_min=pivots,
        chi_supplied=CHI,
        control_error=0.001,
        four_counts=tolerance(),
        truncations=results,
        single_visibility=visibility.tolist(),
        uniform_return=prior[-1]["uniform"][0],
        comparison_max=discrepancy,
        held={
            name: sha256(data).hexdigest()
            for name, data in zip(touched, raw, strict=True)
        },
        response_changes=change.tolist(),
    )


if __name__ == "__main__":
    cli(read, __file__)

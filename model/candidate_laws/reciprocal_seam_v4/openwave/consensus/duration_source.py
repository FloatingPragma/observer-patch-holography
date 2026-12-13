"""Read the conserved component of the two-contact action from local repeats."""

from hashlib import sha256
import json
from math import asin, atan2, log, pi, sqrt
from pathlib import Path

import numpy as np

from . import area_action as a
from . import volume_response as v
from ...research.free_records.box import cli
from ...runner import check

WEIGHTS = np.array([2, 3, 2]) / 7
IDENTITY = a.IDENTITY
ELECTRIC = 5 / 108
NORM = sqrt(3 / 14)


def back(gate, effect):
    return gate.conj().T @ effect @ gate


def setup(visits):
    u, w = visits
    cycle = w @ u
    f = cycle / cycle[0, 0]
    x, y = [a.lift(a.ODD, j) for j in (0, 1)]
    q = (2 * y + 3 * x + 2 * back(u, y)) / 7
    np.testing.assert_allclose(back(f, q), q, rtol=0, atol=2e-14)
    return f, q, x, y


def branches(f):
    # Sweep relative to 111. One symmetric and two mixed branches survive.
    z = [1, (sqrt(7) - 3j) / 4, (-sqrt(7) - 3j) / 4, -1]
    for i, rank in enumerate((10, 8, 8)):
        p = IDENTITY
        for j, other in enumerate(z):
            if i != j:
                p = p @ (f - other * IDENTITY) / (z[i] - other)
        np.testing.assert_allclose(p, p.conj().T, atol=1e-14, rtol=0)
        np.testing.assert_allclose(f @ p, z[i] * p, atol=1e-14, rtol=0)
        assert abs(np.trace(p) - rank) < 1e-13
        yield p / rank


def repeat(rho, gate):
    # Holder 16 measures in the same basis just before and after the visit.
    # Average four basis choices, summing all three first results in each.
    result = 0
    for ray in v.settings():
        h = np.kron(np.eye(3), np.kron(ray, np.eye(3)))
        result += a.mean(gate @ h @ rho @ h @ gate.conj().T, h) / 4
    return result


def records(rho, visits, g):
    f, q, x, y = setup(visits)
    assert np.linalg.eigvalsh(rho)[0] > -1e-14
    np.testing.assert_allclose(a.triple() @ rho, rho, rtol=0, atol=1e-14)
    z = np.trace(f @ rho)
    phase = [(1 + float(s)) / 2 for s in (z.real, z.imag)]
    trial = rho
    repeats, pulses = [], []
    for n in range(6):
        gate = visits[n % 2]
        r = repeat(trial, gate)
        assert abs(3 - 4 * r - a.mean(trial, (x, y)[n % 2])) < 2e-14
        repeats.append(r)
        if n in (0, 2):
            row = v.experiment(trial, visits, uniform=False)
            pulses.append([b["reference_and_tag"][-1] for b in row])
        trial = gate @ trial @ gate.conj().T

    filtered = np.convolve(3 - 4 * np.array(repeats), WEIGHTS, mode="valid")
    # Endpoint pulses at stops zero and two read p[-1], p[0], p[1], p[2].
    control, tag = np.array(pulses).transpose(2, 0, 1)
    odd = (12 * (tag - control) - 1) / 3
    remote = np.convolve(odd[:, ::-1].ravel(), WEIGHTS, mode="valid")
    np.testing.assert_allclose([*filtered, *remote], a.mean(rho, q), atol=5e-14, rtol=0)
    return dict(
        repeat_at_16=repeats,
        endpoint_control_tag_AB=pulses,
        conserved_from_repeats=filtered.tolist(),
        conserved_from_endpoints=remote.tolist(),
        relative_action_per_count=2 * g * float(filtered[0]),
        plus_real_imag=phase,
    )


def discriminate(rows):
    def read_one(key):
        row = rows[key]
        x, y = row["plus_real_imag"]
        return row["conserved_from_repeats"][0], -atan2(2 * y - 1, 2 * x - 1) / 2

    p0, e0 = read_one("symmetric")
    p1, e1 = read_one("low")
    p2, e2 = read_one("high")
    d = (p1 - p0) * (e2 - e0) - (p2 - p0) * (e1 - e0)
    eps = 0.001
    dp, de = 8 * eps, asin(2 * sqrt(2) * eps)
    error = dp * pi / 2 + de + 2 * dp * de
    assert 0 < error < d
    return dict(
        phase_per_count=[e0, e1, e2],
        determinant=d,
        probability_error=eps,
        determinant_error=error,
    )


def read(mounted=False):
    src = Path(v.__file__).with_suffix(".json").read_bytes()
    receipt = json.loads(src)
    check(v.read(mounted), receipt)
    g = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())["g"]
    visits = a.layer_matrices()
    f, q, x, y = setup(visits)
    sym, low, high = branches(f)
    ref, (du, _) = v.prepare()
    # The projected action derivative is measured separately from the entropy.
    derivative = ELECTRIC * IDENTITY + g * (x + back(visits[0], y))
    projectors = [10 * sym, 8 * low, 8 * high]
    avg = sum(p @ derivative @ p for p in projectors)
    expected = a.triple() @ (ELECTRIC * IDENTITY + 2 * g * q)
    np.testing.assert_allclose(avg, expected, atol=2e-14, rtol=0)
    transverse = (x - q) / NORM
    for p in projectors:
        np.testing.assert_allclose(p @ transverse @ p, 0, atol=2e-14, rtol=0)
    assert abs(a.mean(transverse, x) - 16 * NORM) < 1e-13
    assert abs(a.mean(transverse, y) + 12 * NORM) < 1e-13
    rows = {}
    for label, rho in (
        ("reference", ref),
        ("old_A_plus", ref + v.STEP * du),
        ("symmetric", sym),
        ("low", low),
        ("high", high),
        ("transverse_plus", ref + v.STEP * transverse),
        ("transverse_minus", ref - v.STEP * transverse),
    ):
        rows[label] = records(rho, visits, g)
    return dict(
        release=receipt["release"],
        seed=receipt["seed"],
        manifest_sha256=receipt["manifest_sha256"],
        volume_response_sha256=sha256(src).hexdigest(),
        holders=receipt["holders"],
        weights=WEIGHTS.tolist(),
        common_electric_per_count=ELECTRIC,
        g=g,
        trials=rows,
        branch_test=discriminate(rows),
        transverse_step=v.STEP,
        irreducible_odd_error=NORM,
        transverse_entropy_slope_at_A=16 * NORM * log(9 / 8),
        required_radius_per_count_duration_if_uniform=5 * log(9 / 8) / (4 * pi * g),
        measured_radius=None,
        proper_duration=None,
        physical_stress=None,
    )


if __name__ == "__main__":
    cli(read, __file__)

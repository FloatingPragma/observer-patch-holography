"""Measure a generator offset on the forks, then compare translated conformal balls."""

import argparse
import json
from math import acos, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ..relay import modular
from ..relay.check import dynamics, stream, verify
from ..transverse import balls

HERE = Path(__file__).resolve().parent
A, B, C, D = range(4)


def sources():
    # Recover the named leaf examples independently of their terminal outcome.
    rows = balls.rows()
    degree = balls.contacts(rows)
    v, _ = balls.charts(rows)
    diff = v[:, D] - v[:, C]
    select = (degree[:, D] == 1) & (diff[:, 0] == diff[:, 4]) & (abs(diff[:, 0]) == 3)
    out = []
    for row in rows[select]:
        bg, letter = verify("fork", row)
        assert bg == 0
        out.append(
            {"names_ABCD": row["joined"]["k"].tolist(), "archived_terminal": letter}
        )
    assert len(out) == 2
    return out


def probabilities(starts, edges, marks):
    s = dynamics.Sector(edges, starts, [0] * len(edges))
    ans = {}
    assert all(not any(flux) for flux in s.fluxes)
    for n in marks:
        v = s.evolve(n)
        ans[n] = {
            s.owners[w.index(4)]: float(abs(z) ** 2)
            for z, w in zip(v, s.words, strict=True)
        }
    return ans


def shot(label, phase, visits=5, mark=False):
    """Counterfactual pulse with identical transfer probability and specified scalar phase."""
    v = np.eye(3, dtype=complex)[:, label : label + 1]
    history = []
    for step in range(visits):
        lo = step % 2
        active = slice(lo, lo + 2)
        u = np.exp(-1j * phase) * np.array([[1, 1j], [1j, 1]]) / sqrt(2)
        v[active] = u @ v[active]
        history.append(np.sum(abs(v) ** 2, axis=1))
        if step == 0 and mark:
            v = np.diag(v[:, 0])
    return np.array(history)


def recover(flip, ret):
    """Principal branch in the homogeneous real exchange class."""
    c = sqrt(1 - flip)
    ce = (c**6 + flip**2 - ret) / (2 * c**3 * flip)
    return acos(ce)


def instrument():
    # Matched copies conditioned on B occupied. A--B and B--D repeat at B.
    edges = [(A, B), (B, D)]
    raw = probabilities({A: 0, B: 4, D: 0}, edges, range(1, 6))
    obs = np.array([[raw[n][x] for x in (A, B, D)] for n in range(1, 6)])
    # For a B launch the first and third B amplitudes carry the BD stay.
    f = probabilities({B: 4, D: 0}, [(B, D)], [1])[1][D]
    assert abs(f - 0.5) < 2e-14
    phase = recover(f, obs[2, 1])
    for sign in (-1, 1):
        assert np.allclose(shot(1, sign * phase), obs, rtol=0, atol=2e-14)
    # Independent launch from A gives the same third return.
    alt = probabilities({A: 4, B: 0, D: 0}, edges, [3])[3][A]
    assert abs(alt - obs[2, 1]) < 1e-14
    # Native fork with both arms active in the intermediate layer.
    both = probabilities({A: 0, B: 4, C: 0, D: 0}, edges + [(A, C)], [3])[3][B]
    assert both < 1e-24
    rho, K, H = modular.operators()
    assert abs(phase - H[1, 1]) < 2e-14
    delta = []
    for event in (1, 2):
        var = np.zeros_like(H)
        var[0, 0] = -1
        var[event, event] = 1
        delta.append(float(np.trace(var @ K)))
        assert abs(np.trace(var @ H) - phase) < 2e-14
    assert np.allclose(delta, log(2), atol=2e-14, rtol=0)
    return {
        "B_launch_layers_AB_BD_columns_ABD": obs.round(14).tolist(),
        "isolated_BD_flip": round(f, 14),
        "third_return_zero_offset": float(shot(1, 0)[2, 1]),
        "third_return_marked": float(shot(1, phase, mark=True)[2, 1]),
        "third_return_both_arms": round(both, 14),
        "phase_principal_positive": phase,
        "entropy_slopes_BD": delta,
        "entropy_per_phase": delta[0] / phase,
        "reference": np.diag(rho).real.tolist(),
    }


def lapse(k, r, R):
    assert 0 <= r < R and 0 <= k * R < pi / 2
    if k == 0:
        return (R**2 - r**2) / (2 * R)
    return 2 * sin(k * (R + r) / 2) * sin(k * (R - r) / 2) / (k * sin(k * R))


def infer_energy(k, R, h, centre, left, right):
    deficit = centre - (left + right) / 2
    if k == 0:
        return deficit * R / (pi * h * h)
    return (
        k
        * sin(k * R)
        / (2 * pi * cos(k * R))
        * (deficit / (2 * sin(k * h / 2) ** 2) - centre)
    )


def response(k, R, h):
    f0 = lapse(k, 0.5, R)
    near, far = lapse(k, 0.5 - h, R), lapse(k, 0.5 + h, R)
    ratio = near / far
    profile = np.array([f0, near, far]) * log(2) / f0
    return {
        "k": k,
        "R": R,
        "shift": h,
        "duration_over_contact_length_if_midpoint_fits": pi**2 * f0 / (2 * log(2)),
        "predicted_centre_near_far_slopes_if_midpoint_fits": profile.tolist(),
        "near_far_ratio": ratio,
        "two_site_cross_ratio": ratio**2,
        "least_relative_site_error": (ratio - 1) / (ratio + 1),
        "integrated_energy_from_unchanged_entropy": infer_energy(
            k, R, h, *([log(2)] * 3)
        ),
        "integrated_energy_control": infer_energy(k, R, h, *profile),
    }


def receipt():
    return {
        "manifest_sha256": stream.PIN,
        "named_records": sources(),
        "coherent_followup": instrument(),
        "CFT_hypothesis": [response(k, 1, 0.25) for k in (0, 0.5, 1, 1.5)],
        "scope": "v5 sharp terminal ensemble. Isolated coherent contacts on copies. Proper-time and CFT identifications conditional.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--save", action="store_true")
    save = parser.parse_args().save
    text = json.dumps(receipt(), indent=2) + "\n"
    output = HERE / "readings.json"
    if save:
        output.write_text(text)
    else:
        assert text == output.read_text()
    print("Checked v5 phase and translated-ball responses")


if __name__ == "__main__":
    main()

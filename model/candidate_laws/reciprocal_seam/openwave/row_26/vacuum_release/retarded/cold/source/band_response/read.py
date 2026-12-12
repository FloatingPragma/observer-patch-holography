"""Release tilt and impulse calibration for the persistent projected receiver."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..stress import charge
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.medium.autonomous import (
    response as remote,
)

F, S = remote.F, remote.S
HERE = Path(__file__).parent


def operators():
    """Measure all contact odd effects, reduced only after checking the 90 columns."""
    edges, operators, _, _, _, _ = charge.assembly()
    sites = charge.source.band.k.inventory()[0]
    pos = np.array(sites) @ remote.g.B / 3
    points = pos[np.array(edges)].mean(axis=1) - pos[:4].mean(axis=0)
    H = operators.sum(axis=0)
    Y = np.einsum("ia,ijk->ajk", points, operators)
    return H, Y, points


def trace_response(E, V, Y, t):
    """Energy increment in the two positive-rate gradient pulses divided by kick squared."""
    energy = np.zeros(3)
    for y in Y:
        eig, v = np.linalg.eigh(V.T @ y @ V + np.diag(E))
        # Write amplitudes with expm1 so the small off-diagonal differences are resolved.
        U = (v * np.expm1(-1j * t * eig)) @ v.T
        energy += (abs(U) ** 2 * (E[:, None] - E[None, :])).sum(axis=0)
    return 2 * energy / t**2


def controls(E, curvature):
    X = (S + 1) / 2
    Y = (S - 1) / 2
    control = np.array(
        [
            [-Y / X, Y / X - 1, 1],  # high vs reference, all sharp addresses matched
            [Y / S, -1, X / S],  # endpoints vs middle, exchange work matched
            [0.5, -1, 0.5],  # equal charged coherence
        ]
    )
    results = []
    for c in control:
        W = c @ E
        D = 16 * (c @ curvature + 3 * F**2 / 8 * W) / (2 * S * S - 1)
        results.append(
            dict(weights=c.tolist(), work=W, curvature=c @ curvature, inferred_D=D)
        )
    return results


def pressure(E, curvature):
    """Coefficients after averaging sensor orientation, before division by range."""
    a = (1 - 1 / S) / 2
    transfer = remote.ETA * a
    X = E[1] - E[0]
    M = 2 * E[0] ** 2 / curvature[0]

    def compare(target):
        amount = transfer * X / (E[target] - E[0])
        dW = amount * (E[target] - E[0])
        dC = amount * (curvature[target] - curvature[0])
        return dict(
            work=dW, curvature=dC, tilt_inertia=M * (2 * dW / E[0] - dC / curvature[0])
        )

    return dict(blank=M, receiver=compare(1), equal_work=compare(2))


def front(E):
    """First work moment per blank energy, computed from the two observed parities."""
    external = json.loads((remote.HERE / "readings.json").read_bytes())
    u = np.roll(remote.AXES, -1, axis=0)
    weight = F**2 / (2 * S)
    scale = 5 * weight * remote.ETA / (32 * E[0])
    rows = []
    for rec in external["coherences"]:
        first, second, _ = np.asarray(rec["change"]).T
        position = rec["pos"] @ remote.g.B
        radius = np.linalg.norm(position)
        N = position / radius
        # First parity is the +u/2 bond, the second the -u/2 bond.
        shift = -weight * (first - second) @ u / (12 * E[0])
        inward = -shift @ N
        rows.append(
            dict(
                pos=rec["pos"],
                wait=rec["wait"],
                inward=inward,
                transverse=shift @ [-N[1], N[0]],
                ratio=inward * radius**2 / scale,
            )
        )
    return dict(
        leading=scale, leading_transverse=scale * np.sqrt(3) / 5, comparisons=rows
    )


def read():
    H, Y, pts = operators()
    E, V = np.linalg.eigh(H)
    assert abs(pts).max() < 4
    # Use rate 1+y/4 on each marked contact.
    step = 1e-4
    samples = np.array([16 * trace_response(E, V, Y / 4, t) for t in (step, step / 2)])
    curv = (4 * samples[1] - samples[0]) / 3
    exact = F**2 / (16 * S) * np.array([S**2 + S + 1, -2 * S, -(S**2) + S - 1])
    np.testing.assert_allclose(curv, exact, atol=1e-12, rtol=0)
    return dict(
        energy=E.tolist(),
        step=step,
        curvatures=samples.tolist(),
        controls=controls(E, curv),
        stationary=pressure(E, curv),
        front=front(E),
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--verify", action="store_true")
    path = HERE / "readings.json"
    result = read()
    if arg.parse_args().verify:
        from ....groups.release import verify

        verify(result, json.loads(path.read_bytes()))
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")

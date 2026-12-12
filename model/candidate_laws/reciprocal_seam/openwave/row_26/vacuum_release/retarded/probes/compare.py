"""Change the released tag, keeping a neutral four-site inventory."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release import mesh

HERE = Path(__file__).parent
V, U = mesh.V, mesh.U
RIM = V @ mesh.B / 3
AXES = U[:3] @ mesh.B
PLACES = np.array([[16, 0], [32, 0], [16, 16]])
BASE, T, PERIOD = 16, 167, 512


def electrostatic(E, charge, rotate=0):
    """Minimum energies on the actual words. Source axes are side, edge, lower index."""
    support = [V[i] + 9 * U[i] for i in (0, 2, 4)]
    spectator = np.roll([-3, 1, 1], rotate) if charge == 1 else [1, 1, 1]
    source = np.ones((4, 4), int) - 4 * np.eye(4, dtype=int)

    def gram(x, y):
        return np.array([[mesh.potential(E, i, j) for j in y] for i in x])

    # Prephase each alternative separately from its isolated wait. These
    # phases cancel before the cross term is used, even for asymmetric support.
    owners = np.vstack([V, support])
    weights = np.column_stack([charge * np.eye(6), np.tile(spectator, (6, 1))])
    assert not weights.sum(1).any() and not source.sum(1).any()
    eta = T * np.diag(weights @ gram(owners, owners) @ weights.T) / 108
    cross = []
    for side in (-1, 1):
        for e in range(6):
            a, b = V[e - 1], V[e]
            c = V[(e + 1 if side > 0 else e - 2) % 6]
            sites = [a, b, c, a + b - c]
            cross.append(
                [source @ gram(sites, owners + 3 * r) @ weights.T / 54 for r in PLACES]
            )
    return eta - eta[0], np.array(cross).reshape(2, 6, len(PLACES), 4, 6)


def visibility(cross, pilot, charge, hops, F):
    """Terminal quadrature and rate derivative per unit active source work."""
    left = np.roll(cross, 1, axis=-1)
    right = np.roll(cross, 1 - hops, axis=-1)
    delta = left - right
    parked = F * np.exp(1j * T * delta).mean(axis=(0, 1, 3))
    # Only source orders 0,1 interfere across the active contact.
    both = left + right
    alpha = (both[..., 0, :] - both[..., 1, :]) / 2
    beta = T * delta[..., :2, :].mean(axis=3)
    D, Y = pilot.transpose(0, 1, 3, 2, 4)
    # Lower at the first endpoint gives +4 at the source and -charge at the probe.
    x, y = -4 * charge * D, -4 * charge * Y
    s = T - np.arange(T + 1)
    w = mesh.window(s * mesh.C / (2 * BASE))
    z = x[:, None] - 1j * s[:, None, None, None, None] * alpha
    diff = (np.exp(-z) - np.exp(z)) * np.exp(1j * beta) * np.sin(y[:, None])
    response = F * np.einsum("t,tsarj->rj", w, diff) / 12
    return parked, response


def stop(one, two):
    """Choose the kick from velocity only. Keep its derivative when releasing."""
    d = RIM - np.roll(RIM, 1, axis=0)
    chord = np.roll(RIM, -1, axis=0) - np.roll(RIM, 1, axis=0)
    k = np.zeros_like(PLACES, float)
    for iteration in range(4):
        phase = np.exp(1j * k @ d.T)
        z = one[0] * phase
        velocity = z.imag @ d / 6
        M = np.einsum("rj,ji,jk->rik", z.real, d, d) / 6
        if iteration < 3:
            k -= np.linalg.solve(M, velocity[..., None])[..., 0]
    rate = (one[1] * phase).imag @ d / 6
    dk = -np.linalg.solve(M, rate[..., None])[..., 0]
    curvature = (two[1] + 1j * two[0] * (dk @ chord.T)) * np.exp(1j * k @ chord.T)
    work = [
        1 - (z @ np.exp(1j * t * np.pi * d @ AXES.T)).real / 6
        for t in (0, 1, -1, 2)
    ]
    return np.stack(work, axis=-1), curvature.real


def controls(one, two):
    """Real sign imprints on the six alternatives, with no outcome selection."""
    uniform = np.ones(6)
    staggered = (-1) ** np.arange(6)
    block = np.array([1, 1, 1, -1, -1, -1])
    rings = {
        "uniform_or_staggered": np.array([uniform, uniform, staggered]),
        "rotated_blocks": np.array([np.roll(block, j) for j in range(6)]),
    }
    out = {}
    for name, packets in rings.items():
        first = np.roll(packets, 1, axis=1)
        g = np.mean(first * packets, axis=0)
        h = np.mean(first * np.roll(packets, -1, axis=1), axis=0)
        work, curvature = stop(np.array(one) * g, np.array(two) * h)
        out[name] = dict(
            one_hop=g.tolist(),
            two_hop=h.tolist(),
            work=work[0].tolist(),
            acceleration=(curvature @ RIM / 12).tolist(),
        )
    return out


def readings():
    E, _, _, G = mesh.grids(PERIOD)
    fields = [mesh.propagate(G, PLACES, T, single=b)[2] for b in (True, False)]
    L = 2 * (G[0, 0] - G[1, 0])
    out = dict(period=PERIOD, steps=T, base=BASE, unit_norm2=L, cases={})
    for name, charge, rotate in (("lower", -3, 0), ("colour", 1, 0), ("rotated", 1, 1)):
        eta, cross = electrostatic(E, charge, rotate)
        F = np.exp(-charge**2 * L / 2)
        one = visibility(cross, fields[0], charge, 1, F)
        two = visibility(cross, fields[1], charge, 2, F**3)
        work, through = stop(one, two)
        if name == "lower":
            out["controls"] = controls(one, two)
        coefficient = F**3 * (4 * charge) ** 2 * np.pi * mesh.K**2 / (128 * mesh.C)
        rows = []
        for pos, raw, change in zip(PLACES, work, through, strict=True):
            r = pos @ mesh.B
            inward = -(change @ RIM) @ r / (12 * np.linalg.norm(r))
            rows.append(
                dict(
                    pos=pos.tolist(),
                    work=raw.tolist(),
                    through=change.tolist(),
                    inward=inward,
                    scaled=inward * (r @ r) / coefficient,
                )
            )
        out["cases"][name] = dict(
            charge=charge, phase=eta.tolist(), mobility=F / 6,
            coefficient=coefficient, rows=rows,
        )
    return out


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for key, value in a.items():
            compare(value, b[key])
    elif isinstance(a, list) and isinstance(a[0], dict):
        for x, y in zip(a, b, strict=True):
            compare(x, y)
    else:
        np.testing.assert_allclose(a, b, atol=1e-13, rtol=1e-7)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    if parser.parse_args().verify:
        compare(readings(), json.loads((HERE / "readings.json").read_text()))
        print("Verified both tags, rotated compensation and stopping corrections.")
    else:
        print(json.dumps(readings(), indent=2))

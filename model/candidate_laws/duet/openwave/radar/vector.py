"""Can one real axial rotation fit both circular phase readings on a moving sign?"""

import json
from math import asin, cos, pi, prod, sin, sqrt

import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event, pair_branches

WINDOWS = (
    ((0, 1), (1, 0)),  # One tick apiece, no agreement.
    ((1, 0), (0, 1)),
    ((0, 0), (1, 1)),  # One tick apiece, one agreement.
    ((1, 1), (0, 0)),
)


def directions():
    """Specify real axes before the change to score coordinates."""
    axis = law.ports.N[1]
    a = np.array([0.0, 0.0, 1.0])
    b = np.cross(axis, a)
    frame = np.column_stack([axis, a, b])
    assert abs(np.linalg.det(frame) - 1) < 1e-12
    rays = np.column_stack([axis, (a - 1j * b) / sqrt(2), (a + 1j * b) / sqrt(2)])
    rays = law.FRAME.conj().T @ np.vstack([rays, np.zeros((2, 3))])
    np.testing.assert_allclose(rays.conj().T @ rays, np.eye(3), atol=1e-12, rtol=0)
    np.testing.assert_allclose(abs(rays[:, 0]), np.eye(5)[0], atol=1e-12, rtol=0)
    assert np.max(abs(rays[3:])) < 1e-12
    for s in (1, -1):
        actual = law.pulse(1, s * pi / 6) @ rays
        ideal = rays * [1, np.exp(1j * s * pi / 6), 1]
        np.testing.assert_allclose(actual, ideal, atol=1e-12, rtol=0)
    g, plus, minus = rays.T
    return frame, {"transverse": (minus, plus), "plus": (g, plus), "minus": (g, minus)}


def replace_turn(frame, angle, sign):
    """Undo just the holder's active turn and insert a calibrated real rotation."""
    r = np.eye(5, dtype=complex)
    c, s = cos(angle), sin(angle)
    r[:3, :3] = frame @ np.array([[1, 0, 0], [0, c, -s], [0, s, c]]) @ frame.T
    return law.FRAME.conj().T @ r @ law.FRAME @ law.pulse(1, sign * pi / 6).conj().T


def replay(graph, sign, ray, masks, correction):
    loads = np.ones(20, int)
    loads[0] += sign
    x = law.ExponentialRepair(loads, *graph)
    x.hands[:] = np.eye(5)[4]
    x.hands[0] = ray
    x.reserve2[:] = 8
    x.energy2 = x.total()
    x.check()
    hold = int(sign > 0)
    at0 = event(x, (0, 1), hold)
    at1 = event(x, (1, 2), hold)
    assert tuple(x.mesh.port[[at0.index, at1.index]]) == (1, 0)

    def ask(op, mask, outcome):
        rec, replies = x.compare(op, Branch(mask))
        assert rec["outcome"] == outcome
        return prod(
            r["probabilities"][i] for r, i in zip(replies[:2], mask, strict=True)
        )

    weight = 1.0
    for mask in masks:
        weight *= ask(at0, mask, "waiting" if any(mask) else "odd")
        assert x.load[0] == 1 + sign and list(x.reserve2[:2]) == [8, 8]
        if not any(mask) and correction is not None:
            x.hands[0] = correction @ x.hands[0]

    # The new single at 0 is measured. Check all of its detector branches.
    move = event(x, (0, 1), 1 - hold)
    branches, _ = pair_branches(x, move)
    psi = np.kron(x.hands[0], x.hands[1])
    approved = ask(move, (0, 0), "odd")
    outputs = np.array([k @ psi for key, k in branches.items() if key[:2] == (0, 0)])
    assert outputs.shape == (15, 25)
    assert abs(np.linalg.norm(outputs) ** 2 - approved) < 1e-12
    other = np.eye(5) - np.outer(x.hands[1], x.hands[1].conj())
    assert np.linalg.norm(outputs.reshape(-1, 5) @ other.T) < 1e-12
    weight *= approved * ask(at1, (0, 0), "odd")
    assert list(x.load[:3]) == [1, 1 + sign, 1]
    assert list(x.reserve2[:3]) == [7, 7, 8]
    # Home 1 answers before 2. Use its marginal, including either answer at 2.
    _, replies = x.compare(at1, Branch([0, 1]))
    assert replies[0]["home"] == 1
    return weight, replies[0]["probabilities"][0]


def read(graph, sign, pair, correction=None):
    raw = []
    for k in range(4):
        ray = (pair[0] + 1j**k * pair[1]) / sqrt(2)
        raw.append([replay(graph, sign, ray, m, correction) for m in WINDOWS])
    weights, rates = np.array(raw).T
    assert weights.min() > 0 and np.ptp(weights) < 1e-12
    assert np.max(abs(rates[::2] - rates[1::2])) < 1e-12
    values = rates[::2]
    z = values[:, 0] - values[:, 2] + 1j * (values[:, 3] - values[:, 1])
    assert min(abs(z)) > 0.0022
    ratio = z[1] / z[0]
    assert abs(abs(ratio) - 1) < 1e-11
    return dict(
        ready=values.tolist(),
        visibility=float(abs(z[0])),
        angle=float(np.angle(ratio)),
        prefix=float(2 * weights[0, 0]),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    frame, pairs = directions()
    # Only the double's transverse panel supplies the angle.
    train = read(graph, 1, pairs["transverse"])
    alpha = train["angle"] / 2
    assert abs(alpha - pi / 12) < 1e-11
    rows = []
    for s in (1, -1):
        correction = replace_turn(frame, s * alpha, s)
        native = {key: read(graph, s, pair) for key, pair in pairs.items()}
        vector = {key: read(graph, s, pair, correction) for key, pair in pairs.items()}
        for key in pairs:
            for metric in ("visibility", "prefix"):
                assert abs(native[key][metric] - vector[key][metric]) < 1e-12
        np.testing.assert_allclose(
            native["transverse"]["ready"],
            vector["transverse"]["ready"],
            atol=1e-12,
            rtol=0,
        )
        for records, targets in (
            (native, [2 * s * alpha, 2 * s * alpha, 0]),
            (vector, [2 * s * alpha, s * alpha, -s * alpha]),
        ):
            angles = [records[key]["angle"] for key in pairs]
            np.testing.assert_allclose(angles, targets, atol=1e-11, rtol=0)
        error = sum(
            2 * asin(2 * sqrt(2) * 1e-4 / native[key]["visibility"])
            for key in ("plus", "minus")
        )
        assert error < 0.087
        rows.append(dict(sign=s, native=native, vector=vector))
    return dict(
        calibrated=alpha,
        native_sum=rows[0]["native"]["plus"]["angle"]
        + rows[0]["native"]["minus"]["angle"],
        vector_sum=rows[0]["vector"]["plus"]["angle"]
        + rows[0]["vector"]["minus"]["angle"],
        angle_error=error,
        panels=rows,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))

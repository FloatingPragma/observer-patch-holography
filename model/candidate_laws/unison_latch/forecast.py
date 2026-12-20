"""Use one delivered active record to design and predict both analyser banks."""

from math import pi, sqrt
import json
import numpy as np

from ..unison_reply import packet, front
from ..chime import ports
from ..unison_loom import reader as field
from ..unison_knot import predict
from . import acquire as A, law

H = np.array([[1, 1], [1, -1]]) / sqrt(2)


def check(info, t):
    w = front._words(info)
    if info["passes"] != 1 or info["strict_repairs"] != 1:
        raise ValueError("expected a single initial repair")
    np.testing.assert_array_equal(w[0, [3, 4]], [[22, 40, 50], [58, 40, 40]])
    np.testing.assert_array_equal(t["lab"][0, [3, 4]], [[4, 2, 8], [3, 7, 0]])


def response(info, t):
    check(info, t)
    mesh = field.layout(info)
    x = (t["lo"][0] + t["hi"][0]) / 2
    d = (t["lo"][0] - t["hi"][0]) / 2
    incoming = d * np.sqrt((1 + 1 / (x * x + d * d)) / 3)
    links = field.pulses(ports.H[mesh.port], incoming)
    _, force = field.loops_and_gradient(mesh, links)
    np.testing.assert_array_equal(mesh.pair[3], [3, 4])
    baseline = 1 - force[3, :3, :3].trace().imag / 3
    residual = t["close"][0, 3] - baseline
    if abs(x[3]) < 1e-6:
        raise ValueError("blind close")
    angle = residual * d[3] / x[3] / sqrt(3)
    debit = (x[3] ** 2 + d[3] ** 2 + 1 - residual**2 - 3 * angle**2) / 12
    return (
        dict(
            inlet=float(incoming[3]),
            turn=float(angle),
            baseline=float(baseline),
            close=float(t["close"][0, 3]),
            debit=float(debit),
        ),
        incoming,
        mesh,
    )


def bases(mesh, incoming, angle):
    """First link carries the opposite turn of the other hand across the seam."""

    def z(a, b, theta=None):
        (e,) = np.flatnonzero((mesh.pair == sorted((a, b))).all(axis=1))
        return ports.pulse(
            int(mesh.port[e]),
            (1 if a < b else -1) * (incoming[e] if theta is None else theta),
        )

    v = predict._tick()[:, [0, 3]]
    left = z(3, 8) @ z(3, 2) @ z(4, 3) @ z(4, 3, angle) @ v
    right = z(4, 0) @ z(4, 7) @ z(3, 4) @ z(3, 4, angle) @ v
    return left, right


def ray(theta):
    return np.array([np.cos(theta / 2), np.sin(theta / 2)])


def banks(u, v):
    return np.array(
        [
            [u @ ray(t * pi / 8) for t in (1, 5)],
            [v @ H @ ray(t * pi / 8) for t in (3, -1)],
        ]
    )


def probabilities(pair, bank, i, j, separate):
    # Two sharp effects applied directly to the four product components.
    coeff = np.ones((2, 2)) / 2 if separate else H / sqrt(2)
    amplitude = pair[0] @ coeff @ pair[1].T
    left = bank[0, i].conj() @ amplitude
    right = amplitude @ bank[1, j].conj()
    a = float(np.vdot(left, left).real)
    b = float(np.vdot(right, right).real)
    both = float(abs(left @ bank[1, j].conj()) ** 2)
    if not 2**-24 < a < 1 - 2**-24:
        raise ValueError("conditional settings")
    return dict(
        left=a,
        plus=both / a,
        minus=(b - both) / (1 - a),
        correlation=1 - 2 * a - 2 * b + 4 * both,
    )


def forecast():
    fit = {arm: r for arm, _, r in A.load("fit")}
    info, t, _ = fit["random", 0, 0, A.SEED, None]
    report, incoming, mesh = response(info, t)
    active = bases(mesh, incoming, report["turn"])
    bank = banks(*active)
    tables = {}
    for ctrl, tag in law.TAGS.items():
        pair = (
            bases(mesh, incoming, report["inlet"]) if ctrl == "undepleted" else active
        )
        tbl = {
            f"{i}{j}": probabilities(pair, bank, i, j, ctrl == "separate")
            for i in range(2)
            for j in range(2)
        }
        tables[tag] = dict(
            settings=tbl,
            chsh=sum(
                (1 - 2 * (key == "11")) * v["correlation"] for key, v in tbl.items()
            ),
        )
    return bank, dict(
        receipt=packet.digest(A.paths("fit")[0]), meter=report, arms=tables
    )


if __name__ == "__main__":
    bank, data = forecast()
    path = A.HERE / "rays.npz"
    if path.exists():
        np.testing.assert_allclose(bank, A.banks(), rtol=0, atol=2e-12)
    else:
        np.savez(path, rays=bank)
    out = A.HERE / "forecast.json"
    if out.exists() and json.loads(out.read_text()) != data:
        raise ValueError("changed prediction")
    out.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")

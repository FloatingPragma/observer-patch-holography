"""Two-write energy test with the four loop channels read independently."""

import json
import numpy as np
from ..unison_reply import packet, front
from ..unison_loom.reader import layout
from . import loops as L


def check(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=1e-9)


def rate_meter(rate):
    """Infer integer circulation from the imaginary triplet reading only."""
    a, b, c, d = rate.T
    if not np.isfinite(rate).all() or not (abs(b) < 3).all():
        raise ValueError("outside circulation domain")
    k = np.rint(9 * np.arcsin(b / 3)).astype(int)
    if np.max(abs(k)) > 5:
        raise ValueError("outside pentagon")
    check(b, 3 * np.sin(k / 9))
    check(a, 3 * np.cos(k / 9))
    check(c, 2 * np.cos(k / 6))
    check(d, -2 * np.sin(k / 6))
    v = (6 / 25) * sum(5 - a - c)
    t = (6 / 25) * sum(k * (b / 9 - d / 6))
    return k, float(v), float(t)


def panel(positive, negative, idle):
    i, t, h = positive
    j, u, other = negative
    if i != j or i["passes"] != 2:
        raise ValueError("unmatched paths")
    check(t["lab"], u["lab"])
    check(t["rate"], u["rate"])
    check(h[0], other[0])
    check(t["rate"][0], idle["rate"][0])
    for field in ("lo", "hi", "close"):
        check(t[field][0], u[field][0])
    k, v, tangent = rate_meter(t["rate"][1] - idle["rate"][1] + [3, 0, 2, 0])
    mesh = layout(i)
    gain = front._gains(mesh, front._words(i), t["lab"])
    for corners, edges, reverse in mesh.rings:
        check(k[corners], ((1 - 2 * reverse) * gain[0, edges]).sum(axis=1))
    # Paired second openings give m1. Reversed closes give m2.
    a = (t["lo"] + t["hi"]) / 2
    b = (u["lo"] + u["hi"]) / 2
    m1 = (a[1] + b[1]) / 2
    m2 = (t["close"][1] + u["close"][1]) / 2
    check(m1, gain[0])
    check(a[1] - b[1], 2)
    x = a - np.stack([np.zeros_like(m1), m1])
    d = (t["lo"] - t["hi"]) / 2
    check(d, (u["lo"] - u["hi"]) / 2)
    if np.min(abs(x)) < 0.1:
        raise ValueError("unresolved angle")
    entrance = x**2 + d**2 + 1 + 2 * abs(a - x)
    check(
        d[0] * np.sqrt(entrance[0] / (x[0] ** 2 + d[0] ** 2) / 3),
        np.sign(d[0]) * 2 * np.pi,
    )
    y = t["close"] - np.stack((m1, m2))
    debit = (entrance - y**2 * (1 + (d / x) ** 2)) / 12
    work = (gain**2 + 2 * gain * (a - x)) / 12
    check(debit, work)
    kinetic = np.array([sum(m1 * m1), sum(m2 * m2 - m1 * m1)]) / 12
    check(kinetic[0], sum(debit[0]))
    gap = kinetic[1] - sum(work[1])
    # Vary only the second closed momentum, holding the source fixed.
    allowance = (2 * sum(abs(m2)) * 0.001 + len(m2) * 1e-6) / 12
    return dict(
        circulation=k.tolist(),
        potential=v,
        tangent=tangent,
        corrected=v - tangent / 2,
        kinetic=kinetic.tolist(),
        impulse=work.sum(axis=1).tolist(),
        measured=debit.sum(axis=1).tolist(),
        second_gap=float(gap),
        second_error=float(allowance),
    )


def report():
    rows = dict(L.load())
    results = []
    for trial in range(L.N):
        panels = {
            name: panel(
                rows[trial, name, 1], rows[trial, name, -1], rows[trial, "idle", 1][1]
            )
            for name in L.ROUTES
        }
        check(panels["idle"]["impulse"][0], 0)
        check(panels["short"]["impulse"][0], 5 / 12)
        check(panels["long"]["impulse"][0], 9 / 12)
        matrix = np.array(
            [[panels[r][key] for key in ("potential", "tangent")] for r in L.ROUTES[1:]]
        )
        # For entry errors bounded by eps the perturbation has norm at most 2 eps.
        least = float(np.linalg.svd(matrix, compute_uv=False)[-1])
        results.append(dict(routes=panels, least_singular=least))
    return dict(receipt=packet.digest(L.BOOK), trials=results)


if __name__ == "__main__":
    path = L.A.HERE / "loop_read.json"
    data = report()
    if path.exists() and json.loads(path.read_text()) != data:
        raise ValueError("changed result")
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")

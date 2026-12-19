"""A measured energy floor common to all calibrated position translations."""

import json
import numpy as np
from scipy.stats import norm

from ...chime import ports
from ...unison_loom import reader, relativity as kg
from ..causal_clock import records
from . import drive, loop, work


LIMIT = norm.isf(0.01 / (43 * 8))
H = kg.H


def prior(info, delta, inst, gain, n):
    """Independent prefix products, Taylor drift and ordinary central work."""
    mesh = kg.layout(info)
    delta = delta[: n + 1]
    z = delta[0] * np.sqrt(kg.S) / 2
    link = reader.pulses(ports.H[mesh.port], z)
    electric = np.zeros_like(link)
    area = 6 / np.bincount(np.asarray(info["faces"]).ravel())
    current = np.zeros(len(z))
    path = []
    for t, f in enumerate(gain):
        values, grad = reader.loops_and_gradient(mesh, link)
        if t == 0:
            initial = (1 - (values[:, 0] + values[:, 2]) / 5) @ area
        V = (1 - (values[:, 0] + values[:, 2]) / 5) @ area
        K = np.sum(abs(electric) ** 2) / 10
        mixed = H * np.vdot(electric, grad).real / 10
        if t == n:
            path.append([current, K + V, K + V - mixed, 0.0, 0.0])
            break
        electric += f[:, None, None] * reader.Y - H * grad
        nxt = electric[:, :3, :3].trace(axis1=1, axis2=2).imag
        path.append(
            [
                current,
                K + V,
                K + V - mixed,
                f @ (2 * current + f) / 12,
                f @ (current + nxt) / 12,
            ]
        )
        link = link @ reader.drift(electric)
        current = nxt
    projected = np.stack([r[0] for r in path[1:]]) @ inst["P"][:, :8]
    net = initial + np.cumsum([r[3:] for r in path[:-1]], axis=0)
    other = np.array([r[1:3] for r in path[1:]])
    settings = {k: info[k] for k in drive.LAYOUT}
    (inst2, journal, x0, j, m), cost = loop.costs(settings, delta)
    left = journal[mesh.pair[:, 0], :, mesh.slot[:, 0]].T
    np.testing.assert_array_equal(left // 3 % 3 - left // 27, gain[: n + 1])
    predicted = drive.cuts(drive.scales(inst2), x0, j, m)[0][:n, 2]
    discrepancy = max(
        np.max(abs(projected - predicted)),
        np.max(abs(other[:, 0] - cost["raw"])),
        np.max(abs(other[:, 1] - cost["midpoint"])),
        np.max(abs(net.max(1) - cost["net"])),
    )
    if discrepancy > 1e-5:
        raise ArithmeticError("inconsistent early predictors")
    return projected, net, other, discrepancy


def combine(a, alpha, hk, smooth):
    """Dual weights for the level and increment estimates."""
    if not smooth:
        return a.copy(), np.zeros_like(a)
    n = len(a)
    D = np.eye(n) - np.eye(n, k=-1)
    var = 3 * alpha * hk**2
    precision = np.eye(n) / 1.5 + (D.T @ D)[None, :, :] / var[:, None, None]
    x = np.linalg.solve(precision, a.T[:, :, None])[:, :, 0].T
    y, d = x / 1.5, (D @ x) / var
    np.testing.assert_allclose(y + D.T @ d, a, atol=1e-9)
    return y, d


def observe(tape, gain, inst, a, index, smooth, *, prices=None):
    n = len(a)
    hk = H * inst["k"][:8]
    alpha = inst["alpha"][:8]
    P = inst["P"][:, :8]
    y, d = combine(a, alpha, hk, smooth)
    rate = tape["rate"][:n]
    loops = ((2 * rate[:, :, 1] - 3 * rate[:, :, 3]) / 5 * inst["sgn"]) @ inst["V"][
        :, :8
    ]
    change = gain[:n] @ P - hk * loops
    area = 6 / abs(inst["C"]).sum(axis=0)
    level = y @ P.T
    if prices is None:
        prices = (np.arange(n) <= index).astype(float)
    f = gain[:n] * prices[:, None]
    opening = (tape["lo"][: n + 1] + tape["hi"][: n + 1]) / 2
    C = tape["close"][:n]
    first = (f * (2 * opening[:-1] + gain[:n])).sum() / 12
    mid = (f * (opening[:-1] + C)).sum() / 12
    V = (1 - (rate[0, :, 0] + rate[0, :, 2]) / 5) @ area
    reading = np.sum(level * (opening[1:] + C) / 2) + np.sum(d * change)
    var0 = 6 * (area @ area) / 25 + np.sum(3 * alpha * (hk * d) ** 2)
    variances = []
    for right in (0.0, 1 / 12):
        wo = np.zeros_like(opening)
        wo[1:] = level / 2
        wo[:-1] -= (1 / 6 - right) * f
        wc = level / 2 - right * f
        variances.append(var0 + 3 * (np.sum(wo**2) + np.sum(wc**2)))
    return reading - V - np.array([first, mid]), np.array(variances)


def evaluate(info, tape):
    n = min(24, len(tape["close"]) - 1)
    tab = records.words(info, kg.layout(info))
    gain = tab[:, :, 2] - tab[:, :, 0]
    inst = kg.instrument(info)
    k = inst["k"][:8]
    theta = 2 * np.arcsin(H * k / 2)
    path, expected, other, err = prior(info, tape["lo"] - tape["hi"], inst, gain, n)
    out = dict(n=n, check=err)
    for name in ["ball", "one"]:
        phi = theta + 2 * np.pi * np.repeat(work.BRANCHES[name], [3, 5])
        weight = (1 - (H * k / 2) ** 2) * phi / (12 * np.sin(theta))
        minimum = np.sum(weight * path**2, axis=1)
        gap = minimum - expected.max(axis=1)
        i = int(gap.argmax())
        a = np.zeros_like(path)
        a[i] = 2 * weight * path[i]
        row = out[name] = dict(
            label=i + 1,
            electric=minimum[i],
            expected=expected[i].tolist(),
            field=other[i].tolist(),
            margin=gap[i],
            max_ratio=float(
                max(minimum / np.maximum(expected.max(axis=1), other.max(axis=1)))
            ),
        )
        for method in ["paired", "combined"]:
            y, var = observe(tape, gain, inst, a, i, method == "combined")
            num = y - minimum[i]
            row[method] = dict(
                value=num.tolist(),
                variance=var.tolist(),
                z=(num / np.sqrt(var)).tolist(),
            )
    return out


def pool(rows, limit=LIMIT):
    out = {}
    for name in ["ball", "one"]:
        for method in ["paired", "combined"]:
            info = [r[name] for r in rows]
            var = np.array([r[method]["variance"] for r in info])
            weights = np.maximum(0, [r["margin"] for r in info]) / var.max(axis=1)
            key = name + "_" + method
            if max(weights) <= 0:
                out[key] = None
                continue
            y = np.array([r[method]["value"] for r in info])
            num = weights @ y
            sd = np.sqrt(weights**2 @ var)
            out[key] = dict(
                count=int((weights > 0).sum()),
                z=(num / sd).tolist(),
                lower=((num - limit * sd) / weights.sum()).tolist(),
            )
    return out


def run():
    out = dict(limit=LIMIT, cases={}, groups={})
    base, clock = [], []
    for panel, key, info, tape in loop.receipts():
        r = out["cases"][key] = evaluate(info, tape)
        (clock if panel == "clock" else base).append(r)
        print(
            key,
            r["ball"]["label"],
            r["ball"]["margin"],
            r["ball"]["combined"]["z"],
            flush=True,
        )
    for k, rows in [("base", base), ("clock", clock), ("all", base + clock)]:
        out["groups"][k] = pool(rows)
    return out


if __name__ == "__main__":
    (drive.HERE / "floor.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )

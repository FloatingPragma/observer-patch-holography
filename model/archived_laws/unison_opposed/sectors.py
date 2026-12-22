"""Blind forecasts, clock comparisons and tests for a stationary signal."""

from pathlib import Path
from hashlib import sha256
import sys
import json
import numpy as np
from .flight import EPS, WIDTH, settings, LAW, PANELS
from .wave import E, Z, require, align
from .stationarity import certificates, identify
from ..unison_return_field.replay import delivered


def concentration(exits, norm, dist):
    # The comparison C conserves each home's total power.
    power = exits.sum(axis=2) / (3 * norm)
    error = 2 * E / norm
    diameter = int(dist.max())

    def bound(values):
        radii = np.full((2, len(power)), diameter)
        for r in range(diameter - 1, -1, -1):
            best = (values @ (dist <= r).T).max(axis=1)
            radii[0, best >= 0.5] = r
            radii[1, best >= 0.9] = r
        return radii

    low = bound(power + error)
    high = bound(np.maximum(0, power - error))
    return dict(
        diameter=diameter,
        final=np.stack([low[:, -1], high[:, -1]], axis=1).tolist(),
        widest=low.max(axis=1).tolist(),
        late=low[:, len(power) // 2 :].min(axis=1).tolist(),
    )


def phase(readings, norm):
    rows, m, _ = readings.shape
    scale = norm * EPS
    q = readings.astype(float).reshape(rows, m, 3, 2) * 1e-8
    require(not q[0].any(), "origin")
    # Positive perturbation contributes a negative quadrature.
    y = (q[1:, :, :, 1] - q[1:, :, :, 0]).sum(1) / (2 * scale)
    elapsed = 1.0 + np.arange(len(y))
    d = elapsed**3 * EPS**2 / 6 + m * 0.5001e-8 / scale + 1e-7
    return y, d


def pressure(data, near, rev, norm, area, n):
    r, m, _ = data.shape
    u, v, x, y = data[1:].reshape(r - 1, m, 4, 3).transpose(2, 0, 1, 3) * 1.0e-6
    require(data.min() >= 0 and area.min() >= 0, "negative detector reading")
    i, k = np.where(np.arange(m)[:, None] < near)
    j = near[i, k]
    t = rev[i, k]
    pair = lambda a, b: np.stack([a, b], axis=-1)
    U = pair(u[:, i, k], v[:, i, k])
    V = pair(v[:, j, t], u[:, j, t])
    X = pair(x[:, j, t], y[:, j, t])
    Y = pair(y[:, i, k], x[:, i, k])
    require(np.max(abs(X + Y - U - V)) <= 4 * E + 1e-10, "exchange")
    require(np.max(abs((U + V).sum((1, 2)) - 3 * norm)) <= 6 * m * E + 1e-10, "norm")

    def span(p, q, e):
        left = np.sqrt(np.maximum(0, p - e))
        right = np.sqrt(np.maximum(0, q - e))
        high = np.sqrt(p + e)
        upper = np.sqrt(q + e)
        # Controller chooses the maximum over measured directions.
        # Uniform bound on the loss from that optimum.
        error = np.sqrt(2 if p.ndim == 3 else 4) * Z
        loss = 2 * error * (upper + high + error) + 1e-13

        def total(x):
            return np.cumsum(x.reshape(len(x), -1).sum(1)) / (3 * norm)

        return (
            total(left * right - loss),
            total(high * upper),
            total(left * right),
            total(loss),
        )

    p = U + X
    q = V + Y
    d = area[1:, i, k] * 1.0e-6
    require(np.array_equal(area[:, i, k], area[:, j, t]), "shared input")
    a, b = p.sum(2), q.sum(2)
    lo = np.maximum(0, a - 4 * E) * np.maximum(0, b - 4 * E) - 4 * n * n * (d + E) ** 2
    hi = (a + 4 * E) * (b + 4 * E) - 4 * n * n * np.maximum(0, d - E) ** 2
    require(np.min(hi) > -1.0e-10, "interval")
    loss = 4 * Z * (np.sqrt(a + 4 * E) + np.sqrt(b + 4 * E) + 2 * Z) + 1e-13

    def total(x):
        return np.cumsum(x.sum(1)) / (3 * norm)

    left = np.sqrt(np.maximum(0, lo))
    right = np.sqrt(np.maximum(0, hi))
    common = total(left - loss), total(right), total(left), total(loss)
    return common, span(p, q, 2 * E), span(a, b, 4 * E)


def resolve(bank, near, rev, area, n, b, h, norm, exits, dist):
    # Reconstruct the two sectors from separately digitized local samples.
    re, im = np.split(bank, 2, axis=-1)
    A, L, z = np.split((re + 1.0j * im) * 1.0e-6, 3, axis=-1)
    require(np.max(abs(abs(z) - 1)) <= Z, "unit links")
    require(np.array_equal(z, z[:, near, rev].conj()), "reciprocal")
    C = 2 * np.ones((3, 3)) / 3 - np.eye(3)
    eps = np.sqrt(2) * Z
    checks = dict(
        stationarity=certificates(z[1:], b),
        blind=identify(A[0], z[1:], near, rev, dist, exits, n, b),
    )
    if norm == 1:
        checks["range"] = concentration(exits, norm, dist)
    for s, k in ((1, "plus"), (-1, "minus")):
        w = (A + s * L) / np.sqrt(2)
        source = w[:-1, near, rev]
        shifted = n * z[1:] * source
        delta = 1.0j * s * b * w[:-1]
        observed = w[1:]
        error = (n * (eps + Z * abs(source)) + b * eps) @ abs(C) + eps + 1.0e-10
        residual = abs(observed - (shifted - delta) @ C)
        require(np.all(residual <= error), "signed propagation")
        other = abs(observed - (shifted + delta) @ C)
        amplitude = abs(w)
        power = (amplitude**2).sum((1, 2)) / 3
        target = norm * (0.5 if h == "phase" else int(h == k))
        radius = (eps * (2 * amplitude + eps)).sum((1, 2)) / 3 + 1.0e-10
        require(np.all(abs(power - target) <= radius), "independent conservation")
        if not target:
            require(np.max(amplitude) <= eps + 1.0e-10, "unoccupied channel")
        checks[k] = [
            float(power[-1]),
            float(radius[-1]),
            float(np.max(residual)),
            int(np.sum(other > error)),
        ]
    if h != "phase":
        require(not np.any(area), "rank")
    parity = np.full(len(near), -1)
    parity[0] = 0
    queue = [0]
    odd = False
    for home in queue:
        for j in near[home]:
            if parity[j] < 0:
                parity[j] = 1 - parity[home]
                queue.append(j)
            elif parity[j] == parity[home]:
                odd = True
    require(len(queue) == len(near) and odd, "connected and odd")
    checks.update(
        determinants=int(np.count_nonzero(area[1:]) // 2),
        forecasts=int(2 * observed.size),
    )
    return checks


def read(info, tape, name, arm):
    require(name in ("spindle", "loom"), "hand")
    channel, launch = arm.split("-")
    require(
        channel in ("phase", "plus", "minus") and launch in ("opening", "single"),
        "preparation",
    )
    lab = tape["lab"]
    rows, m, _ = lab.shape
    out = dict(rows=rows)
    if rows < 4:
        return out, {}
    near, rev, where, dist = align(info, lab, WIDTH)
    if dist is None:
        return out, {}
    norm = (
        1
        if arm.endswith("single")
        else int(((np.asarray(info["initial_loads"], int) - 1) ** 2).sum())
    )
    if not norm:
        return out, {}
    bank = lab[where, np.arange(m), -18:]
    rates, dr = phase(bank[:, :, :6], norm)
    area = lab[where, np.arange(m), -21:-18]
    n = np.sqrt(0.75) if name == "spindle" else 1.0
    h = channel
    exits = bank[1:, :, -6:].reshape(rows - 2, m, 2, 3).sum(2) * 1.0e-6
    out.update(
        resolve(
            lab[where, np.arange(m), -39:-21],
            near,
            rev,
            area,
            n,
            0.5 if name == "spindle" else 0.0,
            h,
            norm,
            exits,
            dist,
        )
    )
    common, separate, net = pressure(bank[:, :, 6:], near, rev, norm, area, n)
    same = np.arange(len(rates)) + 1

    def outside(v, d, target):
        low, hi, _, _ = target
        return (v + d < low) | (v - d > hi)

    out.update(
        steps=len(rates),
        power=norm,
        end=[float(x) for x in rates[-1]],
        radius=float(dr[-1]),
    )
    for k, target, alt, key in [
        (0, common, net, "common"),
        (1, separate, net, "distinct"),
        (2, net, separate, "joined"),
    ]:
        lo, hi, minimum, loss = target
        require(not outside(rates[:, k], dr, target).any(), "phase " + key)
        out[key] = dict(
            pred=[float(lo[-1]), float(hi[-1])],
            raw=[float(minimum[-1]), float(hi[-1])],
            loss=float(loss[-1]),
            alternative=int(outside(rates[:, k], dr, alt).sum()),
            lower=int(outside(rates[:, 0], dr, target).sum()),
            rest=int((abs(same - rates[:, k]) > dr).sum()),
        )
    bottom = np.max(rates - dr[:, None], axis=1)
    top = np.min(
        rates + dr[:, None] + np.column_stack([v[3] for v in (common, separate, net)]),
        axis=1,
    )
    out["incompatible"] = int(np.sum(bottom > top))
    if h != "phase":
        require(np.all(bottom <= top), "single duration")
    out["separations"] = int((abs(rates[:, 1] - rates[:, 2]) > 2 * dr).sum())
    out["terminal"] = bool(abs(rates[-1, 1] - rates[-1, 2]) > 2 * dr[-1])
    out["spread"] = int((rates[:, 2] - rates[:, 0] > 2 * dr).sum())
    out["native"] = int((rates[:, 1] - rates[:, 0] > 2 * dr).sum())
    require(
        np.all(
            np.diff(rates, axis=1)
            >= -2 * dr[:, None]
            - np.maximum(common[3], net[3])[:, None]
            - separate[3][:, None]
        ),
        "ordered",
    )
    return out, {}


def main(root, panels):
    pins = json.loads(Path(__file__).with_name("manifests.json").read_bytes())
    for panel in panels:
        folder = root / panel
        data = {}
        for name in ("spindle", "loom"):
            receipt = sha256((folder / name / "manifest.json").read_bytes()).hexdigest()
            print(
                panel,
                name,
                receipt,
                "original" if receipt == pins[panel][name] else "different replay",
                flush=True,
            )
        for name, key, spec, a, _ in delivered(folder, LAW, settings(panel), read):
            data[name + key] = a
            print(name, key, a, flush=True)
        (folder / "observations.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:] or PANELS)

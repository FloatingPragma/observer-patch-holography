"""Clasp metrology from verified receiver records. No private simulator state."""

from math import atan2, sqrt, pi
import json
import numpy as np
from ..chime import ports
from ..unison_reply import front, packet
from ..unison_knot import predict
from ..unison_knot.circuit import detour
from ..unison_loom.reader import layout
from . import acquire as A, setup

EDGES = [22, 24]
SITES = [6, 13]
EPS = 1e-9


def equal(a, b):
    np.testing.assert_allclose(a, b, atol=2e-11, rtol=0)


def check_path(record, route, j, mode, control):
    """Verify the recorded route, pulse calibration and free intervals."""
    info, t, h = record
    if info["passes"] != 2 or info["stop_flags"] != [3, 3, 1]:
        raise ValueError("expected a two-write detour")
    equal(np.flatnonzero(h[0]), [0])
    equal(np.flatnonzero(h[1]), [6, 12, 13, 17])
    mesh = layout(info)
    equal(mesh.pair, detour.contacts())
    equal(mesh.port[[22, 15, 24]], [0, 5, 0])
    w = front._words(info)
    equal(t["lab"][0, 12], [17, 11, 13])
    equal(w[0, 12], [30, 40, 50])
    equal(
        t["lab"][1, [0, 6, 12, 13]],
        [[6, 4, 1], [0, 16, 15], [13, 17, 11], [12, 14, 18]],
    )
    equal(w[1, [0, 6, 12, 13]], [[28, 0, 0], [12, 30, 40], [52, 58, 40], [68, 40, 40]])
    for k, site in zip(*np.nonzero(h), strict=True):
        ray = predict.native(site)
        if k == 1 and site in SITES and mode != "native":
            ray = setup.RAYS["cos" if mode == "reverse" else mode]
        equal(t["view"][k, site], ray)

    gains = np.zeros((2, 30))
    for k in range(2):
        for e, (a, b) in enumerate(mesh.pair):
            (slot,) = np.flatnonzero(t["lab"][k, a] == b)
            word = int(w[k, a, slot])
            gains[k, e] = word // 3 % 3 - word // 27
    path = detour.SHORT if route == "short" else detour.LONG
    expected = np.zeros_like(gains)
    for a, b in zip(path, path[1:]):
        expected[0, detour.contacts().index(tuple(sorted((a, b))))] = np.sign(a - b)
    expected[1, [22, 15, 11]] = [-1, 1, -1]
    equal(gains, expected)
    # The declared entrance calibration is checked separately from the meter.
    # After full initial turns the initial force vanishes.
    m = np.vstack((np.zeros(30), gains[0]))
    raw = np.array([(t["lo"] + t["hi"]) / 2 - m, (t["lo"] - t["hi"]) / 2])
    inlet = raw * np.sqrt(1 + (1 + 2 * np.abs(m)) / (raw**2).sum(axis=0))
    equal(abs(inlet[1, 0]), 2 * pi * sqrt(3))
    a, x = A.DRIVES[j]
    equal(inlet[0, 1, EDGES], -x if mode == "reverse" else x)
    equal(inlet[1, 1, EDGES], -a * sqrt(3))
    equal(inlet[1, 1, 15], sqrt(12 * pi * pi + 1))
    equal(inlet[0, 1, 15], 0)
    equal(np.delete(abs(inlet[1, 1]), [22, 24, 15]), 2 * pi * sqrt(3))
    return int(gains[0, 22])


def same(anchor, record, reverse=False):
    i, t, h = record
    b, u, w = anchor
    if b != i:
        raise ValueError("paths changed")
    equal(h[0], w[0])
    for key in ("rate", "lab", "lo", "hi", "close"):
        if reverse and key in ("lo", "hi", "close"):
            equal(u[key][0], t[key][0])
            equal(np.delete(u[key][1], EDGES), np.delete(t[key][1], EDGES))
        else:
            equal(u[key], t[key])
    if reverse:
        equal(u["lo"] - u["hi"], t["lo"] - t["hi"])


def scan(rows, spec, anchor):
    bounds = np.array([[0.0, 1.0], [0.0, 1.0]])
    for arm in A.arms(spec):
        probe, r = rows[arm]
        same(anchor, r)
        mid = bounds.mean(axis=1)
        if not np.array_equal(probe, mid):
            raise ValueError("invalid bisection")
        signs = r[2][1, SITES]
        bounds[[0, 1], (signs < 0).astype(int)] = mid
    equal(bounds[:, 1] - bounds[:, 0], 2**-A.STEPS)
    return bounds


def meter(quadratures, close_difference, eps=0.0):
    """Two plus-probability brackets and two opposite closing readings."""
    q = np.asarray(quadratures)
    if (
        q.shape != (2, 2)
        or not np.isfinite(q).all()
        or np.any(q[:, 1] < q[:, 0])
        or not np.isfinite(close_difference)
    ):
        raise ValueError("invalid observation")
    x, y = q - 0.25 + np.array([-eps, eps])
    r2 = setup.WEIGHT * (1 - setup.WEIGHT) / 4
    near = sum(0 if v[0] <= 0 <= v[1] else min(abs(v)) ** 2 for v in (x, y))
    far = sum(max(abs(v)) ** 2 for v in (x, y))
    if y[0] <= 0 or near > r2 + 1e-12 or far < r2 - 1e-12:
        raise ValueError("angle branch or detector visibility")
    phases = [atan2(b, a) for a in x for b in y]
    angle = np.array([min(phases), max(phases)])
    c = abs(close_difference) / 2
    energy = (np.array([max(0.0, c - eps), c + eps]) ** 2 + 3 * angle**2) / 12
    return dict(common=c, angle=angle.tolist(), energy=energy.tolist())


def native(site, level, angle):
    """Predict the held-out reading. A one-Lipschitz bound covers the bracket."""
    a = sum(angle) / 2
    ticks = 1 if site == 6 else 2
    v = np.linalg.matrix_power(predict._tick(), ticks) @ predict.native(0)
    v = ports.pulse(0, -a) @ v
    if site == 6:
        v *= np.exp(1j * level * np.array([1 / 3] * 3 + [-1 / 2] * 2) / 3)
    p = abs(np.vdot(predict.native(site), v)) ** 2
    return (p + np.array([-1, 1]) * (angle[1] - angle[0]) / 2).tolist()


def difference(x, y):
    return [x[0] - y[1], x[1] - y[0]]


def contains(b, x):
    return bool(b[0] - EPS <= x <= b[1] + EPS)


def preparation(rows, route, j, control):
    anchor = rows[route, j, "cos", A.N, control][1]
    rev = rows[route, j, "reverse", A.N, control][1]
    same(anchor, rev, True)
    level = check_path(anchor, route, j, "cos", control)
    bands = np.stack(
        [scan(rows, (route, j, mode, control), anchor) for mode in ("cos", "sin")],
        axis=1,
    )
    out = {}
    for idx, site in enumerate(SITES):
        if control and site == 13:
            continue
        edge = EDGES[idx]
        u, v = anchor[1], rev[1]
        dc = u["close"][1, edge] - v["close"][1, edge]
        raw = meter(bands[idx], dc)
        wide = meter(bands[idx], dc, 0.001)
        # Independent prediction from ratios of observed differences.
        d = (u["lo"][1, edge] - u["hi"][1, edge]) / 2
        dx = (
            u["lo"][1, edge] + u["hi"][1, edge] - v["lo"][1, edge] - v["hi"][1, edge]
        ) / 2
        slope = float(-d * dc / dx / sqrt(3)) if abs(dx) > 1e-10 else None
        out[str(site)] = dict(
            brackets=bands[idx].tolist(),
            raw=raw,
            wide=wide,
            slope=slope,
            slope_hit=None if slope is None else contains(raw["angle"], slope),
            native=native(site, level, raw["angle"]),
        )
    return out


def random_pairs(rows):
    pairs = []
    for k in A.SEEDS:
        a, b = [rows["both", 0, "random", k, ctrl][1] for ctrl in (False, True)]
        for key in ("initial_loads", "ballots"):
            equal(a[0][key], b[0][key])
        if len(a[2]):
            for key in ("lo", "hi", "lab", "rate"):
                equal(a[1][key][0], b[1][key][0])
            equal(front._words(a[0])[0], front._words(b[0])[0])
        n = min(len(a[2]), len(b[2]))
        seen = (a[2][:n] != 0) & (b[2][:n] != 0)
        pairs.append(
            dict(
                seed=k,
                writes=[len(a[2]), len(b[2])],
                appointments=not np.array_equal(a[1]["lab"][:n], b[1]["lab"][:n]),
                first_sign=bool(n and np.any(a[2][0] != b[2][0])),
                common_sign=bool(np.any(a[2][:n][seen] != b[2][:n][seen])),
                final=a[0]["final_loads"] != b[0]["final_loads"],
            )
        )
    return pairs


def forecast():
    rows = {arm: (probe, r) for arm, probe, r in A.load("fit")}
    for (route, j, mode, k, ctrl), (probe, r) in rows.items():
        if mode != "random":
            check_path(r, route, j, mode, ctrl)
        if (probe is None) != (mode in ("random", "reverse")):
            raise ValueError("unexpected threshold")
    panels = {}
    for route in A.ROUTES:
        for j in range(len(A.DRIVES)):
            on = preparation(rows, route, j, False)
            off = preparation(rows, route, j, True)
            work = {}
            for field in ("raw", "wide"):
                ref = on["13"][field]["energy"]
                active = difference(ref, on["6"][field]["energy"])
                null = difference(ref, off["6"][field]["energy"])
                work[field] = dict(
                    active=active,
                    control=null,
                    hit=contains(active, (1 if route == "short" else -1) / 12),
                    separates=not contains(active, 0),
                    idle=contains(null, 0),
                )
            panels[f"{route}/{j}"] = dict(on=on, off=off, work=work)
    return dict(
        receipt=packet.digest(A.paths("fit")[0]),
        panels=panels,
        random=random_pairs(rows),
    )


def save(name, record):
    path = A.HERE / name
    text = json.dumps(record, indent=2, allow_nan=False) + "\n"
    if path.exists() and path.read_text() != text:
        raise ValueError("would replace existing result")
    path.write_text(text)


if __name__ == "__main__":
    save("forecast.json", forecast())

"""Measured currents and trace contrasts of a matched cut and one reversed edge."""

import json
from math import cos, sin
import numpy as np

from ...chime import sphere
from ...unison_reply import packet, records
from ..exchange import bearing_runs
from ..echo import clock
from . import runs


INSIDE = [6, 7, 10, 11, 12, 15, 16, 17]
EDGES = [15, 17, 21, 22, 25, 29]
TOL = 1e-8
HOLD = 36


def diagram(info):
    """From the supplied contact labels, independently of service order."""
    homes = {}
    for a, f in enumerate(info["faces"]):
        for i, v in enumerate(f):
            homes.setdefault(tuple(sorted((v, f[i - 1]))), []).append(a)
    pair = np.array([homes[key] for key in sorted(homes)])
    index = {tuple(p): e for e, p in enumerate(pair)}
    d = np.zeros((20, 30), int)
    for e, (a, b) in enumerate(pair):
        d[a, e], d[b, e] = 1, -1
    c = np.zeros((30, 12), int)
    for k in range(12):
        ring = {a for a, f in enumerate(info["faces"]) if k in f}
        start = a = min(ring)
        prev = None
        for _ in range(5):
            b = min((ring & set(info["neighbors"][a])) - {prev})
            e = index[min(a, b), max(a, b)]
            c[e, k] = d[a, e]
            prev, a = a, b
        if a != start:
            raise ValueError("ring")
    np.testing.assert_array_equal(d @ c, 0)
    np.testing.assert_array_equal(abs(c).sum(0), 5)
    if (np.linalg.matrix_rank(d), np.linalg.matrix_rank(c)) != (19, 11):
        raise ValueError("ranks")
    w = d[INSIDE].sum(0)
    np.testing.assert_array_equal(np.flatnonzero(w), EDGES)
    np.testing.assert_array_equal(w[EDGES], [1, 1, -1, -1, -1, -1])
    return pair, c, w


def gains(i, t, pair):
    """Recover each transfer from both delivered words, in the actual visit orders."""
    codes = sphere._codes(i).reshape(20, -1, 3).astype(int).transpose(1, 0, 2)
    visit = t["lab"]

    def read(a, b):
        mask = visit[:, a] == b[:, None]
        if not np.all(mask.sum(2) == 1):
            raise ValueError("missing contact")
        word = codes[:, a][mask].reshape(len(codes), len(a))
        return word // 3 % 3 - word // 27

    a, b = pair.T
    x, y = read(a, b), read(b, a)
    np.testing.assert_array_equal(x, -y)
    return x


def calibration():
    """Use four signed launches and the previous fitted ring operator."""
    chart = bearing_runs.HERE / "chart.json"
    old = json.loads(chart.read_bytes())
    meta = json.loads(bearing_runs.BOOK.read_bytes())
    if old["receipt"] != packet.digest(bearing_runs.BOOK) or meta[
        "file"
    ] != packet.digest(bearing_runs.DATA):
        raise ValueError("angular archive")
    with np.load(bearing_runs.DATA, allow_pickle=False) as data:
        errors = []
        for e in (0, 25):
            readings = []
            for s in (-1, 1):
                key = "sweep-" + str(bearing_runs.GRID.index((e, s)))
                i, t, h = packet.unpack(data, key)
                records.verify(i, t, h)
                if (
                    clock.commitment(i, t, h)
                    != meta["cases"][key]["seals"][1]["active_sha256"]
                ):
                    raise ValueError("calibration seal")
                pair, c, w = diagram(i)
                np.testing.assert_array_equal(gains(i, t, pair)[0], s * np.eye(30)[e])
                readings.append(t["rate"][1, :, 1])
            x = 9 * np.arcsin((readings[1] - readings[0]) / 6)
            errors.append(np.max(abs(x - c[e])))
    errors.append(np.max(abs(c.T @ c - old["matrix"])))
    if max(errors) > TOL:
        raise ValueError("angular operator")
    return (
        pair,
        c,
        w,
        dict(
            receipt=old["receipt"],
            matrix=packet.digest(chart),
            error=float(max(errors)),
        ),
    )


def force(x):
    return 0.48 * (sin(x / 3) + sin(x / 2))


def predict(s, q):
    """Change in sender's third close from reversing the remote edge."""
    v = s * (2 / 3 - 2 * force(1 / 3))
    return force(v) - force(v + q * force(2 / 3) / 3)


def cost(arms, zero):
    """At write two the reversal is still odd on every edge close."""
    minus, plus = arms[-1][1], arms[1][1]
    middle = zero[1]
    k = []
    for j in range(2):
        a, b, u = (t["close"][j] for t in (minus, plus, middle))
        np.testing.assert_allclose((a + b) / 2, u, rtol=0, atol=TOL)
        k.append(float(((a @ a + b @ b) / 2 - u @ u) / 12))
    change = (minus["rate"][1] + plus["rate"][1]) / 2 - middle["rate"][1]
    potential = -6 / 25 * float(np.sum(change[:, [0, 2]]))
    g = force(2 / 3)
    np.testing.assert_allclose(
        k, [0.5, (6 - 8 * g + 12 * g * g) / 12], rtol=0, atol=TOL
    )
    np.testing.assert_allclose(
        potential, 12 / 25 * (5 - 3 * cos(2 / 9) - 2 * cos(1 / 3)), rtol=0, atol=TOL
    )
    return dict(first_close=k[0], second_close=k[1], second_ring=potential)


def inspect(i, t, h, pair, c, w, q, s, g, flip):
    if len(h) <= HOLD or i["stop_flags"][-1] != 0:
        raise ValueError("incomplete")
    f = gains(i, t, pair)
    cut = w.copy()
    if flip:
        cut[25] *= -1
    first = q * cut
    first[0] = s
    np.testing.assert_array_equal(f[0], first)
    np.testing.assert_allclose(
        abs(t["lo"][0] - t["hi"][0]), 2 * np.pi * np.sqrt(12), atol=1e-11, rtol=0
    )
    source = np.flatnonzero(f[g - 1])
    if len(source) != 1 or source[0] not in (9, 10) or f[g - 1, source[0]] != -1:
        raise ValueError("reply")
    chosen = int(source[0])
    check = np.zeros_like(f[:HOLD])
    check[0] = first
    check[g - 1, chosen] = -1
    np.testing.assert_array_equal(f[:HOLD], check)
    np.testing.assert_array_equal(
        f[:HOLD] @ w, [q * (4 if flip else 6)] + [0] * (HOLD - 1)
    )
    np.testing.assert_array_equal(f[0] @ f[0], 1 + 6 * q * q)
    if flip:
        np.testing.assert_array_equal(f[0] @ c, s * c[0] + 2 * q * c[25])
        if chosen != (9 if q == 1 else 10):
            raise ValueError("reversal did not change choice as predicted")
    return f, t, chosen


def gap(x):
    return float(np.max(abs(x)))


def invert(delta, lap):
    """Predict all signed differences in ring current from matched trace changes alone."""
    if not np.isfinite(delta).all() or gap(delta[0]) > TOL:
        raise ValueError("incompatible opening")
    re3, im3, re2, im2 = delta.transpose(2, 0, 1)
    a = (re3 + 1j * im3) / 6
    b = (re2 + 1j * im2) / 4
    product = (a**3 * b**2).imag
    force_difference = 0.08 * (2 * im3 - 3 * im2)
    velocity = np.zeros(12)
    angle = np.zeros(12)
    possible = np.arange(-10, 11)
    decoded = []
    worst = 0.0
    separation = float("inf")
    for j in range(1, len(delta)):
        velocity -= lap @ force_difference[j - 1] / 3
        candidate = (angle + velocity)[:, None] + possible / 3
        x, y = np.sin(candidate / 6), np.sin(candidate / 4)
        distance = np.maximum.reduce(
            (
                abs(abs(x) - abs(a[j, :, None])),
                abs(abs(y) - abs(b[j, :, None])),
                abs(x**3 * y**2 - product[j, :, None]),
            )
        )
        best, other = np.partition(distance, 1, axis=1)[:, :2].T
        worst = max(worst, float(best.max()))
        separation = min(separation, float(other.min()))
        current = possible[distance.argmin(axis=1)]
        decoded.append(current)
        velocity += current / 3
        angle += velocity
    if worst > TOL or separation <= TOL:
        raise ValueError(("unresolved circulation", worst, separation))
    return np.array(decoded), worst, separation


def recover(c, x, y):
    a, b = x[1]["rate"], y[1]["rate"]
    n = min(len(a), len(b))
    result, worst, margin = invert(a[:n] - b[:n], c.T @ c)
    # Only now inspect the gain difference. There is no later ring report
    # to test transfers at the very last common write.
    target = (x[0][: n - 1] - y[0][: n - 1]) @ c
    np.testing.assert_array_equal(result, target)
    return dict(
        writes=len(result),
        nonzero=int(np.count_nonzero(result)),
        active=int(np.count_nonzero(result.any(1))),
        worst=worst,
        margin=margin,
    )


def totals(rows):
    return dict(
        pairs=len(rows),
        writes=sum(x["writes"] for x in rows),
        active=sum(x["active"] for x in rows),
        nonzero=sum(x["nonzero"] for x in rows),
        worst=max(x["worst"] for x in rows),
        margin=min(x["margin"] for x in rows),
    )


def trace_test(c, x, y):
    """Predict the first paired loop response from a difference of actual transfers."""
    n = min(len(x[0]), len(y[0]))
    curl = (x[0][:n] - y[0][:n]) @ c
    response = np.flatnonzero(np.any(curl, axis=1))
    real, imag = (x[1]["rate"][:n, :, :2] - y[1]["rate"][:n, :, :2]).transpose(2, 0, 1)
    signal = np.hypot(real, imag)
    k = int(response[0]) if len(response) else n
    prior = gap(signal[: min(k + 1, n)])
    if prior > TOL:
        raise ValueError("trace before a circulation")
    if k >= n - 1:
        return None
    expected = 6 * abs(np.sin(curl[k] / 18))
    err = gap(signal[k + 1] - expected)
    if err > TOL:
        raise ValueError("incorrect first jump")
    return dict(write=k + 1, common=n, peak=float(signal[k + 1].max()), error=err)


def report():
    pair, c, w, old = calibration()
    triple = {}
    reversed_edge = {}
    for case, (key, (i, t, h)) in zip(runs.cases(), runs.load(), strict=True):
        name, n, q, s, g, mode, flip, j, step = case
        if name != key:
            raise ValueError("case")
        if n < 0:
            continue
        if i["faces"] != sphere.sphere(0).tolist():
            raise ValueError("changed ring labels")
        arm = inspect(i, t, h, pair, c, w, q, s, g, flip)
        if flip:
            reversed_edge.setdefault((g, s), {})[q] = arm
        else:
            triple.setdefault((n, g, s, mode), {})[q] = arm
    if len(triple) != 82 or len(reversed_edge) != 4:
        raise ValueError("missing arms")
    mx = dict(close=0.0, opening=0.0, trace=0.0, even=0.0)
    first = []
    inversion = dict(fresh=[], cal=[], reversal=[])
    for (n, g, s, mode), arms in triple.items():
        f0, t0, base = arms[0]
        k = []
        for q in (-1, 1):
            f, t, chosen = arms[q]
            if chosen != base:
                raise ValueError("changed reply")
            close = t["close"][:HOLD] - t0["close"][:HOLD]
            mx["close"] = max(mx["close"], gap(close - q * w))
            for m in ("lo", "hi"):
                np.testing.assert_array_equal(t[m][0], t0[m][0])
                mx["opening"] = max(
                    mx["opening"], gap(t[m][1:HOLD] - t0[m][1:HOLD] - q * w)
                )
            mx["trace"] = max(mx["trace"], gap(t["rate"][:HOLD] - t0["rate"][:HOLD]))
            k.append(np.sum(t["close"][:HOLD] ** 2, axis=1) / 12)
            inversion["fresh" if n else "cal"].append(recover(c, arms[q], arms[0]))
            result = trace_test(c, arms[q], arms[0])
            if result is not None:
                first.append(dict(n=n, g=g, s=s, mode=mode, q=q, **result))
        diff = (k[0] + k[1]) / 2 - np.sum(t0["close"][:HOLD] ** 2, axis=1) / 12
        mx["even"] = max(mx["even"], gap(diff - 0.5))
    if max(mx.values()) > TOL:
        raise ValueError("cut failed")
    control = []
    for (g, s), arms in sorted(reversed_edge.items()):
        zero = triple[0, g, s, "both"][0]
        measurements = []
        for q in (-1, 1):
            f, t, chosen = arms[q]
            delta = t["close"][:3, 0] - zero[1]["close"][:3, 0]
            inversion["reversal"].append(recover(c, arms[q], zero))
            first_jump = trace_test(c, arms[q], zero)
            if first_jump is None or first_jump["write"] != 1:
                raise ValueError("no immediate circulation")
            np.testing.assert_allclose(delta, [0, 0, predict(s, q)], atol=TOL, rtol=0)
            measurements.append(
                dict(
                    q=q,
                    edge=chosen,
                    delta=float(delta[-1]),
                    predicted=predict(s, q),
                    ring_jump=first_jump,
                )
            )
        control.append(
            dict(
                g=g,
                s=s,
                cost=cost(arms, zero),
                changes=measurements,
                even=sum(r["delta"] for r in measurements) / 2,
            )
        )
    return dict(
        receipt=packet.digest(runs.BOOK),
        angular=old,
        triples=len(triple),
        hold=HOLD,
        held_errors=mx,
        inverse={k: totals(v) for k, v in inversion.items()},
        free_detected=len(first),
        free=first,
        flip=control,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))

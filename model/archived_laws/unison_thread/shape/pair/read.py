"""A mixed transverse comparison from actual settled Thread deliveries."""

import io
import json
import lzma
from fractions import Fraction

import numpy as np

from ....chime import ports
from ....unison_loom import reader
from ...pair_motion import forecast, packet, settle
from ...pair_motion import read as motion
from ..read import peak, traces
from . import export, order

PIN = "7e51cbd948943e1ad9e8f1c47fdaeeaeabb4043692e07fd6e76addd74623537f"
TOL = 1e-7
H = export.LIMIT


def load():
    if settle.digest(export.FILE) != PIN:
        raise ValueError("unexpected export")
    with np.load(io.BytesIO(lzma.decompress(export.FILE.read_bytes()))) as tape:
        data = dict(tape)
    keys = []
    first = None
    manifests = {}
    for section in export.SECTIONS:
        cases, manifests[section] = export.pinned(section)
        before = packet.read(section)
        after = packet.read(section, True)
        first = first or next(iter(before.values()))
        for k, (seed, q, arm, bits) in settle.book(section).items():
            i = len(keys)
            if data["n"][i] != min(H, cases[k]["writes"]) or arm != settle.ARMS[i % 4]:
                raise ValueError("changed grouping")
            for col in ("lab", "words"):
                np.testing.assert_array_equal(
                    data[col][i, :2], np.stack((before[k][col], after[k][col]))
                )
            keys.append((section, seed, q, bits))
    if len(keys) != len(data["n"]) or any(
        keys[j] != keys[(j // 4) * 4] for j in range(len(keys))
    ):
        raise ValueError("incomplete grouping")
    groups = [f"{sec}:{seed}:{q}:{b}" for sec, seed, q, b in keys[::4]]
    return groups, data, first, manifests


def gains(words, lab, pair, n):
    def endpoints(a, b):
        match = lab[:, :, a] == b[None, None, :, None]
        if np.any(match.sum(-1)[np.arange(H) < n[:, None]] != 1):
            raise ValueError("bad slots")
        w = (words[:, :, a] * match).sum(-1).astype(int)
        return w // 3 % 3 - w // 27

    a, b = pair.T
    low = endpoints(a, b)
    np.testing.assert_array_equal(low, -endpoints(b, a))
    return low


def forecast_means(layout, opening, flow, n):
    """No measured loop, hand or private random number enters this prediction."""
    values = np.zeros((len(flow), H, 42, 2), complex)
    cache = {}
    for i, (x, f, count) in enumerate(zip(opening, flow, n, strict=True)):
        key = x.tobytes(), f[: count - 1].tobytes()
        if key not in cache:
            u = reader.pulses(ports.H[layout.port], x / np.sqrt(12))
            e = np.zeros_like(u)
            for j in range(count):
                v, force = reader.loops_and_gradient(layout, u)
                values[i, j] = traces(v)
                if j + 1 < count:
                    e += f[j, :, None, None] * reader.Y - reader.H * force
                    u = u @ reader.drift(e)
            cache[key] = i
        else:
            values[i] = values[cache[key]]
    return values.reshape(-1, 4, H, 42, 2)


def mix(x):
    return ((x[:, 1] - x[:, 0]) + (x[:, 2] - x[:, 3])) / 2


def support(layout, flow):
    """Integer phase accumulation and nearest-neighbour propagation of force differences."""
    J = np.zeros((42, 120), int)
    for v, edges, back in layout.rings:
        J[v[:, None], edges] = 1 - 2 * back
    near = (J @ J.T) != 0
    C = np.zeros((*flow.shape[:3], 42), int)
    C[:, :, 1:] = (flow[:, :, :-1] @ J.T).cumsum(2).cumsum(2)
    if np.ptp(C[:, :, 1], axis=1).any():
        raise ValueError("non-gradient opening")
    signs = []
    for arm, opposite in (([0, 1], [2, 3]), ([0, 2], [1, 3])):
        direct = (C[:, arm] != C[:, opposite]).any(1)
        affected = direct.copy()
        reached = np.zeros_like(direct)
        for t in range(1, H):
            reached[:, t] = affected[:, t - 1] @ near
            affected[:, t] |= reached[:, t]
        signs.append((affected, reached))
    return C, signs[0][0] & signs[1][0], signs[0][1] & signs[1][1]


def witness(measured, pred, bits):
    """Exact nuisance projection on binary64 measurements at one corner and block."""
    raw = measured[bits]
    f = pred[bits]
    re = np.array([[Fraction(float(z.real)) for z in row] for row in raw])
    im = np.array([[Fraction(float(z.imag)) for z in row] for row in raw])
    x, y = mix(re), mix(im)
    w = np.array([x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2] for i in range(3)])
    w = w / sum(abs(w))
    if w @ x or w @ y:
        raise ArithmeticError("nuisance remains")
    exact = float(w @ mix(re * re + im * im))
    w = w.astype(float)
    predicted = float(w @ mix(abs(f) ** 2))
    if abs(predicted - exact) > 1e-10:
        raise ArithmeticError("wrong squared magnitude forecast")
    return dict(bits=bits, weights=w.tolist(), observed=exact, predicted=predicted)


def summarize(keys, window, gains, means, raw, mask, shape_mask):
    d = mix(raw)
    forecast = mix(means)
    square = mix(abs(means) ** 2)
    rows = []
    for t in range(H):
        keep = window > t
        y = d[keep, t]
        p = forecast[keep, t]
        r = square[keep, t]
        m = mask[keep, t]
        h = shape_mask[keep, t]
        if max(peak(y[~m]), peak(r[~h]), peak(y - p)) > TOL:
            raise ArithmeticError("mixed support or forecast failed")
        observed = peak(mix(abs(raw[keep, :, t]) ** 2)[~m])
        if observed > TOL:
            raise ArithmeticError("changed raw power outside support")

        def positive(z):
            return int((abs(z) > TOL).reshape(len(y), -1).any(1).sum())

        row = dict(
            write=t + 1,
            complete=int(keep.sum()),
            mixed_gain=positive(mix(gains[keep, :, t])),
            allowed=positive(m),
            measured=positive(y),
            allowed_power=positive(h),
            predicted_power=positive(r),
            peak=float(peak(y)),
            peak_power=float(peak(r)),
            outside=max(observed, peak(y[~m])),
            surface_error=peak(y - p),
            max_uncoupled_sd=float(
                np.linalg.norm(p.reshape(len(p), -1), axis=1).max() / np.sqrt(3)
            ),
            peak_mean_trace=peak(y.mean(0)),
            peak_mean_predicted_power=peak(r.mean(0)),
            uniform_uncoupled_sd=float(np.linalg.norm(p.mean(0)) * np.sqrt(len(p) / 3)),
        )
        rows.append(row)
    return dict(
        groups=len(keys),
        missing_at_six=[k for k, t in zip(keys, window, strict=True) if t < H],
        writes=rows,
    )


def report():
    keys, data, first, manifests = load()
    head = dict(
        faces=forecast.sphere.sphere(1).tolist(),
        level=1,
        partners=first["lab"].tolist(),
    )
    layout = reader.layout(head)
    np.testing.assert_array_equal(layout.pair, forecast.PAIRS)
    n = data["n"]
    window = n.reshape(-1, 4).min(1)
    valid = np.arange(H) < window[:, None]
    opening = data["opening"]
    np.testing.assert_array_equal(opening, np.repeat(opening[::4], 4, axis=0))
    flow = gains(data["words"], data["lab"], layout.pair, n)
    f = flow.reshape(-1, 4, H, 120)
    source = np.stack(
        [settle.prepare.source(forecast.PATTERN, arm) for arm in settle.ARMS]
    )
    donors = f[:, :, 0] - source[None]
    np.testing.assert_array_equal(donors, np.repeat(donors[:, :1], 4, axis=1))
    g = motion.band(first)
    cost = np.sum((f[:, :, 0] @ g) ** 2, axis=-1) / 12
    change = mix(cost)
    C, mask, power_mask = support(layout, f)
    means = forecast_means(layout, opening, flow, n)
    raw = traces(data["rate"]).reshape(means.shape)
    error = raw - means
    checks = {}
    for seed in settle.SEEDS:
        sel = np.array([int(k.split(":")[1]) == seed for k in keys])
        other = error[sel].reshape(-1, H, 42, 2)
        active = np.arange(H) < n[np.repeat(sel, 4)][:, None]
        checks[seed] = peak((other - other[0])[active])
    relative = C[:, :, 2] - C[:, :1, 2]
    turn = np.exp(1j * relative[..., None] * np.array([1 / 9, -1 / 6]))
    rotation = peak(means[:, :, 2] - means[:, :1, 2] * turn)
    direct = (turn[:, 1] - 1) * (turn[:, 2] - 1)
    joint = turn[:, 3] - turn[:, 1] * turn[:, 2]
    third_error = peak(mix(raw)[:, 2] + 0.5 * means[:, 0, 2] * (direct + joint))
    if third_error > TOL or peak(direct) > TOL or peak(joint) > TOL:
        raise ArithmeticError("unexpected interaction on 3")
    if max(max(checks.values()), rotation) > TOL:
        raise ArithmeticError("noise coupling or rotation failed")
    sections = {}
    for sec in export.SECTIONS:
        for q in (1, -1):
            ids = [
                i
                for i, k in enumerate(keys)
                if k.startswith(sec + ":") and int(k.split(":")[2]) == q
            ]
            sections[f"{sec}:{q}"] = summarize(
                [keys[i] for i in ids],
                window[ids],
                f[ids],
                means[ids],
                raw[ids],
                mask[ids],
                power_mask[ids],
            )
    mixed = abs(mix(raw)) > TOL
    hits = {
        k: int(t[0] + 1)
        for i, k in enumerate(keys)
        if len(t := np.flatnonzero(mixed[i].any((1, 2)) & valid[i]))
    }
    ids = [keys.index(f"all:1591006:-1:{b}") for b in range(64)]
    proof = {
        name: witness(raw[ids, :, 4, 16, block], means[ids, :, 4, 16, block], bits)
        for block, (name, bits) in enumerate(
            (("triplet", [32, 48, 56]), ("doublet", [32, 40, 48]))
        )
    }
    return dict(
        plan=settle.digest(export.HERE / "PLAN.md"),
        order_plan=settle.digest(export.HERE / "ORDER_PLAN.md"),
        appointment=order.compare(keys, data, f, window),
        manifests=manifests,
        export=PIN,
        receivers=list(settle.RECEIVERS),
        runs=len(n),
        groups=len(keys),
        cost_change=[float(change.min()), float(change.max())],
        max_coupling_error=max(checks.values()),
        rotation_error=rotation,
        third_factorization_error=third_error,
        third_peak_individual=peak(raw[:, :, 2] - raw[:, :1, 2]),
        opening_max_arm_change=peak(raw[:, :, :2] - raw[:, :1, :2]),
        opening_mixed=peak(mix(raw)[:, :2]),
        third_both=int(
            ((relative[:, 1] != 0).any(1) & (relative[:, 2] != 0).any(1)).sum()
        ),
        third_overlap=int(np.count_nonzero(relative[:, 1] * relative[:, 2])),
        first_response=hits,
        witness=proof,
        sections=sections,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))

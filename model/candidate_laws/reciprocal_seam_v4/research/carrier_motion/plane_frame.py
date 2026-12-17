"""Infer moving frames from two independent directed pulse records.

The inverse takes only signed mean intervals and local clock pilots.
The separate generator retains the test vectors used for synthesis.
"""

import json

from . import plane_motion as pulse
from .outer_check import read
from .registration import HERE, digest

iv = pulse.iv
box = pulse.interval
SIGNS = [1, -1, -1, -1]


def eta(a, b):
    return a[0] * b[0] - pulse.dot(a[1:], b[1:])


def apply(frame, v):
    return [
        sum(a * b for a, b in zip(row, v, strict=True))
        for row in zip(*frame, strict=True)
    ]


def translated(d, f, v):
    return [x + y for x, y in zip(d, apply(f, v), strict=True)]


def axes(cal, lag):
    _, _, unit, pts = cal
    t = unit * lag
    x = pts[1][0]
    u, v = pts[2]
    return t, x, u, v


def linear(changes, g):
    t, x, u, v = g
    return [changes[0] / t, changes[1] / x, (changes[2] - changes[1] * u / x) / v]


def infer(records, source_axes, receiver_axes, gain, odd, digits, sigma):
    y = []
    widths = []
    for i, row in enumerate(records):
        ss = [gain / pulse.raw(r, digits) for r in row["scalar"]]
        s = ss[0]
        t, x, u, v = source_axes
        zz = linear(
            [
                (ss[1] - s + t * t) / 2,
                (s - ss[2] + x * x) / 2,
                (s - ss[3] + u * u + v * v) / 2,
            ],
            source_axes,
        )
        zz.append(pulse.raw(row["sender_odd"], digits) / gain * s**2 / 2)
        if i == 0:
            # The four detector derivatives give three components of
            # the last column by differences. Recover the last by pairing.
            if 0 in abs(zz[3]):
                raise ValueError("normal reference degenerate")
            w = [
                pulse.raw(r, digits) / odd * b**2 / 2
                for r, b in zip(row["receiver_odd"], ss, strict=True)
            ]
            n = linear([w[0] - w[1], w[2] - w[0], w[3] - w[0]], source_axes)
            n.append((eta(zz[:3], n) - w[0]) / zz[3])
            assert all(0 in q.imag for q in n)
            normal = [q.real for q in n]
        assert 0 in (eta(zz, zz) + s).real and 0 in (eta(zz, zz) + s).imag
        y.append([q.real for q in zz])
        widths.append([-q.imag for q in zz])
    block = [linear([p[i] - y[0][i] for p in y[1:]], receiver_axes) for i in range(4)]
    f = [*map(list, zip(*block, strict=True)), normal]
    for i, a in enumerate(f):
        for j, b in enumerate(f):
            assert int(i == j) * SIGNS[i] in eta(a, b)
    assert f[0][0] > 0
    # Independent estimate with no advancing receiver clock.
    drift = [(x - int(i == 0) * (1 - sigma)) / sigma for i, x in enumerate(widths[0])]
    for w in widths:
        for i, x in enumerate(w):
            assert 0 in x - (int(i == 0) * (1 - sigma) + sigma * f[0][i])
    return y[0], f, drift


def show(cal, lag, d, f, drift):
    elapsed = cal[2] * lag
    u = f[0]
    p = iv.sqrt(pulse.dot(u[1:], u[1:]))
    return {
        "one_local_lag": box(elapsed),
        "proper_interval_per_write": box(cal[2]),
        "other_mark_at": list(map(box, d)),
        "columns": [list(map(box, a)) for a in f],
        "width_estimate_of_first_column": list(map(box, drift)),
        "velocity": [box(x / u[0]) for x in u[1:]],
        "speed": box(p / u[0]),
        "axial_frequency_ratios": [box(u[0] - p), box(u[0] + p)],
    }


def both(data, received):
    assert received["anchor"] == digest(HERE / "plane_source.json")
    digits = data["digits"]
    labs = data["homes"]
    for h in labs:
        for q in ("zero", "delayed", "links"):
            assert labs[h]["pilots"][q] == received["local"][h]["pilots"][q]
        for odd in received["local"][h]["mixed"]:
            assert not miss(pulse.raw(odd, digits), 0)
    c = {h: pulse.calibrate(received["local"][h], digits) for h in labs}
    assert received["marks"]["L"] == labs["L"]["mark"]
    lags = {h: received["local"][h]["pilots"]["lag"] for h in labs}
    local = {h: axes(c[h], lags[h]) for h in labs}
    sigma = iv.mpf(1) / received["source_width_complement"]
    frames = {}
    info = {}
    for a, b in [("L", "R"), ("R", "L")]:
        d, f, drift = infer(
            received["cross"][a], local[a], local[b], *c[b][:2], digits, sigma
        )
        frames[a] = (d, f)
        info[a] = show(c[a], lags[a], d, f, drift)
    for a, b in [("L", "R"), ("R", "L")]:
        d, f = frames[a]
        e, g = frames[b]
        assert all(0 in q for q in translated(d, f, e))
        for j, col in enumerate(g):
            assert all(int(i == j) in q for i, q in enumerate(apply(f, col)))
    return c, frames, info, sigma


def directed(data, received, c, frames, sigma):
    u = frames["L"][1][0]
    gain = c["R"][0]
    lag = c["R"][2] * received["local"]["R"]["pilots"]["lag"]
    rho = iv.mpf(4) / 5
    slopes = []
    for j, row in enumerate(received["directed"]):
        a, b = [gain / pulse.raw(z, data["digits"]) for z in row]
        value = (b - a).imag / (2 * lag) - sigma
        predicted = u[0] + (-1) ** j * rho * u[1 + j // 2]
        assert 0 in value - predicted
        assert 1 not in value
        slopes.append(value)
    velocity = [
        (a - b) / (rho * (a + b))
        for a, b in zip(slopes[::2], slopes[1::2], strict=True)
    ]
    return {"slopes": list(map(box, slopes)), "velocity": list(map(box, velocity))}


def packet(cal, observed, digits, sigma):
    gain, odd, _, points = cal
    x, b, alpha, t, _v, c, _delta = pulse.decode(
        points, gain, odd, observed[:4], digits
    )
    return [-t, *x], [alpha - sigma, *b], c


def predict(cal, launch, envelope, coefficient, wait, sigma):
    gain, odd, _, points = cal
    out = []
    for x, y in points[:5]:
        z = [
            iv.mpc(p - q, -h - int(i == 0) * sigma)
            for i, (p, q, h) in enumerate(
                zip([wait, x, y, 0], launch, envelope, strict=True)
            )
        ]
        s = -eta(z, z)
        out.append([gain / (coefficient * s), -2 * z[3] * odd / (coefficient * s * s)])
    return out


def miss(a, b):
    return 0 not in (a - b).real or 0 not in (a - b).imag


def track(a, p, t):
    return [x + (t - a[0]) * y / p[0] for x, y in zip(a[1:], p[1:], strict=True)]


def score(data, received, c, frames, sigma):
    labs = data["homes"]
    digits = data["digits"]
    d, f = frames["R"]
    result = []
    for ix, batch in received["held"].items():
        launch, env, coeff = packet(c["L"], labs["L"]["cases"][int(ix)], digits, sigma)
        a = translated(d, f, launch)
        p = apply(f, env)
        assert p[0] > 0 and eta(p, p) > 0
        # R decodes once, independently of the L forecast.
        first, own, own_coeff = packet(c["R"], batch[0], digits, sigma)
        assert not miss(coeff, own_coeff)
        assert all(0 in q for q in [*pulse.sub(a, first), *pulse.sub(p, own)])
        # Naive boost of the already smoothed transition for comparison.
        wrong = apply(f, [env[0] + sigma, *env[1:]])
        wrong[0] -= sigma
        bad = 0
        clock_bad = 0
        branch_bad = 0
        held = 0
        path = []
        for mark, table in zip(received["held_marks"], batch, strict=True):
            wait = c["R"][2] * (mark - received["marks"]["R"])
            expected = predict(c["R"], a, p, coeff, wait, sigma)
            ctrl = predict(c["R"], a, wrong, coeff, wait, sigma)
            zero_origin = predict(c["R"], [a[0] - d[0], *a[1:]], p, coeff, wait, sigma)
            clock_bad += sum(
                miss(pulse.raw(z, digits), pred)
                for row, guess in zip(table, zero_origin, strict=True)
                for z, pred in zip(row, guess, strict=True)
            )
            branch_bad += sum(
                miss(pulse.raw(row[1], digits), -pred[1])
                for row, pred in zip(table, expected, strict=True)
            )
            for q, u, v in zip(table, expected, ctrl, strict=True):
                for z, truth, alt in zip(q, u, v, strict=True):
                    r = pulse.raw(z, digits)
                    assert not miss(truth, r)
                    held += 1
                    bad += int(miss(alt, r))
            centre = track(a, p, wait)
            assert all(0 in q for q in pulse.sub(centre, track(first, own, wait)))
            mapped = translated(*frames["L"], [wait, *centre])
            assert all(
                0 in q for q in pulse.sub(mapped[1:], track(launch, env, mapped[0]))
            )
            path.append(
                {
                    "R_mark": mark,
                    "R_centre": list(map(box, centre)),
                    "L_event": list(map(box, mapped)),
                }
            )
        result.append(
            {
                "launch": int(ix),
                "predicted_complex": held,
                "wrong_smearing_rejected": bad,
                "zero_temporal_origin_rejected": clock_bad,
                "flipped_normal_rejected_odd": branch_bad,
                "R_velocity": [box(z / p[0]) for z in p[1:]],
                "R_measured_velocity": [box(z / (p[0] + sigma)) for z in p[1:]],
                "matched_events": path,
            }
        )
    return result


def make():
    original = read("plane_source")
    received = read("plane_frame_source")
    cal, frames, facts, sigma = both(original, received)
    return {
        "pulse_sha256": received["anchor"],
        "comparison_sha256": digest(HERE / "plane_frame_source.json"),
        "recovered": facts,
        "directed": directed(original, received, cal, frames, sigma),
        "held_out": score(original, received, cal, frames, sigma),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))

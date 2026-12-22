"""Compare delay and local amplitude ratios on the five-trip settlement."""

import json
from pathlib import Path
import numpy as np
from . import geometry, receive, series, transit

D = 51
AGE = np.arange(14, 35)


def ratio(rate, close, delay=D, sigma=4, ages=AGE):
    k = np.exp(-0.5 * (np.arange(-12, 13) / sigma) ** 2)
    g = np.convolve(close, k / k.sum(), mode="valid")
    first = g[ages - 13]
    second = g[ages + delay - 13]
    z = (first**2 - second**2) / (first**2 + second**2)
    if rate is None:
        return np.log(second / first), 0
    hit = transit.mark(rate)
    if hit is None:
        raise ValueError("no arrival")
    age = hit[0] - 0.5 + hit[1]
    return -np.arctanh(z * np.cos(age * np.pi / D)), float(age)


def measure(log, tape):
    g = geometry.chart(log["faces"])
    home, a, b = log["faces"][0]
    d = g.xyz[a] - g.xyz[b]
    d /= np.linalg.norm(d)
    reflected = g.xyz - 2 * (g.xyz @ d)[:, None] * d
    other = (reflected @ g.xyz.T).argmax(1)
    np.testing.assert_allclose(reflected, g.xyz[other], atol=1e-10)
    if other[home] != home:
        raise ValueError("wrong axis")
    data = tape["rate"][series.OFFSET :]
    p, q = data[:, :, 1], data[:, :, 2]
    reference, _ = ratio(None, q[:, home])
    uniform = np.sqrt(g.area / g.area.sum())
    full = p @ uniform
    opening = data[:, :, 0] @ uniform
    j = AGE + D
    log_ratio = np.log(-(full[j - 1] + full[j]) / (2 * opening[j]))
    stations = []
    for i, h in enumerate(other):
        if i == home or i > h:
            continue
        r = (p[:, i] + p[:, h]) / 2
        # Use the received first crest for the range window, never the chart angle.
        hit = transit.mark(r)
        if hit is None or hit[0] - 0.5 + hit[1] > 9:
            continue
        y = (q[:, i] + q[:, h]) / 2
        hand, age = ratio(r, y)
        uncompensated = ratio(None, y)[0]
        raw = ratio(p[:, i], q[:, i])[0]
        separate = next(
            (u for u, face in enumerate(log["faces"]) if i in face and h in face), None
        )
        stations.append(
            dict(
                corners=[i, int(h)],
                age=age,
                own_home=separate,
                phase=hand.tolist(),
                raw=raw.tolist(),
                no_angle=uncompensated.tolist(),
            )
        )

    def stats(key):
        values = np.array([s[key] for s in stations])
        e = values - reference
        return dict(
            rms=float(np.sqrt(np.mean(e**2))),
            worst=float(np.max(abs(e))),
            nonincreasing=int(np.count_nonzero(np.diff(values, axis=1) <= 0)),
            duration_range=[
                float(f(values[:, -1] - values[:, 0])) for f in [np.min, np.max]
            ],
        )

    return dict(
        stations=stations,
        source=reference.tolist(),
        uniform=log_ratio.tolist(),
        rms_source_uniform=float(np.sqrt(np.mean((log_ratio - reference) ** 2))),
        readings={key: stats(key) for key in ["phase", "raw", "no_angle"]},
    )


def trips(log, tape):
    # Both sites can form their own phase at that write, including commit 195.
    a, b = log["faces"][0][1:]
    c, d = log["faces"][15][:2]
    bundle = tape["rate"]
    send = np.flatnonzero(bundle[:, a, 3])
    outgoing = series.Listen("rx", series.radar.TRIGGER)
    incoming = series.Listen("tx", series.radar.RETURN)
    for frame in bundle:
        outgoing.accept(frame[c, 1] - frame[d, 1])
        incoming.accept(frame[a, 1] - frame[b, 1])
    turn = np.asarray(outgoing.crossings)
    back = np.asarray(incoming.crossings)
    if not np.array_equal(turn, np.flatnonzero(bundle[:, c, 3])) or not (
        len(send) == len(back) == len(turn) == 5
    ):
        raise ValueError("unmatched reply")

    def local(i, j, t):
        avg = (bundle[series.OFFSET :, i] + bundle[series.OFFSET :, j]) / 2
        return ratio(avg[:, 1], avg[:, 2], ages=t - series.OFFSET - D - 12)

    e, t0 = local(a, b, send)
    m, t1 = local(c, d, turn)
    r, _ = local(a, b, back)
    launch = np.r_[e, m]
    target = np.r_[m, r]

    def prediction(chi):
        y = np.exp(launch)
        shift = np.tan(chi / 2)
        ds = np.log((y + shift) / (1 - shift * y)) - target
        flat = launch + chi - target
        return dict(
            angle=float(chi),
            ds=ds.tolist(),
            flat=flat.tolist(),
            ds_rms=float(np.sqrt(np.mean(ds**2))),
            flat_rms=float(np.sqrt(np.mean(flat**2))),
        )

    return dict(
        home_age=t0,
        relay_age=t1,
        emit=e.tolist(),
        receive=m.tolist(),
        back=r.tolist(),
        radial=prediction((t1 - t0) * np.pi / D),
        first_leg=prediction((turn[0] - send[0]) * np.pi / D),
    )


def run():
    log, tape, h = receive.load("series")
    relay = receive.load("series", 15)[2]
    if h["active_sha256"] != relay["active_sha256"]:
        raise ValueError("different histories")
    return dict(home=h, relay=relay, trips=trips(log, tape), **measure(log, tape))


if __name__ == "__main__":
    r = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(r, indent=2, allow_nan=False) + "\n"
    )
    print(len(r["stations"]), r["readings"], r["rms_source_uniform"])
    for s in r["stations"]:
        if s["own_home"] is not None:
            print(s["corners"], s["own_home"], s["age"], s["phase"][-1] - s["phase"][0])

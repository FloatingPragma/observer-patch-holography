"""Check the scalar gain condition with a second local clock reading."""

import json
from pathlib import Path
import numpy as np
from .. import candidate, observer, versions
from . import chords, geometry, hand, neighbours, receive, response, series

AGES = np.arange(77, 100)
SELECT = [0, -1, 8]


def profiles(optical, gain):
    frame = np.column_stack([np.cos(optical), np.sin(optical)])
    coeff = np.linalg.solve(frame[[0, -1]], gain[[0, -1]])
    pred = frame @ coeff
    error = (gain - pred)[1:-1]
    quadratic = 1 - (optical - np.pi / 2) ** 2 / 2

    def direct(shape):
        normalized = shape / shape[87 - AGES[0]]
        return float(np.sqrt(np.mean((gain - normalized)[1:-1] ** 2)))

    return dict(
        against_one=direct(np.ones_like(optical)),
        against_sine=direct(np.sin(optical)),
        against_quadratic=direct(quadratic),
        gain=gain.tolist(),
        predicted=pred.tolist(),
        curvature=float(coeff @ coeff),
        rms=float(np.sqrt(np.mean(error**2))),
        worst=float(np.max(abs(error))),
    )


def analyze(log, tape, home, relay):
    if home["active_sha256"] != relay["active_sha256"]:
        raise ValueError("different records")
    data = response.read(log, tape, series.OFFSET)
    bundle = tape["rate"][series.OFFSET :]
    source, a, b = log["faces"][0]
    avg = (bundle[:, a] + bundle[:, b]) / 2
    L, _ = neighbours.ratio(avg[:, 1], avg[:, 2], ages=AGES - neighbours.D - 12)
    eta = 2 * np.arctan(np.exp(L))
    xyz = geometry.chart(log["faces"]).xyz
    axes = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])
    idx = np.argmax(axes @ xyz.T, axis=1)
    args = (data, xyz[idx], L[SELECT])
    base = chords.compare(*args)
    positive = chords.compare(*args, positive=True)
    swap = chords.compare(*args, first="close", second="rate")
    muted = chords.compare(*args, slope=False)
    measured = {}
    for width in [4, 3.5, 3]:
        t, _, rate = hand.local(bundle[:, source, 2], sigma=width)
        g = rate[87 - t[0]] / rate[AGES - t[0]]
        if np.min(g) <= 0:
            raise ValueError("nonpositive gain")
        scale = np.repeat(g[SELECT], [4, 2, 2])

        def evaluate(row):
            return chords.audit(
                np.asarray(row["inverse_real"]) / np.outer(scale, scale)
            )

        measured[str(width)] = dict(
            **profiles(eta, g),
            forward=evaluate(base),
            positive=evaluate(positive),
            swap=evaluate(swap),
            no_slope=evaluate(muted),
        )
    return dict(
        home=home,
        relay=relay,
        eta=eta.tolist(),
        corners=idx.tolist(),
        measured=measured,
        constant=profiles(eta, np.ones(len(eta))),
        sine=profiles(eta, np.sin(eta)),
        forward=base,
        positive=positive,
        swap=swap,
        no_slope=muted,
    )


def run():
    log, tape, h = receive.load("series")
    yield analyze(log, tape, h, receive.load("series", 15)[2])
    for seed in [9804, 13804]:
        log, tape, book = candidate.simulate(3, seed, meter=series.Series())
        versions.audit(log, tape, book)
        info, received, _, home = observer.delivered(
            log, tape, book, 0, corner_bundle=True
        )
        relay = observer.delivered(log, tape, book, 15, corner_bundle=True)[3]
        yield analyze(info, received, home, relay)


if __name__ == "__main__":
    result = {}
    for seed, r in zip([4804, 9804, 13804], run(), strict=True):
        result[seed] = r
        print(
            seed,
            r["constant"]["rms"],
            r["forward"]["constant_gain"]["relative_error"],
            flush=True,
        )
        for w, m in r["measured"].items():
            v = m["forward"]
            print(
                w,
                m["rms"],
                m["worst"],
                v["curvature"],
                v["extra_pair_curvature"],
                v["relative_error"],
                m["swap"]["relative_error"],
                flush=True,
            )
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )

"""A local gradient comparison between two received marks, on neutral clocks."""

from hashlib import sha256
from pathlib import Path
import argparse
import json
import numpy as np

from ..measure import (
    Detector,
    LISTEN,
    Modes,
    SEND,
    Survey,
    fringe,
    gap,
    marker,
    receipt,
    report,
    stations,
)

HERE = Path(__file__).resolve().parent
N = 2**50
SEED = 272126
BUDGET = 2**16
ERROR = 2 * np.sqrt(np.log(2 * BUDGET / 0.01) / N) + 2e-10
PLANT = 1 + 200e-6
# First two stocks exchange. The next two stay fixed. Last is mobile across copies only.
HANDS = (([5, 4, 1, 2, 3], 3), ([4, 1, 2, 5, 3], 1))
FIXED = [3583, 3582]
SOURCE = [256, 512, 768, 1024]


def placements(s, f, k):
    x = stations(s, f)
    x = x[k:] + x[:k]
    u, v = x[:2]
    phi = np.zeros(len(s.g), dtype=int)
    phi[[u, x[-1], x[2]]] = [1, 3, -1]
    w = 3 * phi - phi[s.g].sum(axis=1)
    assert w[u] == w[v] == 0 and w.sum() == 0
    at = np.flatnonzero(w)
    assert len(at) == 7 and abs(w).sum() == 20
    assert not set([u, v, *at]) & set(FIXED + SOURCE)
    return [u, v], at.tolist(), w[at]


def read(counts, w, s):
    """The receiver sees only ordered samples, integer weights and the active charge."""
    x = 2 * np.array(counts) / N - 1
    z = x[..., 0] + 1j * x[..., 1]
    assert (abs(z) > ERROR).all() and len(w) == z.shape[1]
    e = np.arcsin(ERROR / abs(z)) @ abs(w)
    angle = np.angle(z) @ w
    a = np.unwrap(np.angle(np.exp(1j * angle)))
    assert max(abs(np.diff(a)) + e[1:] + e[:-1]) < np.pi
    duration = (a[-1] - a[0]) * 54 / s
    error = (e[-1] + e[0]) * 54 / s
    return dict(
        phase=float(a[-1] - a[0]), interval=[duration - error, duration + error]
    )


def run():
    prior = (HERE.parent / "readings.json").read_bytes()
    earlier = json.loads(prior)
    s = Survey(4)
    src = receipt(s)
    assert earlier["source"]["manifest_sha256"] == src["manifest_sha256"]
    det = Detector(s)
    send = earlier["emitter"]["crossings"]
    marks = marker(det, send, LISTEN)
    assert report(marks) == earlier["records"]
    modes = Modes(det)
    rng = np.random.default_rng(SEED)
    pulse = modes.faces[det.faces[SEND]] * modes.lam / modes.factor
    rows = []
    budget = 0
    for f, (a, b) in marks.items():
        # Read on matched copies at the arrivals and at most 32 local records apart.
        n = np.r_[np.arange(a["mark"], b["mark"], 32), b["mark"]]
        angle = n[:, None] * modes.theta
        cos, sin = np.cos(angle), np.sin(angle)
        wave = (np.sin(np.maximum(n - send, 0)[:, None] * modes.theta) - sin) * pulse
        for k, (base, step) in enumerate(HANDS):
            edge, at, w = placements(s, f, k)
            trials = {}
            for switch in [False, True]:
                word = base + ([5, 1, 2, 3] if switch else [])
                readings = []
                for site in at:
                    owners = edge + FIXED + [site] + (SOURCE if switch else [])
                    rate, d, meters = gap(det, modes, owners, word)
                    readings.append((rate, meters))
                rates = np.array([a for a, b in readings])
                # Unwrapped endpoint differences of the static gaps give a
                # separate field comparison, kept out of the counter decoder.
                assert abs(w @ rates + step / 54) < 1e-10
                if not switch:
                    reference = rates
                else:
                    shift = rates - reference
                    assert np.ptp(shift) < 1e-10 and abs(shift[0]) > 1e-6
                # The displacement depends only on the active seam and step.
                # Only one position order, one launch polarity.
                common = fringe(0, d, cos, sin, wave)[:, 0]
                for factor in [1, PLANT] if switch and f == 9 else [1]:
                    # The parent calls fringe(-rate, ...) for a left-minus-right gap.
                    z = common[:, None] * np.exp(-1j * factor * np.outer(n, rates))
                    if factor == 1:
                        # Compare the sparse calculation to the original positive
                        # order, positive polarity, through the first received mark.
                        early = np.arange(n[0] + 1)[:, None] * modes.theta
                        check = fringe(
                            -rates[0],
                            d,
                            np.cos(early),
                            np.sin(early),
                            -np.sin(early) * pulse,
                        )
                        assert abs(check[-1, 0] - z[0, 0]) < 1e-11
                    p = (1 + np.stack((z.real, z.imag), axis=-1)) / 2
                    counts = rng.binomial(N, np.round(p, 10))
                    budget += counts.size
                    result = read(counts, w, step)
                    lo, hi = result["interval"]
                    assert lo < factor * send < hi
                    key = "control" if factor != 1 else "loaded" if switch else "blank"
                    if factor != 1:
                        assert lo > trials["loaded"]["interval"][1]
                    trials[key] = dict(**result, counts=counts.tolist())
            rows.append(
                dict(
                    face=f,
                    edge=edge,
                    step=step,
                    places=at,
                    weights=w.tolist(),
                    raw_rate_change=shift[0],
                    trials=trials,
                )
            )
    assert budget <= BUDGET
    return report(
        dict(
            release=src["release"],
            manifest_sha256=src["manifest_sha256"],
            archive_sha256=src["archive_sha256"],
            prior_sha256=sha256(prior).hexdigest(),
            words=[w for w, s in HANDS],
            fixed=FIXED,
            source=SOURCE,
            events=marks,
            seed=SEED,
            copies=N,
            probabilities=budget,
            plant=PLANT,
            rows=rows,
        )
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    output = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if p.parse_args().verify:
        assert output == (HERE / "readings.json").read_text()
        print("Verified two neutral clocks, source switch and rate perturbation.")
    else:
        print(output, end="")

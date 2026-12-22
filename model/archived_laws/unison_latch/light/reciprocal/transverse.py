"""Can a pair of loop responses at home 8 serve as an area meter?

Retrospective comparison of the 16 settled seats deliveries. Use the four
real loop readings at each corner of 8 on active writes one and two. Flip
offer pairs 63 and 61 separately relative to no flips. The area spanned by
the two difference vectors in detector units is sqrt(det Gram). Flip 7
as an off-face control. These are matched experiments with common noise.

The entire first loop panel is unchanged across preparations for each
choice of flips. Every fixed estimator using that panel alone therefore
has zero preparation slope here. Area.lean's class_mean_iff needs a
single-minus-vacancy mean difference log(3)/(2 eta) for positive eta.
On write two the raw area changes. Test if ordinary exchange predicts
the paired loop differences without using either loop panel as input.
Only when translating those differences to the vacancy Gram matrix
do we supply the corresponding single readings to set the baseline.

Shared opening offers give the same initial links and force. In each
block the gain kick is central. Over the first drift the relative phase
is i*delta_gain/9 or -i*delta_gain/6 in the exponent. Oriented products
sum these exponents and matched additive noise cancels in the difference.
Consequently a change in response area can arise even on a fixed screen.
The Euclidean norm of detector outputs has no established conversion to
a transverse area at fixed physical volume. This tests that specific
proxy and leaves other geometric readings open.
"""

import json
from pathlib import Path

import numpy as np

from ....chime import ports
from ....unison_loom import reader
from ....unison_reply import front, packet
from ..refinement import ordinary, read
from ..windows import phase
from . import seats

OUT = Path(__file__).with_suffix(".json")
BASE = (0, 0, 0)
FLIPS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def gram(panel, corners):
    """Local response to separate reversals of 63 and 61."""
    x = np.stack(
        [(panel[f] - panel[BASE])[corners].ravel() for f in (FLIPS[0], FLIPS[2])]
    )
    g = x @ x.T
    return dict(gram=g.tolist(), area=float(np.sqrt(np.linalg.det(g))))


def traces(rates):
    return rates[..., ::2] + 1j * rates[..., 1::2]


def forecast(mesh, lo, hi, gain, change):
    """Write-two differences from first offers and first contact words only."""
    x, z = (lo + hi) / 2, (lo - hi) / 2
    turns = z * np.sqrt((1 + 1 / (x * x + z * z)) / 3)
    links = reader.pulses(ports.H[mesh.port], turns)
    u, _ = ordinary.step(mesh, (links, np.zeros_like(links)), gain)
    ref = traces(reader.loops_and_gradient(mesh, u)[0])
    a = phase.incidence(mesh)
    beta = a @ change
    direct = a[:, seats.EDGES] @ change[list(seats.EDGES)]

    def shifted(b):
        return ref * np.expm1(b[:, None] * np.array([1j / 9, -1j / 6]))

    return beta, dict(
        full=shifted(beta),
        reversed=shifted(-beta),
        direct_only=shifted(direct),
        unchanged=np.zeros_like(ref),
    )


def report():
    records = dict(seats.load())
    info = records[seats.ARMS[0]][0]
    mesh = reader.layout(info)
    corners = info["faces"][8]
    rows, errors, panels, predicted = [], {}, [], {}
    for w in (0, 1):
        groups = [
            {k[1:]: t["rate"][w] for k, (_, t, _) in records.items() if k[0] == v}
            for v in (0, 1)
        ]
        panels.append(groups)

    def gain(key):
        i, t, _ = records[key]
        return front._gains(mesh, read.words(i)[:1], t["lab"][:1])[0]

    for f in panels[0][0]:
        single, vacancy = (0, *f), (1, *f)
        t = records[single][1]
        g = gain(single)
        change = gain(vacancy) - g
        beta, predictions = forecast(mesh, t["lo"][0], t["hi"][0], g, change)
        np.testing.assert_array_equal(panels[0][0][f], panels[0][1][f])
        delta = traces(panels[1][1][f] - panels[1][0][f])
        for name, expected in predictions.items():
            errors.setdefault(name, []).append(abs(delta - expected))
        shift = predictions["full"]
        predicted[f] = panels[1][0][f] + np.column_stack(
            [shift[:, 0].real, shift[:, 0].imag, shift[:, 1].real, shift[:, 1].imag]
        )
        rows.append(
            dict(
                flips=list(f),
                gain_changes={str(e): int(change[e]) for e in np.flatnonzero(change)},
                oriented_sum_at_8=beta[corners].tolist(),
                max_error=float(errors["full"][-1].max()),
            )
        )

    def summarize(err):
        x = np.stack(err)
        return dict(
            max_by_block=x.max(axis=(0, 1)).tolist(),
            max_at_8=float(x[:, corners].max()),
            misses=int(np.count_nonzero(x.max(axis=2) > 1e-10)),
        )

    def meter(groups):
        s, v = (gram(p, corners) for p in groups)
        return dict(single=s, vacancy=v, ratio=v["area"] / s["area"])

    first = panels[0][0]
    return dict(
        receipt=packet.digest(seats.BOOK),
        home=8,
        corners=corners,
        flip_order=list(seats.EDGES),
        first_changed_vertices=[
            np.flatnonzero(abs(first[f] - first[BASE]).max(axis=1) > 1e-10).tolist()
            for f in FLIPS
        ],
        first_equal_pairs=len(rows),
        response=[meter(groups) for groups in panels],
        second_pairs=rows,
        second_vertices=len(rows) * mesh.corners,
        second_errors={name: summarize(err) for name, err in errors.items()},
        second_vacancy_given_single=gram(predicted, corners),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")

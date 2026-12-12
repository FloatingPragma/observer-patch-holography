"""Independent source and receiver bookings on the stationary c5 blank."""

import argparse
import json
from pathlib import Path

import numpy as np
from . import beam as b
from . import response as m

HERE = Path(__file__).parent
LEADS = (0, 160, 352)
NAMES = ("single_+1", "pair_3", "pair_4", "same_work")
R, T, H, D = b.R, b.T, b.H, m.CHOICES


def run():
    i, j = np.mgrid[-3 * R : 3 * R + 1, -R : R + 1]
    mask = abs(2 * i + j - R) < 3 * R
    points = np.stack([i[mask], j[mask]], axis=1)
    index = {tuple(p): k for k, p in enumerate(points)}
    sites, psi = m.a.gate.packet()
    weights = m.centre_weights(sites, psi)
    markers = np.array([[index[tuple(x + [r, 0])] for x in sites] for r in m.a.RADII])
    end = index[0, R]
    centre = index[R // 2, 0]
    wt, wa = b.weight(points)
    tape = json.loads((b.parent.HERE.parent / "beam/readings.json").read_text())
    ref = next(t for t in tape["4"]["runs"][0]["rows"] if t["width"] == b.WIDTH)
    arrival = ref["arrival"]
    filt = (1 - (2 * np.arange(b.WIDTH + 1) / b.WIDTH - 1) ** 2) ** 6
    y = np.convolve(b.plane()[:, 2 * R], filt)[: T + 1] ** 2
    y /= y.sum()
    n = np.arange(T + 1)
    np.testing.assert_allclose(y @ n, arrival, atol=1e-12, rtol=0)
    one = np.zeros((3, 3))
    one[1, 1] = 1.0
    last = T + max(LEADS)
    assert last + np.max(abs(points)) < b.parent.t.f.PERIOD
    g = b.parent.t.f.lens.history(b.first(one), last, points)
    out = {}
    for name in NAMES:
        p = m.PROGRAMS[name]
        hand, current, _ = m.change(g, 0.0, p)
        loss = -m.C * hand.cumsum(axis=0) / (H * D**2)
        light = current.cumsum(axis=0) / D
        cases = []
        for lead in LEADS:
            A = T + 1 + lead
            B = (T + 1) * len(points)
            response = light[n + lead]
            paired = (wt * response).sum()
            turn = (wa * response).sum()
            at_end = loss[n + lead, end]
            # Read the hand between launch and each possible arrival at B.
            clock = y @ np.r_[0.0, at_end[:-1].cumsum()]
            mid = loss[n + lead, centre]
            release = -H * (loss[lead, markers] @ weights) / m.C
            cases.append(
                dict(
                    lead=lead,
                    source_slots=A,
                    receiver_slots=B,
                    paired=paired,
                    bearing=turn,
                    hand=clock,
                    endpoint=paired - clock,
                    clock_at_launch=[at_end[0], mid[0]],
                    clock_at_160=[at_end[160], mid[160]],
                    release=release.tolist(),
                    per_pair=[(paired - clock) / (A * B), turn / (A * B)],
                )
            )
        out[name] = cases
    return dict(
        launch=0,
        end=T,
        radius=R,
        width=b.WIDTH,
        arrival=arrival,
        ranges=m.a.RADII.tolist(),
        runs=out,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = run()
    if args.verify:
        m.verify(result, json.loads((HERE / "independent.json").read_text()))
        print("Verified the two independent draws.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))

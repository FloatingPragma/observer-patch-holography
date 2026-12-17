"""Matched switches and a signed electric comparison on the outward ten."""

import json
from hashlib import sha256

import numpy as np

from ..row_04 import wait_clock
from . import outward as o


def calibrate():
    (field, rates), _ = wait_clock.read()
    assert field == 0
    g, d, idle = wait_clock.decode(*rates)
    return g, 2 * d / 9, idle


def moments(x, guide, frame, hit, masks):
    """Independent sharp answers and compatible odd/tag-union answers."""
    e = guide.data[3][:, :9]
    p = (abs(x.reshape(-1, 5)) ** 2).sum(1)
    square = p @ (e**2)
    projections = [(x - swap @ x) / 2 for swap, _ in guide.gates]
    odd = np.array([np.linalg.norm(y) ** 2 for y in projections])

    def tagged(y):
        return np.array(
            [np.linalg.norm(y.reshape(-1, 5)[s] @ frame[hit].T) ** 2 for s in masks]
        )

    return square, odd, tagged(x), tagged(projections[8]).sum(), p @ (e[:, 8] == -1)


def trial(guide, frame, hit, layers, arm, companion, ref, clock):
    g, chi, idle = clock
    phase = ref[arm]["duration_and_phase"][1]
    x, _ = o.c.profile.line(
        guide, {"unit": ref["unit"], arm: {"phase": phase}}, arm, companion
    )
    masks = o.orders(guide.data[0], companion)
    flip = np.repeat(np.where(guide.data[3][:, 8] == -1, -1, 1), 5)
    delta = 1 - o.c.guide.v5.Q[companion] ** 2

    def read(v):
        return moments(v, guide, frame, hit, masks)

    start = read(x)[0]
    rows = {}
    for kind in ("parked", "free", "flip"):
        v = x
        net = np.zeros(9)
        for i in range(7):
            layer = layers[i % 4]
            if kind == "parked":
                layer = tuple(k for k in layer if k != 8)
            if i == 6 and kind == "flip":
                v = v * flip
            u0, a0, b0, t0, _ = read(v)
            v = guide.layer(layer) @ v
            u1, a1, b1, t1, pos = read(v)
            # Each term uses separately stopped copies. Idle contacts do not switch.
            inc = np.zeros(9)
            for k in layer:
                inc[k] = 2 * g * (a0[k] - a1[k]) + (1 - idle) * chi * (u0[k] - u1[k])
            net += inc
            np.testing.assert_allclose(
                net, idle * chi * (u1 - start), atol=2e-12, rtol=0
            )
            if i not in (2, 6):
                continue
            if kind == "flip" and i == 2:
                continue
            if 8 in layer:
                np.testing.assert_allclose(
                    2 * g * (t0 - t1), chi * delta * (b1[1] - b0[1]), atol=2e-12, rtol=0
                )
            tagged = idle * chi * delta * (b1[1] - b0[1])
            rows[f"{kind}_{i + 1}"] = o.c.profile.record(
                [
                    u0[8],
                    u1[8],
                    a0[8],
                    a1[8],
                    b0[1],
                    b1[1],
                    t0,
                    t1,
                    pos,
                    inc[8],
                    tagged,
                    net[8],
                    net.sum(),
                ]
            )
    return rows


def report():
    ref = json.loads((o.c.profile.HERE / "profile.json").read_bytes())
    layers = o.schedule()
    assert ref["manifest"] == o.c.guide.stream.PIN == wait_clock.wave.stream.PIN
    assert ref["guide_sha256"] == sha256(o.c.profile.ARCHIVE.read_bytes()).hexdigest()
    guide = o.c.profile.source.guide(False)
    frame = o.c.embedding(guide)
    _, hit = o.c.certificate()
    clock = calibrate()
    return {
        "manifest": ref["manifest"],
        "guide_sha256": ref["guide_sha256"],
        "homes": o.c.guide.PATH,
        "layers": layers,
        "unit": o.UNIT,
        "g_chi_lambda": o.c.profile.record(clock),
        "columns": [
            "square_before",
            "square_after",
            "odd_before",
            "odd_after",
            "outside_before",
            "outside_after",
            "tag_odd_before",
            "tag_odd_after",
            "positive_after",
            "visit",
            "tag_visit",
            "net_link",
            "net_all",
        ],
        **{
            arm: trial(guide, frame, hit, layers, arm, c, ref, clock)
            for arm, c in (("N", 4), ("P", 5))
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))

"""Read a retained colour phase, its recoil and a marked light signal."""

import argparse
import json
from pathlib import Path
import numpy as np
from science.gateway_clock import gateway as gate
from .. import optics as t

HERE = Path(__file__).parent
V = t.f.V
H = gate.H
C = t.f.C


def vs(sites, harmonic=0):
    B, _ = t.m.features(sites, harmonic=harmonic)
    return (B * B).sum(axis=1)


def coefficients(w=4, choices=3, hand=H):
    change = V ** (w * w) * w * w * t.m.coefficient() / (2 * gate.KAPPA**2)
    light = t.coefficient(w) * np.cos(hand)
    clock = change * np.sin(hand) * np.cos(hand) / (choices * hand)
    return dict(
        clock=clock,
        light=light,
        ratio=clock / light,
        spatial=light - clock,
        inward=C * C * clock,
    )


def marker(r, sites, psi, mu, harmonic=0, choices=3):
    local = vs(sites + [r, 0], harmonic)
    response = gate.gain(local, V, choices)
    x0, dx = gate.drift(sites, psi, response)
    assert np.max(abs(x0)) < 1e-12
    motion = gate.incoming(sites, psi, response.imag)
    np.testing.assert_allclose(dx, motion, atol=8e-16, rtol=0)
    norm = coefficients(choices=choices)["clock"]
    return dict(
        r=r,
        profile=harmonic,
        choices=choices,
        release=dx.tolist(),
        phase_prediction=motion.tolist(),
        relative_to_kick=-dx[0] * r * r / (mu * H * norm),
        scaled_inward=-dx[0] * r * r,
        transverse=dx[1] * r * r,
    )


def joint(run):
    r, slots = run["r"], run["slots"]
    v = vs([[r, -r], [0, r], [r // 2, 0]])
    slope = gate.gain(v, V).imag / H
    np.testing.assert_allclose(slope[0], slope[1], rtol=1e-10)
    flights = []
    for trial in run["rows"]:
        time = trial["delay"] * np.cos(H)
        angle = trial["angle"] * np.cos(H)
        hand = time - slope[1] * trial["arrival"]
        flights.append(
            dict(
                width=trial["width"],
                paired=time,
                endpoint=hand,
                bearing=angle,
                per_draw=[hand / slots, angle / slots],
            )
        )
    clocks = []
    for u in (0.0, *v):
        clocks.append([gate.record(u, V, n, slots) for n in (1, 20, 80, 160, 320)])
    return dict(
        radius=r,
        slots=slots,
        variance=v.tolist(),
        clock_loss=slope.tolist(),
        clock_end_to_mid=slope[2] - slope[1],
        timing=flights,
        stopped=clocks,
    )


def run():
    beam = json.loads((HERE.parent / "beam/readings.json").read_text())
    source = json.loads((HERE.parent.parent / "standing/readings.json").read_text())
    sites, psi = gate.packet()
    mu = gate.recoil(sites, psi)
    predicted = coefficients()
    return dict(
        source_work=source["total_work"],
        calibration=predicted,
        blank_mobility=mu,
        blank_speed2=1.5 * H * H,
        per_work=predicted["inward"] / source["total_work"]["radial"],
        alternatives=[
            dict(w=w, choices=d, **coefficients(w, d))
            for w, d in [(1, 3), (3, 3), (4, 1), (4, 2)]
        ],
        marker=[
            marker(r, sites, psi, mu) for r in (16, 20, 24, 28, 32, 40, 48, 56, 64)
        ],
        sensitivity=[marker(32, sites, psi, mu, harmonic=val) for val in (-1, 1, 2)]
        + [marker(32, sites, psi, mu, choices=1)],
        optical=[joint(k) for k in beam["4"]["runs"]],
    )


def compare(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            compare(x[k], y[k])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            compare(a, b)
    else:
        np.testing.assert_allclose(x, y, rtol=2e-8, atol=1e-14)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = run()
    if args.verify:
        compare(data, json.loads((HERE / "readings.json").read_text()))
        print("Verified the hand, releases and four beam apertures.")
    else:
        print(json.dumps(data, indent=2, allow_nan=False))

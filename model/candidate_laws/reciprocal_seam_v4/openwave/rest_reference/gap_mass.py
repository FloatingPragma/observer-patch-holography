"""Two neutral upper reports. Stationary gap, recoil and a moving-reference control."""

from cmath import phase
from hashlib import sha256
from itertools import combinations
import json
from math import atan, asin, cos, pi, sin, sqrt

import numpy as np

from ..calibration import inertia
from ..slice202 import guide
from ...research.free_records.box import cli

START, WIDTH, HOME = 640, 40, 18
WORDS = tuple(combinations(range(WIDTH), 2))
Z = np.array([1, -1, 1j, -1j])
STOPS = (0, 1, 2, 4, 8)
KICKS = (0, pi / 8, pi / 4, pi / 3)


def prepare(k, moving_reference):
    """k is the cell phase of the comparison, with a negative reference kick."""
    theta = -k if moving_reference else 0
    t = inertia.parameter(2, -theta / 2, True)
    # Negative momentum on the same branch conjugates the spatial momentum only.
    if theta < 0:
        t = 1 - t
    reference = np.array([inertia.study.amplitude(w, t) for w in WORDS])
    x = 0 if moving_reference else k
    pair = np.array(
        [(-1) ** a * np.exp(1j * x * (a // 2)) if b == a + 2 else 0 for a, b in WORDS]
    )
    return reference / np.linalg.norm(reference), pair / np.linalg.norm(pair)


def position(i, d=2):
    return WORDS.index((i, i + d))


def bank_readings(k, moving_reference):
    ref, pair = prepare(k, moving_reference)
    launches = ref[:, None] + Z * pair[:, None]
    norms = np.sum(abs(launches) ** 2, axis=0)
    v = np.column_stack([launches / np.sqrt(norms), pair])
    rows = []
    for m in range(max(STOPS) + 1):
        if m in STOPS:
            slots = [position(i) for i in (HOME, HOME + 1, HOME + 2)]
            bank = abs(v[slots, :4]) ** 2
            beat = (bank * norms) @ Z.conj() / 4
            if m == 0:
                initial = beat.copy()
                assert min(abs(initial)) > 0.0029
            gaps = [
                sum(abs(v[position(i, d), 4]) ** 2 for i in (HOME, HOME + 1))
                for d in (1, 2, 3)
            ]
            ratio = beat / initial
            rows.append(
                dict(
                    sweeps=m,
                    probabilities=bank.tolist(),
                    gaps=list(map(float, gaps)),
                    cross=[[float(z.real), float(z.imag)] for z in beat],
                    ratios=[[float(z.real), float(z.imag)] for z in ratio],
                )
            )
        if m < max(STOPS):
            inertia.sweep(v, WORDS, WIDTH)
    shift = initial[2] / initial[0]
    assert abs(shift - np.exp(1j * k)) < 2e-13
    if moving_reference or k == 0:
        gap = -phase(complex(*rows[1]["ratios"][0]))
        assert abs(gap - (pi - 2 * atan(0.5) - 2 * asin(cos(k / 2) / sqrt(5)))) < 2e-13
        for row in rows:
            for re, im in row["ratios"]:
                assert abs(complex(re, im) - np.exp(-1j * row["sweeps"] * gap)) < 4e-13
    else:
        gap = None
        one = np.array(rows[1]["gaps"]) / rows[0]["gaps"][1]
        lost = sin(k / 2) ** 2
        np.testing.assert_allclose(
            one, [lost / 2, 1 - lost, lost / 2], rtol=0, atol=2e-14
        )
    return dict(
        k=k,
        shift=[float(shift.real), float(shift.imag)],
        norms=norms.tolist(),
        gap=gap,
        records=rows,
    )


def read(mounted=False):
    if mounted:
        raise ValueError("This replay uses the deposited Level 202 route")
    raw = (guide.HERE / "guide.json").read_bytes()
    layout = json.loads(raw)
    identity = (guide.HERE / "receipts/level202-r13952/manifest.json").read_bytes()
    assert sha256(identity).hexdigest() == layout["manifest_sha256"] == guide.PIN
    schedule = guide.schedule(layout["source_offsets"], layout["priorities"])
    assert schedule == layout["schedule"] and schedule["first_parity"] == 0
    assert schedule["sweep_counts"] == 7 and START % 2 == 0
    base = bank_readings(0, False)
    controls = [bank_readings(k, True) for k in KICKS[1:]]
    paired = [bank_readings(k, False) for k in KICKS[1:]]
    for r in controls:
        k = phase(complex(*r["shift"]))
        e = (pi - r["gap"]) / 2
        n = (cos(e) + cos(k / 2)) / sin(e)
        assert abs(n - 2) < 2e-13
        r["predicted_stationary_gap"] = pi - 4 * atan(1 / n)
        r["inverse_curvature"] = 2 * n
        assert abs(r["predicted_stationary_gap"] - base["gap"]) < 2e-13
    return dict(
        release=json.loads(identity)["release"],
        manifest=guide.PIN,
        guide_sha256=sha256(raw).hexdigest(),
        start=START,
        holders=layout["source_offsets"][START : START + WIDTH],
        stationary=base,
        moving_reference=controls,
        moving_pair=paired,
        work_energy=None,
        rest_mass=None,
    )


if __name__ == "__main__":
    cli(read, __file__)

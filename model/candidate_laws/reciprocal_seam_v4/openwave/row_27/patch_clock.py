"""Recover a common count phase on 0–16–12 and change the source at fixed response."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..consensus import area_action as a, duration_source as d, volume_response as v
from ..row_26 import patch_charge as c

OUT = Path(__file__).with_suffix(".json")


def repeat(gate, seat):
    """Effect for the same local colour before and after the chosen visit."""
    effect = np.zeros((27, 27), complex)
    for ray in v.settings():
        h = np.kron(np.eye(3**seat), np.kron(ray, np.eye(3 ** (2 - seat))))
        t = h @ gate @ h
        effect += t.conj().T @ t / 4
    return effect


def detectors(visits):
    return [
        (repeat(g, seat), repeat(g, 1)) for g, seat in zip(visits, [2, 0], strict=True)
    ]


def records(rho, visits, effects, stall=False):
    # In every trial allocate two counts to two waits or two A visits.
    # Their common electric phase drops out within each trial.
    pulse = visits[0] @ visits[0]
    pair = [rho, pulse @ rho @ pulse.conj().T]
    rows = []
    for j in range(1, 9):
        i = j % 2
        if stall and j in (3, 4):
            continue
        rows.append(
            dict(
                lag=j,
                endpoint=0 if i else 12,
                end_mid_by_wait_visit=[
                    [a.mean(x, h) for x in pair] for h in effects[i]
                ],
            )
        )
        g = visits[i]
        pair = [g @ x @ g.conj().T for x in pair]
    return rows


def contrasts(rows):
    p = np.array([r["end_mid_by_wait_visit"] for r in rows])
    return 4 * (p[:, :, 0] - p[:, :, 1])


def fits(rows):
    x = contrasts(rows)

    def fit(z):
        a, b, c = np.diff(z[:4])
        return float((a + c) / (2 * b))

    return [fit(z) for z in [x[::2, 0], x[:4, 1], x[1::2, 0]]]


def run():
    ref = json.loads(c.OUT.read_text())
    d.check(c.run(), ref)
    visits = a.layer_matrices()
    f, _, _, _ = d.setup(visits)
    base = list(d.branches(f))
    weights = np.array(ref["reference"]["weights"])
    effects = detectors(visits)
    output = {}
    for name, w in [
        ("reference", weights),
        ("more_source", weights + 0.04 * np.array([-2, 1, 1])),
        ("same_pairs", np.array(ref["same_pairs"]["weights"])),
        ("equal_channels", c.RANKS / 26),
    ]:
        rho = sum(b * r for b, r in zip(base, w, strict=True))
        raw = records(rho, visits, effects)
        output[name] = dict(repeat=d.repeat(rho, visits[0]), readings=raw)
        if name == "reference":
            stalled = records(rho, visits, effects, True)
        if name in ("reference", "more_source"):
            output[name]["cosines_0_16_12"] = fits(raw)
    return dict(
        source=ref["source"],
        patch_charge_sha256=sha256(c.OUT.read_bytes()).hexdigest(),
        trials=output,
        wait_instead_of_BA=stalled,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))

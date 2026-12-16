"""A four-write positional response to two copies of the same signed release."""

from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np

from . import five_sites as f
from . import pair_rim as rim

OUT = Path(__file__).with_suffix(".json")
N = rim.N
DATES = (15 / 32, 17 / 32)
EARLY = 17 / 32
CASES = (
    (1 / 16, 1, 0),
    (1 / 8, 1, 0),
    (1 / 8, -1, 0),
    (1 / 8, 0, 0),
    (1 / 8, 2 / 7, 0),
    (1 / 16, 1, 6),
    (1 / 8, 1, 6),
    (1 / 32, 1, 0),
)


@cache
def response():
    """Fresh terminal measurements per input. No intermediate projection."""
    rows = []
    for a, b, c, d in product((1, 2), repeat=4):
        s = f.sector([a, b, 5, c, d])
        positions = f.location(s)
        probabilities = []
        for n in range(1, 5):
            y = s.evolve(n)
            probabilities.append(
                np.bincount(positions, weights=abs(y) ** 2, minlength=5)
            )
        rows.append(
            dict(
                colours=[a, b, c, d],
                parity=(-1) ** (a + b + c + d),
                rates=np.asarray(probabilities).tolist(),
            )
        )
    even, odd = [
        np.mean([r["rates"] for r in rows if r["parity"] == t], axis=0) for t in (1, -1)
    ]
    return rows, (even + odd) / 2, (even - odd) / 2


def slots(shift, r, axis, dates=DATES):
    """Signed angular bin probabilities, then the four-sign average.

    Draw directions with density 2 |u.nu| relative to isotropic. The parity
    bit includes sign(u.nu), so the conditional density in this integral
    is 2 * axis * cos(theta), where axis = u.e and s = m + r cos(theta).
    """
    assert r > 0 and -1 <= axis <= 1
    sky = rim.sky
    blank, signs = sky.signs(shift / N)
    appointments = []
    for m in dates:
        assert sky.EDGES[0] <= m - r and m + r <= sky.EDGES[-1]
        cut = np.clip((sky.EDGES - m) / r, -1, 1)
        prob = np.diff(cut**2) / 2
        appointments.append(float(prob @ signs) * axis)
    return float(blank), np.array(appointments)


def run(r, axis, shift, dates=DATES, early=EARLY):
    c, raw = slots(shift, r, axis, dates)
    beta = float(early * raw[0] - (1 - early) * raw[1])
    _, base, change = response()
    # The fair common launch sign makes all proper subsets uniform.
    return dict(
        radius=r,
        cosine=axis,
        shift=shift,
        blank=c,
        slot_means=raw.tolist(),
        parity=beta,
        home_rates=(base[:, 2] + beta * change[:, 2]).tolist(),
        position_shift=(beta * change[-1]).tolist(),
        fourth_mean_shift=float(beta * change[-1] @ np.arange(5)),
    )


def local_bits(shift, stop):
    """Measure each of the four taps separately. No postprocessing by parity."""
    d = rim.solo.d
    packet = rim.solo.packet(*d.source(1 / 80, ((shift, 1),)), stop)
    pair = np.zeros((2, 2, 2))
    for h, sign in enumerate((1, -1)):
        y = np.pad(-1j * sign * packet, ((1, 0), (1, 0)))
        y[0, 0] = 1
        y /= np.linalg.norm(y)
        for a, b in product((0, 1), repeat=2):
            for i, j in product(range(2), range(4)):
                x = y.copy()
                row, col = d.TAP + i + 1, d.TAP + j + 1
                x[0, :] += (-1) ** a * x[row, :]
                x[row, :] = 0
                x[:, 0] += (-1) ** (b + j // 2) * x[:, col]
                x[:, col] = 0
                pair[h, a, b] += np.vdot(x, x).real / 32
    joint = np.mean([np.outer(y.ravel(), y.ravel()) for y in pair], axis=0)
    assert abs(joint.sum() - 1) < 1e-12
    home = [r["rates"][-1][2] for r in response()[0]]
    return dict(
        shift=shift,
        stop=stop,
        pair=pair.tolist(),
        four=joint.ravel().tolist(),
        direct_home=float(joint.ravel() @ home),
    )


def load_control():
    """Same sign sensor, two different loads about the equal-branch point."""
    marks = rim.solo.d.marks
    idx, g = marks.shape(1 / 80, N)
    raw = marks.launch(idx, g, rim.sky.STOPS, marks.blank())[0]
    b = 1 / raw - 1
    rows = []
    for odds in (0.5, 2):
        load = odds / b
        c, means = marks.launch(idx, np.sqrt(load) * g, rim.sky.STOPS, marks.blank())
        # No calibration from the position reports.
        prior = rim.source(0)["E"]
        terms = []
        for m in DATES:
            x = np.clip((rim.sky.EDGES - m) * 8, -1, 1)
            terms.append(np.diff(x * x) @ (means**2) / 2)
        beta = EARLY * terms[0] - (1 - EARLY) * terms[1]
        rows.append(
            dict(
                load=load,
                blank=c,
                weighted_mean=c * load * prior,
                home_difference=beta * response()[2][-1, 2],
            )
        )
    return rows


def report():
    rows, base, gain = response()
    step = f.pk.c.waves.step
    return dict(
        scope="Calculated expectations. Clock labels, displacement delays and a fresh local handoff are supplied.",
        level=4,
        release=step.s.RELEASE,
        manifest_sha256=step.PIN,
        archive_sha256=step.DIGEST,
        path=f.PATH,
        fixed_fluxes=f.wiring()[2],
        calibration=rows,
        baseline=base.tolist(),
        parity_gain=gain.tolist(),
        labels=DATES,
        early_probability=EARLY,
        sweeps_per_unit=N,
        independent_source=[rim.source(shift) for shift in (0, 6)],
        direct_taps=[local_bits(0, j) for j in (356, 360, 364)],
        loads=load_control(),
        tests=[run(*case) for case in CASES],
        controls=dict(
            wrong_mix=run(1 / 8, 1, 6, early=0.5),
            changed_dates=run(1 / 8, 1, 6, dates=tuple(m * 1.05 for m in DATES)),
            changed_delay=run(1 / 8 / 2, 1, 6),
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")

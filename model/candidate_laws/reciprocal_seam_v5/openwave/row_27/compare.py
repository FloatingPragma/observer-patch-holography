"""One source and two local tests in the Level 202 v5 Holographic World."""

import json
from math import atan2, degrees, sqrt
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.sky import balls, sky
from ...research.holography.common.settled.skytime import clock

HERE = Path(__file__).resolve().parent
M = 1 << 18
SEED = 202612171227


def channel(word, arms, marked, sign=1):
    """Condition on AC in the fresh trial. BD bypasses all words."""
    path = tuple(
        j
        for ch in word
        for j in (1 - int(ch), 3 + int(ch))
        if (j <= 1 and "A" in arms) or (j >= 3 and "C" in arms)
    )
    turn = tuple(j for h, j in (("A", 1), ("C", 3)) if h in arms for _ in range(2))
    inverse = tuple(j for i in reversed(path) for j in (i,) * 3)
    front = sky.product(path)
    back = sky.product(sky.ROUTE) @ sky.product(turn + inverse)
    assert np.linalg.norm(sky.product(sky.ROUTE)[:2, :2]) < 1e-12
    pulse = front @ sky.product((2,) * (2 - sign))[:, 2]
    rho = np.outer(pulse, pulse.conj())
    if marked:
        rho = np.diag(np.diag(rho))
    return (back @ rho @ back.conj().T)[:2, :2]


def read(rho, axis):
    code, yes, no = sky.analysis(0, axis)
    m = sky.product(code)[:, :2]
    p = np.diag(m @ rho @ m.conj().T).real
    weights = np.maximum(0, np.array([p[yes].sum(), p[no].sum()]))
    assert abs(weights.sum() - np.trace(rho).real) < 1e-12
    return weights / weights.sum()


def sign_read(word, arm):
    # One forward traversal only. Align the second triple on the first by
    # whole transfers so both signed calibrations use the same analyzer.
    digits = tuple(map(int, word))
    if arm == "A":
        v = sky.product([1 - i for i in digits])[:, 2]
    else:
        v = sky.product([3 + i for i in digits])[:, 3]
        v = sky.product(sky.permutation([5, 4, 3, 2, 1, 0])) @ v
    code, yes, no = sky.analysis(1, "X")
    p = abs(sky.product(code) @ v) ** 2
    return float(p[0] + p[yes].sum() - p[no].sum())


def forecast(h, arms, duty):
    a = h if "A" in arms else 1.0
    c = h if "C" in arms else 1.0
    weight = 1 - duty + duty * (a * a + c * c) / 2
    z = duty * (a * a - c * c) / (2 * weight)
    y = (1 - duty + duty * a * c) / weight
    return weight, y, z, sqrt(1 - z * z)


def measure(rng, word, arms="A", duty=1.0, marked=False):
    h = sign_read(word, "A")
    assert abs(h - sign_read(word, "C")) < 1e-12
    mix = duty * channel(word, arms, marked) + (1 - duty) * channel(word, "", False)
    admitted = float(np.trace(mix).real)
    y, z = (float(read(mix, ax) @ [1, -1]) for ax in ("Y", "Z"))
    speed = sqrt(1 - z * z)
    if not marked:
        assert (
            np.max(abs(np.array([admitted, y, z, speed]) - forecast(h, arms, duty)))
            < 2e-12
        )
    # Independent receiver banks. Reuse the polar copy for the clock.
    missing = int(rng.negative_binomial(2 * M, admitted / 2))
    yes = rng.random((M, 2)) < read(mix, "Z")[0]
    pulse = abs(sky.product((0,))[0, [1, 0]]) ** 2
    assert np.max(abs(pulse - 0.5)) < 1e-13
    t = rng.random(yes.shape) < pulse[yes.astype(int)]
    count = clock.ticks(yes, t)[0]
    y_plus = int(rng.binomial(2 * M, read(mix, "Y")[0]))
    ym = y_plus / M - 1
    zm = float(yes.sum() / M - 1)
    angle = None if abs(y) < 1e-10 else degrees(atan2(z, y))
    phase = []
    for k in range(5):
        u = sky.product((0,) * k)[:2, :2]
        phase.append(round(float((u @ mix @ u.conj().T)[0, 0].real / admitted), 12))
    assert phase[0] == phase[4]
    assert (
        abs(ym - y) < 0.008
        and abs(zm - z) < 0.008
        and abs(count * sqrt(2) / M - speed) < 0.012
    )
    inverse = duty * channel(word, arms, marked, -1) + (1 - duty) * channel(
        word, "", False, -1
    )
    same = float(read(inverse, "Y")[1])
    assert (
        abs(same - (1 + y) / 2) < 1e-12
        and abs(read(inverse, "Z")[0] - (1 + z) / 2) < 1e-12
    )
    return {
        "opposite_correct": same,
        "opposite_hits": int(rng.binomial(2 * M, same)),
        "word": word,
        "arms": arms,
        "fraction": duty,
        "marked": marked,
        "swap_mean": h,
        "arrival_per_primary": admitted / 2,
        "Y": y,
        "Z": z,
        "turn_deg": angle,
        "rate": speed,
        "D_phase": phase,
        "missed_before_2M": missing,
        "Z_plus": int(yes.sum()),
        "Y_plus": y_plus,
        "ticks": count,
        "sample_turn_deg": degrees(atan2(zm, ym)) if angle is not None else None,
        "relative_to_analytic_centre": count * sqrt(2) / M,
        "ticks_per_primary": count / (2 * M + missing),
    }


def run():
    raw = sky.registration()
    sky.pulse_checks()
    rng = np.random.default_rng(SEED)
    rows = [measure(rng, "01", arms) for arms in ("", "A", "C", "AC")]
    rows += [measure(rng, "01", "A", 0.25), measure(rng, "01", "A", 1.0, True)]
    rows += [measure(rng, w) for w in balls.WORDS if w != "01"]
    # Same number of each type of active comparison, independently of order.
    rows += [measure(rng, w) for w in ("0011", "1010", "0101")]
    # Independent accepted-copy banks. Admission is the same for either phase.
    for row in rows:
        extra = rng.negative_binomial(2 * M, row["arrival_per_primary"], 2).tolist()
        row["misses_Y_and_reversed_Y"] = extra
    for row in rows:
        p = min(1.0, (1 + row["swap_mean"]) / 2)
        row["swap_plus_trials_A_C"] = rng.binomial(2 * M, p, size=2).tolist()
        row["swap_misses_A_C"] = rng.negative_binomial(2 * M, 0.5, size=2).tolist()
    return {"registration": raw, "seed": SEED, "accepted_pairs": M, "rows": rows}


if __name__ == "__main__":
    (HERE / "readings.json").write_text(json.dumps(run(), indent=2) + "\n")

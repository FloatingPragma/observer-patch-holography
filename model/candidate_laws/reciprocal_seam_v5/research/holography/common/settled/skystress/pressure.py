"""Reference stress and signed marker flux at the three sky apertures."""

import argparse
import json
from fractions import Fraction as F
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..sky import balls, sky


def turns():
    from .normal import filter_bank

    z, counts = filter_bank([3])
    counts[2:4] += 1
    u = sky.pulses()[2]
    directions = []
    for m in (z @ u, u @ z):
        assert abs(m[:, :4].conj().T @ m[:, :4] - 0.5 * np.eye(4)).max() < 1e-12
        assert abs(m[:, :2] - m[0, 0] * sky.ROOT[:, :2]).max() < 1e-12
        R = np.zeros((3, 3))
        for i, src in enumerate(sky.AXES):
            for sign in (-1, 1):
                trial = m @ sky.prepare(src, sign)
                for j, axis in enumerate(sky.AXES):
                    for inside in (True, False):
                        a, b = sky.effects(inside, axis)
                        vec = trial[2:4]
                        mean = 2 * np.vdot(vec, (a - b) @ vec).real
                        if sign == -1 and inside:
                            R[j, i] = -mean
                        assert abs(R[j, i] - sign * mean) < 1e-12
        assert abs(R - R.round()).max() < 1e-12 and abs(np.linalg.det(R) - 1) < 1e-12
        directions.append(R.round().astype(int))

    # Closure under both turns and each individually.
    def orbit(ops):
        todo = [np.eye(3, dtype=int)]
        seen = set()
        while todo:
            x = todo.pop()
            key = tuple(x.flatten())
            if key not in seen:
                seen.add(key)
                todo.extend(op @ x for op in ops)
        return seen

    assert len(orbit(directions)) == 12 and len(orbit(directions[:1])) == 3
    return {
        "visit_counts": counts.tolist(),
        "success": 0.5,
        "turns": [r.tolist() for r in directions],
    }


def port(word):
    r = F(float(balls.echo(word)[0])).limit_denominator(4096)
    pair = tuple(e for ch in word for e in (1 - int(ch), 3 + int(ch)))
    back = tuple(e for j in reversed(pair) for e in (j,) * 3)
    u = sky.product(pair)
    v = sky.product(sky.ROUTE) @ sky.product((1, 1, 3, 3) + back)
    m = v @ u
    prob = abs(m) ** 2
    marked = abs(v) ** 2 @ abs(u) ** 2
    n2 = 1 - r * r
    k = float(n2) / 2
    a = prob[:, :2].mean(axis=1)
    # Antecedent in BD, launch equally from D and B. Condition only on
    # the recorded primary pair. Do not mark the intermediate stock.
    assert np.max(abs(prob[0, 3:])) < 1e-12
    assert abs(a.sum() - 1) + abs(a[0] - k) + abs(a[1]) < 1e-12
    assert abs(prob[0, 2] - float(r * r)) < 1e-12
    assert abs(marked[0, :2].mean() - k) > 1e-4
    # An independently measured increment in the B report after one BD pulse.
    b_after = abs((sky.pulses()[0] @ m)[1, :2]) ** 2
    assert abs(b_after.mean() - k / 2) < 1e-12
    return {
        "word": word,
        "r": str(r),
        "N2": str(n2),
        "BD_to_D": str(n2 / 2),
        "BD_to_D_marked": float(marked[0, :2].mean()),
        "D_slope_if_primary_hidden": str((1 - 2 * r * r) / 2),
        "B_gain_after_extra_pulse": float(b_after.mean() - a[1]),
        "sum_availability": float(a.sum()),
    }


def control():
    # Measured signs from the first exchange. Counterfactual source perturbation
    # p -> p + dp keeps both within-arm placements fair.
    f = abs(sky.pulses()[0][:2, :2]) ** 2 / 2
    assert abs(f - 0.25).max() < 1e-12
    out = [port(w) for w in balls.WORDS]
    N = [sqrt(float(F(x["N2"]))) for x in out]

    # Compare apparent adiabatic power laws for the two readings.
    def w(field):
        return log(float(F(out[-1][field]) / F(out[0][field]))) / log(N[-1] / N[0]) - 1

    assert abs(w("BD_to_D") - 1) < 1e-12 and abs(w("sum_availability") + 1) < 1e-12
    db = sky.registration()
    return {
        **{k: db[k] for k in ("manifest", "extract", "homes")},
        "BD_launch_flux_slopes": {"DB": float(f[1, 0]), "BD": float(f[0, 1])},
        "apertures": out,
        "rotations": turns(),
        "apparent_w_if_transport": {"all": w("sum_availability"), "D": w("BD_to_D")},
        "ward_pressure_offset_bound_per_meter_error": (N[0] + N[-1])
        / abs(N[0] - N[-1]),
    }


def check_ten(w):
    # QuantitativeSmallBall.lean's unit timelike probes, isotropic increments.
    return [F(1)] + [(25 + 16 * F(w)) / 9] * 6 + [9 + 8 * F(w)] * 3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = control()
    if parser.parse_args().write:
        Path(__file__).with_suffix(".json").write_text(
            json.dumps(data, indent=2) + "\n"
        )
    print(data)


if __name__ == "__main__":
    main()

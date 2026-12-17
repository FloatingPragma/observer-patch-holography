"""Audit the recorded-only calibration and the two-occupation phase independently."""

import json
from functools import cache
from itertools import product

import numpy as np
import sympy as sy

from .... import dynamics as v5
from . import check, decoder, phase, transfer
from . import instrument as ins


def phase_equations():
    """All 11 visits leave a formal phase. Sum paths before the central load is read."""
    z = sy.Symbol("z")
    a, b = (1 - sy.I) / 2, (1 + sy.I) / 2
    out = []
    for pair in ((0, 4), (1, 4), (0, 3), (1, 3)):
        v = {pair: sy.Integer(1)}
        for i, j in ins.FIVE * 2:
            u = {}
            for sites, g in v.items():
                if i in sites and j in sites:
                    u[sites] = u.get(sites, 0) + z * g
                elif i not in sites and j not in sites:
                    u[sites] = u.get(sites, 0) + g
                else:
                    flip = tuple(i if e == j else j if e == i else e for e in sites)
                    u[sites] = u.get(sites, 0) + a * g
                    u[flip] = u.get(flip, 0) + b * g
            v = {k: g.expand() for k, g in u.items()}
        power = sum(
            g * g.conjugate().subs(sy.conjugate(z), 1 / z)
            for sites, g in v.items()
            if 2 in sites
        )
        power = sy.expand(power)
        out.append(
            [str(power), str(power.subs(z, 1)), str(power.subs(z, -sy.I).simplify())]
        )
    assert (
        sy.expand(
            32 * sy.sympify(out[0][0])
            - (19 + (-1 - 3 * sy.I) * z + (-1 + 3 * sy.I) / z)
        )
        == 0
    )
    assert (
        sy.expand(32 * sy.sympify(out[1][0]) - (11 + (1 - sy.I) * z + (1 + sy.I) / z))
        == 0
    )
    return out


@cache
def launch(key):
    word = [0] * 3
    if key != "V":
        word[0 if key[0] == "P" else 2] = 4
    branches = v5.primary(word, ins.ARM, [0, 0])
    last = v5.release(branches, ins.ARM, 0 if key == "V" else int(key[1:]))
    reports = {}
    for (w, flux, tape), amp in last.items():
        assert not any(flux)
        vector = reports.setdefault((tape, w[-1]), np.zeros(3, complex))
        j = 1 if w[0] else 2 if w[1] else 0
        vector[j] += amp
    return sum(np.outer(v, v.conj()) for v in reports.values())


@cache
def local(key, side):
    rho = launch(key)
    result = [1.0, rho[1, 1].real, rho[2, 2].real]
    for tree, count in ((ins.ARM, 1), (ins.TAPS[side], 3 - side)):
        s = ins.native(tree, [4, 0, 0])
        ids = [s.words.index(w) for w in ((4, 0, 0), (0, 4, 0))]
        v = np.array([s.evolve(count, np.eye(3)[i])[ids[0]] for i in ids])
        result.append((v @ rho[1:, 1:] @ v.conj()).real)
    return np.array(result)


def verify():
    assert phase.signature() == check.load("primary_freeze")
    inputs = check.load("primary_train")
    held = check.load("primary_held")
    pred = check.load("primary_forecast")
    results = check.against_counts(inputs, held, pred)
    bank = ("V", "P0", "R0", "P1", "P2")
    cases = tuple(product(bank, repeat=2)) + phase.HELD
    a, b, c, d = phase.probabilities()
    rows = np.vstack(
        (np.hstack((a, b)), np.hstack((phase.followups(), phase.followups(True))))
    )
    for (l, r), row in zip(cases, rows, strict=True):
        centre = np.einsum("tij,ji->t", check.effects(), np.kron(launch(l), launch(r)))
        taps = np.kron(local(l, 0), local(r, 1))
        assert (
            abs(np.r_[centre[:48], taps, centre[48:]] - row.astype(float)).max()
            < 3.0e-12
        )
    data = np.vstack(
        (
            np.column_stack((inputs["cal_in"], inputs["cal_out"])),
            np.column_stack((inputs["test_in"], held["test_out"])),
        )
    )
    assert np.max(abs(rows.astype(float) - data / phase.SAMPLES)) < float(decoder.EPS)
    thesis = inputs["thirteen"]
    assert (
        list(np.asarray(inputs["cal_in"])[:, 1].reshape(5, 5)[:3, :3].ravel())
        == thesis[:9]
    )
    assert max(
        abs(
            np.array(thesis) / phase.SAMPLES - np.r_[c.ravel(), d.ravel()].astype(float)
        )
    ) < float(decoder.EPS)
    radius = phase.infer(thesis)
    a1, b1, z = transfer.reconstruct(thesis)
    q = z / (a1 * a1 - b1 * b1)
    assert abs(np.angle(q) - np.pi / 2) < radius
    assert 2 * data.size + 4 < 20000
    return {
        "manifest_sha256": check.ins_law_pin(),
        "calibration_determinant": phase.all_primary()[-1],
        "one_side": list(bank),
        "held_pairs": [list(x) for x in phase.HELD],
        "joint_bin_count_including_first_experiment": 2 * int(data.size) + 4,
        "outcome": results,
        "relative_phase_estimate": float(np.angle(q)),
        "absolute_angle_bound_about_pi_over_two": radius,
        "probabilities": list(map(str, np.r_[c.ravel(), d.ravel()])),
        "two_launch_formula_v5_passive": phase_equations(),
    }


if __name__ == "__main__":
    result = verify()
    (check.HERE / "primary_result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result["outcome"], result["relative_phase_estimate"])

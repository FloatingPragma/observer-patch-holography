"""Independent replay via registered v5 sectors and visible predictions from two separate panels."""

import json
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .... import dynamics as law
from . import decoder, draw
from . import instrument as ins

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE / f"{name}.json").read_text())


@cache
def launch(name):
    if name == "vac":
        return np.diag([1.0, 0.0, 0.0])
    branch = "N" if name[0] == "P" else name[0]
    word = [0, 0, 0]
    word["NFS".index(branch)] = 4
    stock = (
        law.primary(word, ins.ARM, (0, 0))
        if name[0] == "P"
        else law.launch(word, (0, 0))
    )
    out = law.release(stock, ins.ARM, int(name[1:]))
    by_report = {}
    for (w, link, tape), z in out.items():
        assert not any(link)
        col = by_report.setdefault((tape, w[-1]), np.zeros(3, dtype=complex))
        col[0 if w[2] else 1 + w.index(4)] += z
    rho = sum(np.outer(v, v.conj()) for v in by_report.values())
    assert abs(np.trace(rho) - 1) < 1e-12
    return rho


@cache
def local(name, side):
    rho = launch(name)[1:, 1:]
    v = [1, rho[0, 0].real, rho[1, 1].real]
    for edges, n in [(ins.ARM, 1), (ins.TAPS[side], 3 - side)]:
        s = ins.native(edges, [4, 0, 0])
        ids = [s.words.index(w) for w in ((4, 0, 0), (0, 4, 0))]
        u = np.array([s.evolve(n, np.eye(3)[i])[ids[0]] for i in ids])
        v.append(float((u @ rho @ u.conj()).real))
    return np.array(v)


@cache
def effects(record_every_placement=False):
    """Build the occupation channel via exponentials, grouped by total load."""
    out = np.zeros((len(ins.STOPS + ins.LATE), 9, 9), dtype=complex)
    for occupation in (0, 1, 2):
        s = ins.native(ins.FIVE, [4] * occupation + [0] * (5 - occupation))
        assert s.layers == ((0,), (1,), (2,), (3,))
        step = np.eye(len(s.words))
        for layer in s.layers:
            u = expm(-1j * s._generator(layer))
            step = (abs(u) ** 2 if record_every_placement else u) @ step
        ids = [
            (
                3 * i + j,
                s.words.index(
                    (4 * (i == 2), 4 * (i == 1), 0, 4 * (j == 1), 4 * (j == 2))
                ),
            )
            for i, j in product(range(3), repeat=2)
            if int(i != 0) + int(j != 0) == occupation
        ]
        det = np.array([w[2] == 4 for w in s.words])
        for k, t in enumerate(ins.STOPS + ins.LATE):
            m = np.linalg.matrix_power(step, t)
            q = np.diag(det @ m) if record_every_placement else m[det].conj().T @ m[det]
            for (i, a), (j, b) in product(ids, repeat=2):
                out[k, i, j] = q[a, b]
    return out


def native_case(l, r, marked=False):
    centre = np.einsum("tij,ji->t", effects(marked), np.kron(launch(l), launch(r))).real
    return np.r_[centre[:48], np.kron(local(l, 0), local(r, 1)), centre[48:]]


def verify_instrument():
    cases = ins.CAL + ins.HELD
    observed = np.array([native_case(*x) for x in cases])
    other = np.column_stack((ins.expected(cases), ins.expected(cases, False))).astype(
        float
    )
    assert abs(observed - other).max() < 3e-12
    assert np.all((other >= 0) & (other <= 1))
    return other


def mirror():
    """An additional pair of isolated exchanges on one arm. Read each sharp endpoint."""
    stored = []
    for setting in (0, 1):
        for launch_pair in product(range(2), repeat=2):
            signs = []
            for side, far in enumerate(launch_pair):
                s = ins.native(((0, 1),), [4 * int(far == 0), 4 * far])
                p = sum(
                    abs(z) ** 2
                    for z, w in zip(
                        s.evolve(2 if side == setting else 0), s.words, strict=True
                    )
                    if w[0] == 4
                )
                z = (1 - 2 * far) * (2 * p - 1)
                assert abs(z - (-1 if side == setting else 1)) < 1e-13
                signs.append(round(z))
            stored.append([setting, *launch_pair, *signs])
    return stored


def against_counts(train, held, est):
    # Recompute all residuals with integer products of the saved counts and weights.
    shots = train["shots"]
    assert shots == held["shots"] == draw.SHOTS

    def pad(key):
        return np.array([[shots, *z] for z in train[key]], dtype=object)

    a, u = pad("cal_in"), pad("test_in")
    b, h = np.array(train["cal_out"], object), np.array(held["test_out"], object)
    r, w = np.array(est["inverse"], object), np.array(est["weights"], object)
    q = est["weight_unit"]
    unit = shots * q
    assert est["prediction_unit"] == unit and (u @ w).tolist() == est["predictions"]
    residual = F(
        int(max(abs(np.eye(25, dtype=object) * unit - a @ r).sum(axis=1))), unit
    )
    eps = decoder.EPS
    eta = eps * F(abs(r).sum(), q)
    assert eta + residual < 1
    size = [
        (F(val, unit) + eta) / (1 - residual - eta) for val in abs(u @ r).sum(axis=1)
    ]
    miss = [F(v, unit) for v in abs(b * q - a @ w).max(axis=0)]
    norm = [F(v, q) for v in abs(w).sum(axis=0)]
    allowance = np.array(est["allowance_billionths"], object)
    for i, j in product(range(len(u)), range(len(miss))):
        cap = size[i] * miss[j] + (1 + size[i]) * eps * (1 + norm[j])
        assert cap <= F(allowance[i, j], 10**9) < cap + F(1, 10**9)
    delta = abs(u @ w - h * q)
    assert np.all(delta * 10**9 <= unit * allowance)
    # The transpose compares the same two settings with the sides interchanged.
    # Only the first four per-side settings have exactly the same aperture recipe.
    swapped = 0
    for i, j in product(range(4), repeat=2):
        if i >= j:
            continue
        swapped += int(
            (
                abs((u @ w)[:, 5 * i + j] - q * h[:, 5 * j + i]) * 10**9
                > unit * allowance[:, 5 * i + j]
            ).sum()
        )
    assert swapped > 0
    return {
        "arm_single_and_joint": len(h) * 24,
        "late": len(h) * 4,
        "joint_only": len(h) * 16,
        "normalizations_excluded": len(h),
        "max_error": float(delta[:, 1:].max() / unit),
        "max_allowance": float(allowance[:, 1:].max() / 1e9),
        "max_fraction": float((delta * 10**9 / (allowance * unit)).max()),
        "swapped_failures": swapped,
        "swapped_total": 6 * len(h),
    }


def alternative(cases, counts):
    results = []
    for left, right, t in [("N0", "F0", 2), ("P0", "P0", 3)]:
        ii = [
            cases.index(pair) for pair in [(left, "vac"), ("vac", right), (left, right)]
        ]
        p, q, both = [F(int(counts[k, t - 1]), draw.SHOTS) for k in ii]
        exact = [ins.expected((cases[k],))[0, t - 1] for k in ii]
        extra = both - p - q
        assert extra > 3 * decoder.EPS and exact[2] > sum(exact[:2])
        results.append(
            {
                "arms": [left, right],
                "return": t,
                "three_sharp_readings": [str(v) for v in exact],
                "excess": str(exact[2] - exact[0] - exact[1]),
                "sample_proportions": list(map(float, (p, q, both))),
                "lower_excess": float(extra - 3 * decoder.EPS),
                "independent": str(exact[0] + exact[1] - exact[0] * exact[1]),
                "passive_bosons": str(exact[0] + exact[1] - 2 * exact[0] * exact[1]),
            }
        )
    return results


def evaluate():
    train, held, est = map(load, ["train", "held", "prediction"])
    assert draw.pins() == load("freeze")
    verdict = against_counts(train, held, est)
    law_data = verify_instrument()
    rows = np.vstack(
        (
            np.column_stack((train["cal_in"], train["cal_out"])),
            np.column_stack((train["test_in"], held["test_out"])),
        )
    )
    observed = rows / draw.SHOTS
    assert rows.size <= 20000 and np.max(abs(observed - law_data)) <= float(decoder.EPS)
    risk = float(2 * 20000 * np.exp(-2 * draw.SHOTS * float(decoder.EPS) ** 2))
    assert risk < 0.001
    cases = ins.CAL + ins.HELD
    marked = np.array([native_case(*z, marked=True)[:48] for z in cases])
    failures = int((abs(marked - observed[:, :48]) > float(decoder.EPS) + 1e-11).sum())
    assert failures > 0
    return {
        "manifest_sha256": ins_law_pin(),
        "trials_per_probability": draw.SHOTS,
        "bins": int(rows.size),
        "family_risk_upper": risk,
        "held": verdict,
        "separate_interventions": mirror(),
        "intermediate_record_misses": failures,
        "intermediate_total": int(marked.size),
        "two_launches": alternative(cases, rows),
        "held_pairs": [list(c) for c in ins.HELD],
    }


def ins_law_pin():
    return load("sites")["level202"]["manifest_sha256"]


if __name__ == "__main__":
    result = evaluate()
    (HERE / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result["held"], result["two_launches"])

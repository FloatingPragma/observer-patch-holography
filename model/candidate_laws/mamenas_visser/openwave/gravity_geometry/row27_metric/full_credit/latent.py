"""Find integer-valued hidden pulse laws with the same paired receiver records."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import block_diag, csr_matrix, eye, hstack, vstack

from radar import CODES, CODE_NAMES, DEADLINES, arm, data, exact_interval, save_or_check

HERE = Path(__file__).resolve().parent
SIDE = len(DEADLINES) + 1
CELLS = SIDE * SIDE
DENOMINATOR = 2**26
ALPHA = 0.005 / 432
B, P = np.indices((CELLS, CELLS))
M = np.minimum(B // SIDE, P // SIDE) * SIDE + np.minimum(B % SIDE, P % SIDE)
INDEX = np.arange(CELLS**2)
UNIT = np.ones_like(INDEX)
BMAP, PMAP, MMAP = [
    csr_matrix((UNIT, (a.ravel(), INDEX)), shape=(CELLS, CELLS**2)) for a in (B, P, M)
]
READOUT = vstack([BMAP, MMAP], format="csr")


def observed(arrays, direction, code):
    counts = []
    for s in (0, 1):
        times = np.vstack([arrays[arm(b, direction, code, s)] for b in (0, 1)])
        binned = np.searchsorted(DEADLINES, times, side="left")
        counts.append(np.bincount(binned[:, 0] * SIDE + binned[:, 1], minlength=CELLS))
    count = np.concatenate(counts)
    lower, upper = np.array([exact_interval(int(v), 6144, ALPHA) for v in count]).T
    if code == 6:
        assert count[CELLS - 1] == 6144
        lower[:CELLS] = upper[:CELLS] = count[:CELLS] / 6144
    return count, lower, upper


def apportion(masses, total):
    """Integer largest-remainder allocation at the specified total mass."""
    if total == 0:
        return np.zeros(masses.shape, dtype=np.int64)
    if masses.sum() <= 0:
        raise ValueError("Positive mass requested on an empty support")
    scaled = total * masses / masses.sum()
    integers = np.floor(scaled).astype(np.int64)
    remaining = int(total - integers.sum())
    priority = np.argsort(-(scaled - integers), kind="stable")
    integers[priority[:remaining]] += 1
    return integers


def fit(margins, codes):
    count, lower, upper = (
        np.concatenate(xs) for xs in zip(*(margins[c] for c in codes), strict=True)
    )
    empirical = count / 6144
    measured = block_diag([READOUT] * len(codes), format="csr")
    nobs, nvars = measured.shape
    spare = eye(nobs, format="csr")
    zeros = csr_matrix((nobs, nobs))
    aub = vstack(
        [
            hstack([measured, -spare]),
            hstack([-measured, -spare]),
            hstack([measured, zeros]),
            hstack([-measured, zeros]),
        ],
        format="csr",
    )
    # Allow one integer-rounding/sparse-LP margin everywhere except exact probabilities.
    buffer = np.minimum(2e-5, (upper - lower) / 16)
    lb = np.where(lower == 0, 0, lower + buffer)
    ub = np.where(upper == 1, 1, upper - buffer)
    bub = np.r_[empirical, -empirical, ub, -lb]
    n = len(codes)
    rows = [block_diag([csr_matrix(np.ones((1, CELLS**2)))] * n, format="csr")]
    zero = csr_matrix(PMAP.shape)
    for i in range(1, n):
        rows.append(
            hstack([PMAP if j == 0 else -PMAP if j == i else zero for j in range(n)])
        )
    aeq = vstack(rows, format="csr")
    beq = np.r_[np.ones(n), np.zeros((n - 1) * CELLS)]
    aeq = hstack([aeq, csr_matrix((len(beq), nobs))], format="csr")
    result = linprog(
        np.r_[np.zeros(nvars), np.ones(nobs)],
        A_ub=aub,
        b_ub=bub,
        A_eq=aeq,
        b_eq=beq,
        bounds=(0, None),
        method="highs",
    )
    if not result.success:
        return None, result.message
    x = np.maximum(0, result.x[:nvars].reshape(n, CELLS, CELLS))
    common = apportion(x[0].sum(axis=0), DENOMINATOR)
    tables = {}
    for idx, c in enumerate(codes):
        table = np.column_stack(
            [apportion(x[idx, :, j], int(total)) for j, total in enumerate(common)]
        )
        assert np.array_equal(table.sum(0), common) and table.sum() == DENOMINATOR
        tables[c] = table
    return tables, "feasible"


def remask(table, early):
    """Set the internal pulse to its fastest or slowest admissible time at the same public event."""
    if early:
        pi = M // SIDE
    else:
        pi = np.where(M // SIDE < B // SIDE, M // SIDE, SIDE - 1)
    changed = np.zeros_like(table)
    np.add.at(changed, (B, pi * SIDE + P % SIDE), table)
    np.testing.assert_array_equal(shown(table), shown(changed))
    return changed


def shown(t):
    return (READOUT @ t.ravel()).astype(np.int64)


def at_48(t):
    boundary = DEADLINES.index(48)
    return int(t[:, np.arange(CELLS) // SIDE <= boundary].sum())


def encode(t):
    return [[int(b), int(p), int(t[b, p])] for b, p in zip(*np.nonzero(t), strict=True)]


def build():
    raw = data()
    result = {}
    for d, name in enumerate(("forward", "return")):
        obs = {c: observed(raw, d, c) for c in CODES}
        common, status = fit(obs, CODES)
        all_common = common is not None
        if common is None:
            common, status = fit(obs, (8, 9))
            if common is None:
                raise RuntimeError(
                    f"{name}: no common active pulse law found: {status}"
                )
            quiet, status = fit(obs, (6,))
            if quiet is None:
                raise RuntimeError(status)
            common.update(quiet)
        for c, t in common.items():
            public = shown(t) / DENOMINATOR
            count, lo, hi = obs[c]
            assert np.all(lo <= public) and np.all(public <= hi)
        earlier = {
            6: common[6],
            8: remask(common[8], False),
            9: remask(common[9], True),
        }
        later = {6: common[6], 8: remask(common[8], True), 9: remask(common[9], False)}
        deltas = [at_48(z[9]) - at_48(z[8]) for z in (later, common, earlier)]
        for c in CODES:
            np.testing.assert_array_equal(shown(common[c]), shown(earlier[c]))
            np.testing.assert_array_equal(shown(common[c]), shown(later[c]))
        rows = {}
        for c in CODES:
            (count, _, _) = obs[c]
            rows[CODE_NAMES[c]] = dict(
                observed_counts=count.reshape(2, CELLS).tolist(),
                admissible_receiver_masses=shown(common[c]).reshape(2, CELLS).tolist(),
                common=encode(common[c]),
                high_earlier=encode(earlier[c]),
                high_later=encode(later[c]),
            )
        result[name] = dict(
            common_across_all_three=all_common,
            common_across_both_active=True,
            high_minus_low_internal_by_48_mass=deltas,
            high_minus_low_internal_by_48=[v / DENOMINATOR for v in deltas],
            sources=rows,
        )
    return dict(
        design_sha256=hashlib.sha256(
            (HERE / "JOINT_PROTOCOL.md").read_bytes()
        ).hexdigest(),
        denominator=DENOMINATOR,
        trials_per_direction_source_rail=6144,
        deadlines=DEADLINES,
        bin_family=432,
        bin_family_alpha=0.005,
        encoding="row b and column p number internal bin * 6 + polarimeter bin; sparse triples [b,p,mass]",
        results=result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = build()
    save_or_check(HERE / "witnesses.json", result, args.write)
    for k, v in result["results"].items():
        print(k, v["common_across_all_three"], v["high_minus_low_internal_by_48"])

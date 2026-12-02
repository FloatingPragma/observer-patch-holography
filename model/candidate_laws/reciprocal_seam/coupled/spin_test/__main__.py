"""Reproduce the two-reader experiment from the released v2 source and observer records."""

import argparse
from hashlib import sha256
import io
from itertools import permutations
import json
import math
from pathlib import Path
import tarfile

import numpy as np

from . import NATIVE_TICKS, archive, native_equal_ticks
from .archive import CHART30, measured_chart
from .one_bit import verify_menu
from .polytope import CHSH_SIGNS, select_witness, stratified_log_e_value


SOURCE = "7d5f89266e16466d131b652d455f7eb85523452d45806fa304ff69e78903f93d"
TABLE = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
SHAPE = (120, 157, 2, 3, 3)
ARMS = ("outward", "corrected")
ALPHA = .01
PANELS = 4
REGIONS = ("level202", "level13")


def published_tables(path):
    """Use only the deposited v2 binary or its original authenticated source bundle."""
    data = Path(path).read_bytes()
    if sha256(data).hexdigest() == SOURCE:
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as bundle:
            data = bundle.extractfile("producer/tables.bin").read()
    if sha256(data).hexdigest() != TABLE or data[:8] != b"RSCPv2\0\0":
        raise ValueError("Unrecognized v2 table or source bundle")
    offset = 8 + 12**4 + 60**2 + 60 + 120 + 120*12 + 120*157*24*2*8
    spin = np.frombuffer(data, dtype="<f8", offset=offset).reshape(120, 157, 3, 3, 2)
    matrices = np.moveaxis(spin, -1, 2)
    if not np.array_equal(matrices[30:31], measured_chart()):
        raise ValueError("Offline chart differs from the full source menu")
    return matrices


def census(matrices):
    if matrices.shape != SHAPE:
        raise ValueError("Incomplete v2 menu")
    if not np.all(np.isfinite(matrices)):
        raise ValueError("Nonfinite spin correlation")
    gram = matrices @ matrices.swapaxes(-1, -2)
    residual = float(np.max(np.abs(gram - np.eye(3))))
    if residual > 1e-12 or np.max(np.abs(np.linalg.det(matrices) + 1)) > 1e-12:
        raise ValueError("Weak product table is not a negative rotation")
    aligned = np.max(np.abs(np.abs(matrices) - np.rint(np.abs(matrices))), axis=(-1, -2)) < 1e-12
    # Equalities occupy an integer number of native RNG words. For the fair
    # margins, C = (equal_ticks - 2**52)/2**52. Keep CHSH comparisons exact.
    denominator = NATIVE_TICKS // 2
    products = native_equal_ticks(matrices) - denominator
    permutation = (np.isin(products, (-denominator, 0, denominator)).all(axis=(-1, -2))
                   & (np.count_nonzero(products, axis=-1) == 1).all(axis=-1)
                   & (np.count_nonzero(products, axis=-2) == 1).all(axis=-1))
    numerators = np.einsum("...ij,kij->...k", products, CHSH_SIGNS).max(axis=-1)
    local = numerators <= 2 * denominator
    if not np.array_equal(aligned, local):
        raise ArithmeticError("CHSH census disagrees with signed-permutation classification")
    # Trial order is defined in make_tables.py. Opposite weak projectors sum to I.
    opposite = (3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8)
    cancel = np.array([True] + [False] * 24 + [opposite[a] == b for a, b in permutations(range(12), 2)])
    if (not np.all(local[:, :, 1] == cancel) or
            not np.all(local[:, :, 0] == (local[:, 0:1, 0] & cancel))):
        raise ArithmeticError("Aligned trials disagree with the port cancellation rule")
    return {
        "tables": int(local.size), "max_gram_entry_error": residual,
        "arms": {name: {"local": int(local[:, :, k].sum()), "violating": int((~local[:, :, k]).sum()),
                        "exact_native_signed_permutations": int(permutation[:, :, k].sum())}
                 for k, name in enumerate(ARMS)},
        "chsh_denominator": denominator, "largest_chsh_numerator": int(numerators.max()),
        "local_on_chsh_bound": int((numerators == 2 * denominator).sum()),
        "weakest_violation": int(numerators[~local].min()) / denominator,
        "largest_chsh": int(numerators.max()) / denominator,
        "common_local_visibility": 2 * denominator / int(numerators.max()),
        "aligned_outward_charts": int(local[:, 0, 0].sum()), "cancelling_trials": int(cancel.sum()),
    }


def score_panel(counts, matrices):
    """Derive each game from the source alone, then score the four-outcome counts."""
    if (counts.dtype.kind not in "iu" or np.any(counts < 0) or
            counts.shape != (*matrices.shape, 4) or matrices.shape[-2:] != (3, 3)):
        raise ValueError("Invalid pair counts or detector menu")
    # All reductions are nonnegative. Widen compact counters before adding them.
    # Only near the int64 limit is an exact Python-integer sum needed.
    limit = np.iinfo(np.int64).max
    if int(counts.max(initial=0)) * counts.size > limit and sum(map(int, counts.flat)) > limit:
        raise ValueError("Panel total exceeds the supported int64 count")
    counts = counts.astype(np.int64, copy=False)
    witness_ids, scores = select_witness(matrices)
    matrices = np.asarray(matrices, dtype=float)
    signs = CHSH_SIGNS[witness_ids]
    same = counts[..., 0] + counts[..., 3]
    different = counts[..., 1] + counts[..., 2]
    totals = same + different
    on = signs != 0
    played = np.where(on, totals, 0)
    ni = played.sum(axis=(-2, -1))
    wins = np.where(signs == 1, same, np.where(signs == -1, different, 0)).sum(axis=(-2, -1))
    n, w = int(ni.sum()), int(wins.sum())
    log_e = stratified_log_e_value(wins, ni - wins, scores)
    # Native outcome() compares a uniform 53-bit lattice point with p using strict <.
    def expected(correlations):
        p = native_equal_ticks(correlations) / NATIVE_TICKS
        return float(np.sum(played * np.where(signs == 1, p, 1 - p)))
    born = expected(matrices)
    dephased = matrices.copy()
    dephased[..., :2] = 0
    radius = math.sqrt(n * math.log(2 * PANELS / ALPHA) / 2)
    return {
        "pairs": int(totals.sum()), "axis_counts": totals.reshape(-1, 3, 3).sum(0).tolist(),
        "bit_counts": counts.reshape(-1, 4).sum(0).tolist(), "off_rectangle": int(totals.sum()) - n,
        "wins": w, "losses": n - w, "log10_e": log_e / math.log(10),
        "reject_zero_message_given_independent_settings": bool(log_e >= math.log(PANELS / ALPHA)),
        "expected_native_wins": born, "native_residual": w - born, "simultaneous_half_width": radius,
        "inside_native_band": abs(w - born) <= radius,
        "expected_independent_wins": expected(np.zeros_like(matrices)), "expected_dephased_wins": expected(dephased),
    }


def experiment(source=None, archive_root=None, lotteries=False):
    matrices = published_tables(source) if source else measured_chart()
    result = {"table_sha256": TABLE, "chart30_sha256": CHART30, "regions": {}}
    if source:
        result["census"] = census(matrices)
    for region in REGIONS:
        counts, ledger = archive.read_region(archive_root, region) if archive_root else archive.load_counts(region)
        if not source:
            if not np.array_equal(np.flatnonzero(counts.any(axis=(1, 2, 3, 4, 5))), [30]):
                raise ValueError("The reduced replay is valid only for measurements on chart 30")
            counts = counts[30:31]
        panels = {}
        for k, arm in enumerate(ARMS):
            panel = score_panel(counts[..., k, :], matrices[:, :, k])
            if panel["pairs"] != ledger["acquired_pairs"]:
                raise ValueError("Spin histogram lost an enrolled original pair")
            panels[arm] = panel
        result["regions"][region] = {"observers": ledger, "panels": panels}
    if lotteries:
        result["one_bit"] = verify_menu(matrices)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="add every compiled chart from published source.tar.gz or tables.bin")
    parser.add_argument("--archive", type=Path, help="independently decode downloaded original reporting shards")
    parser.add_argument("--lotteries", action="store_true", help="compile and verify the finite one-bit protocols")
    args = parser.parse_args()
    print(json.dumps(experiment(args.source, args.archive, args.lotteries), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

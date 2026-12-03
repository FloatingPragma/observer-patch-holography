"""Recount the external Delft electron-spin experiment using its published trial rule."""

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.stats import binom


ZIP_SHA256 = "c28eb0f075759aef620a0b2e00a70fd675ce712bc8214d11c103f5a3d29492c0"


def trial_filters(c1, t1, c2, t2, excited, invalid):
    """Photon windows, opposite channels, excitation veto and station validity."""
    starts = (5426350, 5425700)
    if len(excited) != 2 or len(invalid) != 2:
        raise ValueError("Each validity monitor requires readings from both stations")
    fields = (c1, c2, t1, t2, *excited, *invalid)
    if any(isinstance(v, (bool, np.bool_)) or not isinstance(v, (int, np.integer)) or v < 0 for v in fields):
        raise ValueError("Photon and station monitor readings must be nonnegative integers")
    if c1 not in (0, 1) or c2 not in (0, 1):
        raise ValueError("Invalid click channel")
    windows = starts[c1] <= t1 < starts[c1] + 52450 and starts[c2] + 250000 <= t2 < starts[c2] + 302450
    return windows, c1 != c2, all(v == 0 for v in excited), all(v == 0 or v > 250 for v in invalid)


def event_ready(c1, t1, c2, t2, excited, invalid):
    """The authors' complete trial filter includes both stations' validity records."""
    return all(trial_filters(c1, t1, c2, t2, excited, invalid))


def count_events(rows):
    """Apply the published selection to all saved two-photon candidates."""
    bins = np.zeros((2, 2, 2, 2), dtype=int)
    attempts = in_windows = central = no_excitation = valid_markers = 0
    for row in rows:
        attempts += 1
        _, _, t1, c1, t2, c2, a, b, _, _, ra, rb, ea, eb, ia, ib = map(int, row[1:])
        if a not in (0, 1) or b not in (0, 1):
            raise ValueError("Unexpected analyzer setting")
        if ra < 0 or rb < 0:
            raise ValueError("Negative spin readout time")
        windows, opposite, excitation_ok, markers_ok = trial_filters(c1, t1, c2, t2, (ea, eb), (ia, ib))
        in_windows += windows
        if windows and opposite:
            central += 1
            no_excitation += excitation_ok
            valid_markers += markers_ok
            if excitation_ok and markers_ok:
                # The readout click codes the spin result. A dark station is
                # the minus sign and stays in the enrolled denominator.
                bins[a, b, int(10620 < ra <= 14320), int(10620 < rb <= 14320)] += 1
    return {"recorded_two_photon_attempts": attempts, "both_photons_in_windows": in_windows,
            "central_opposite_channel_heralds": central,
            "central_with_no_excitation": no_excitation, "central_with_valid_markers": valid_markers,
            **statistics(bins)}


def recount(path):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != ZIP_SHA256:
        raise ValueError("Expected the authors' original 2015 data.zip")
    with ZipFile(io.BytesIO(raw)) as archive, archive.open("bell_open_data.txt") as stream:
        return count_events(csv.reader(io.TextIOWrapper(stream, encoding="ascii")))


def statistics(bins):
    if bins.shape != (2, 2, 2, 2) or bins.dtype.kind not in "ui" or np.any(bins < 0):
        raise ValueError("Four setting pairs with nonnegative integer outcome counts are required")
    # Accumulate in Python integers before NumPy reductions. The binomial
    # tails consume binary64 parameters, so retain exactly representable counts.
    trials = sum(map(int, bins.flat))
    if trials >= 2**53:
        raise ValueError("Trial count exceeds the supported exact integer range")
    bins = bins.astype(np.int64, copy=False)
    populations = bins.sum(axis=(2, 3))
    if np.min(populations) == 0:
        raise ValueError("Unobserved setting pair")
    win = sum(int(bins[a, b, x, y]) for a, b, x, y in np.ndindex(bins.shape) if x ^ y == a*b)
    signs = np.array([-1, 1])
    correlations = (signs @ bins @ signs) / populations
    score = float(correlations.sum() - 2*correlations[1, 1])
    # Supplementary section N includes the published input bias allowance.
    tau = 2*5.4e-6
    local_win = .75 + 3*(tau + tau**2)
    ideal_win = (1 + 1/math.sqrt(2))/2
    return {"enrolled": trials, "wins": win, "enrolled_by_setting": populations.tolist(),
            "setting_outcome_counts_minus_plus": bins.tolist(), "score": score,
            "published_local_null_upper_tail": float(binom.sf(win-1, trials, local_win)),
            "ideal_independent_singlet_lower_tail": float(binom.cdf(win, trials, ideal_win))}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data_zip", type=Path)
    print(json.dumps(recount(cli.parse_args().data_zip), indent=2, allow_nan=False))

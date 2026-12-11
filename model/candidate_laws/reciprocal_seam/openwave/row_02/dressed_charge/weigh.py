"""Reproduce the whole-sphere release, parked comparison and impulse readings."""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from scipy.sparse.csgraph import shortest_path

from . import echo, field, release, spectrum
from .clock import filter_readings
from .identity import sign_limits

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "weigh.json"


def matchings(bank, crossing):
    """Pad the bipartite cut to a regular multigraph and remove perfect matchings."""
    left = np.flatnonzero(bank == 0).tolist()
    right = np.flatnonzero(bank == 1).tolist()
    size = max(len(left), len(right))
    count = np.zeros((size, size), dtype=int)
    for i, j, _ in crossing:
        if bank[i]:
            i, j = j, i
        count[left.index(i), right.index(j)] += 1
    available = count.copy()
    degree = max(count.sum(0).max(), count.sum(1).max())
    for i, j in zip(np.repeat(np.arange(size), degree-count.sum(1)),
                    np.repeat(np.arange(size), degree-count.sum(0)), strict=True):
        count[i, j] += 1
    panels = []
    for _ in range(degree):
        panel = []
        rows, cols = linear_sum_assignment(np.where(count, 0., np.inf))
        for i, j in zip(rows, cols):
            count[i, j] -= 1
            if available[i, j]:
                available[i, j] -= 1
                panel.append((left[i], right[j]))
        panels.append(panel)
    if available.any():
        raise ValueError("Incomplete set of current contacts.")
    return panels


def recoil(columns, frequencies, links, gain, distance, report, clock):
    """Current immediately after a phase step on the odd-distance bank."""
    bank = distance % 2
    crossing = [(i, j, z) for i, j, z in links if bank[i] != bank[j]]
    panels = matchings(bank, crossing)
    degree = np.bincount([x for i, j, _ in crossing for x in (i, j)], minlength=len(bank))
    a, b = release.compression(np.zeros(len(bank)), frequencies, crossing, gain)
    diagonal = np.r_[0., frequencies][None, :] + gain * degree[:, None] / 2
    response = sparse.diags(diagonal.ravel()) - a
    f = columns.ravel()
    trial = f @ (response @ f)
    deviation = response @ f - trial*f
    # B includes all photons created by the cut swaps outside the trial space.
    sigma = sqrt(deviation @ deviation + f @ (b @ f))
    norm_bound = gain*len(panels)/2
    leakage = sqrt(clock["conditional_excited_weight_bound"])
    sine = report["detector_error"]
    error = 2*sine*sigma + sine**2 * (norm_bound + abs(trial))
    error += 2*leakage*norm_bound
    if trial <= error:
        raise ValueError("No positive response certified.")
    p = bank @ np.sum(columns**2, axis=1)
    gap = report["first"][0] - report["ground"][1]
    independent = 2 * gap * min(x*(1-x) for x in (p-sine, p+sine))
    if independent <= 0 or independent > trial+error:
        raise ValueError("Gap and charge occupation do not support the response.")
    accepted_per_sign = 100000
    # Hoeffding for the difference of two sample means divided by two.
    # Allocate 1% jointly over all three settings.
    counting_error = norm_bound * sqrt(log(600)/accepted_per_sign)
    return dict(
        odd_bank_size=int(sum(bank)), crossing_contacts=len(crossing),
        panel_count=len(panels), accepted_per_sign=accepted_per_sign,
        half_difference_counting_error=counting_error,
        odd_probability_ground=[p-sine, p+sine],
        gap_lower=gap, ground_response_lower_from_gap=independent,
        signed_current_half_difference=[trial-error, trial+error],
        inverse_response=[1/(trial+error), 1/(trial-error)],
        current_norm_bound=norm_bound,
        current_total_variation_lower=(trial-error)/norm_bound,
        conserved_meter_total_variation_upper=2*leakage,
        sampled_conserved_meter_upper=2*leakage + norm_bound*field.H/np.pi,
    )


def setting(bench, neutral, gain, eta, periods):
    home = bench.sites.index(10)
    links, frequencies = bench.links, bench.frequencies
    v = bench.energies(neutral)
    d = abs(bench.divergence)
    distance = shortest_path(d @ d.T, directed=False, unweighted=True)[10, bench.sites]
    report, columns = release.enclose(v, frequencies, links, gain, eta=eta, home=home)
    measured = filter_readings(report, columns, v, frequencies, links, gain, home,
                               distance <= 3, periods=periods)
    current = recoil(columns, frequencies, links, gain, distance, report, measured)
    bare = [(i, j, np.zeros_like(z)) for i, j, z in links]
    static, _ = release.compression(v, frequencies, bare, gain, order=0)
    energies = np.linalg.eigvalsh(static.toarray())
    return dict(
        neutral_at=neutral, colours_at=[s for s in field.PARKED if s != neutral],
        charged_gain=gain, complement_control=eta,
        parked_energy=v[home], static_only_ground=energies[0],
        static_only_first=energies[1],
        release_relative_to_parked=[e-v[home] for e in report["ground"]],
        radiative_shift=[e-energies[0] for e in report["ground"]],
        full_field=report, filter=measured, recoil=current,
        order_control=sign_limits(1-measured["conditional_excited_weight_bound"]),
    )


def run(archive, collider):
    bench = field.source(archive, collider)
    base = setting(bench, 11, 1., .05, 16384)
    moved = setting(bench, 75, 1., .05, 16384)
    slower = setting(bench, 11, .5, .15, 131072)
    if not (0 < base["radiative_shift"][1] < moved["radiative_shift"][0]
            and moved["recoil"]["inverse_response"][1] < base["recoil"]["inverse_response"][0]
            and base["recoil"]["inverse_response"][1] < slower["recoil"]["inverse_response"][0]):
        raise ValueError("The support and gain controls do not resolve.")
    for low, high in ((slower, base), (base, moved)):
        a, b = low["recoil"], high["recoil"]
        if (a["signed_current_half_difference"][1]+a["half_difference_counting_error"]
                >= b["signed_current_half_difference"][0]-b["half_difference_counting_error"]):
            raise ValueError("The counting allowance obscures a comparison.")
    return dict(
        source=bench.event, collider=field.COLLIDER, files_sha256_lf=field.SOURCES,
        status="Calculated observer laws on a commissioned replica",
        active_positions=len(bench.sites), contacts=len(bench.links),
        radiative_modes=len(bench.frequencies), step=field.H,
        dimer=spectrum.dimer(bench),
        base=base, relocated_partner=moved, half_gain=slower,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--collider", required=True, type=Path)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.archive, args.collider)
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    else:
        echo.verify(result, json.loads(RECEIPT.read_bytes()))
        print("Verified the field response, spectral enclosures, filter and recoil controls.")

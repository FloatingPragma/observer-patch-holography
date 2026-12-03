"""Infer source gain from two remote clock rates and separately weighed source preparations."""
import argparse
from hashlib import sha256
import itertools
import json

import numpy as np

from ...receipts import matches
from tools.strict_json import load
from .clock_experiment import EDGES, LEVELS, MODES, POINTER_SCALE, SHOTS, STRENGTH, TIMES, UNIFORM_SCALE, acquire, modes, stations
from .clock_sources import HERE, RECEIPT, outward, phase_rate, require

COUNTS = HERE / "clock-counts.npz"
SUMMARY = HERE / "clocks.json"
APERTURE_DIGEST = "1768f8814eaa3eb4d458e786c2a3854a6cece42bc996cc88ab9e3c2cf01b9e57"
DIGESTS = {
    "schedule": "26f761261e157bb5522f57c57499b99ba4874c28afeef32d53a034c98d474885",
    "clock": "0aa88cd1a0ec286bbefb2f4376ff3a48fd2e293eedfd5e949c5c4aac9652a565",
    "source_energy": "69cf6ff818459e666609b8c23e2abb92e82f62c9e5c24e6053bcd484804d2cc4",
}


def difference(a, b):
    return (a[0]-b[1], a[1]-b[0])


def divide(numerator, denominator):
    require(denominator[0] > 0, "Unresolved energy or distance normalization")
    extrema = [a/b for a,b in itertools.product(numerator, denominator)]
    return min(extrema), max(extrema)


def read(aperture, arrays):
    schedule = list(stations(aperture))
    expected = [[s,*p[0],*p[1]] for s,p in schedule]
    require(np.array_equal(arrays["schedule"], expected), "Different source/observer appointments")
    freq = arrays["clock"]
    energy = arrays["source_energy"]
    require(freq.shape == (38,2,2,4,65,5) and energy.shape == (38,2,30)
            and all(a.dtype.kind == "u" and a.max() <= SHOTS for a in (freq,energy)),
            "Invalid source-switch counts")
    family = int(freq.size + energy.size + 38*2)
    # Each inverse-CDF bank has SHOTS+1 count outcomes on a finite uniform grid.
    sampling_budget = (freq.size + energy.size)*(SHOTS+1)/UNIFORM_SCALE
    eps = np.sqrt(np.log(2*family/(.005-sampling_budget))/(2*SHOTS))
    grid_error = .5/POINTER_SCALE
    gamma = {name: [] for name in MODES}
    records = []
    for i, (s, probes) in enumerate(schedule):
        observed = energy[i].sum(axis=1)/SHOTS
        for counts, source in zip(energy[i], modes(tuple(aperture["frames"][str(s)])), strict=True):
            law = [abs(source[a]-source[b])**2/2 for a,b in EDGES]
            require(max(abs(counts/SHOTS-law)) <= eps+grid_error, "Interior source meter rejected")
        e_radius = np.sqrt(len(EDGES))*eps + len(EDGES)*grid_error
        require(np.max(abs(observed-LEVELS)) <= e_radius, "Isolated source energy rejected")
        de = observed[1]-observed[0]
        contrast = (de-2*e_radius, de+2*e_radius)
        dist = 1/probes[0][0]-1/probes[1][0]
        local_gains = {}
        for k, name in enumerate(MODES):
            target = {"positive":STRENGTH, "negative":-STRENGTH}.get(name, 0.)
            slopes = []
            for j, (d, x) in enumerate(probes):
                intervals = []
                for level in range(2):
                    bank = freq[i,j,level,k]
                    offset = STRENGTH if name == "scalar" else target*LEVELS[level]
                    omega = np.sqrt(5)*(1+offset/d)
                    phi = omega*TIMES
                    quad = np.column_stack((np.cos(phi),-np.cos(phi),np.sin(phi),-np.sin(phi),np.zeros(len(phi))))
                    law = .125 + np.sqrt(5)/20*quad
                    require(np.max(abs(bank/SHOTS-law)) <= eps+grid_error, "Internal port frequencies reject the response")
                    interval = phase_rate(bank, SHOTS, eps+grid_error, .25, 8.)
                    require(interval[0] <= omega <= interval[1], "Clock interval rejects propagation")
                    intervals.append(interval)
                # The denominator is an independently calibrated isolated clock transition.
                calibration = aperture["calibration_intervals"][str(x)]["2"]
                slopes.append(divide(difference(intervals[1], intervals[0]), calibration))
            response = divide(difference(slopes[0], slopes[1]), tuple(dist*v for v in contrast))
            local_gains[name] = outward(response)
            gamma[name].append(response)
        records.append({"source":s, "near":list(probes[0]), "far":list(probes[1]),
                        "measured_source_energy_switch":outward(contrast), "gain_intervals":local_gains})
    combined = {}
    for name, intervals in gamma.items():
        joint = max(x[0] for x in intervals), min(x[1] for x in intervals)
        require(joint[0] <= joint[1], "No common inverse-hop gain")
        combined[name] = outward(joint)
    return {"source_homes":len(schedule), "shots_per_binary_setting":SHOTS,
            "clock_settings":int(freq.size), "source_seam_settings":int(energy.size),
            "exchange_exposures":[0,16], "exposure_step":.25, "fresh_family_size":family,
            "archive_tail_budget":.005, "fresh_tail_budget":.005, "common_gain":combined,
            "by_source":records}


def count_deposit():
    """Load the registered appointment labels and detector counts."""
    with np.load(COUNTS, allow_pickle=False) as archive:
        arrays = {name:archive[name] for name in archive.files}
    require(arrays.keys() == DIGESTS.keys() and all(sha256(arrays[name].tobytes()).hexdigest() == digest
            for name,digest in DIGESTS.items()), "Different clock count deposit")
    return arrays


def verify(reacquire=False):
    require(sha256(RECEIPT.read_bytes().replace(b"\r\n",b"\n")).hexdigest() == APERTURE_DIGEST,
            "Clock aperture differs from the native deposit")
    aperture = load(RECEIPT)
    arrays = count_deposit()
    if reacquire:
        actual = acquire(aperture)
        require(all(np.array_equal(arrays[k], actual[k]) for k in arrays), "Fresh clock counts differ")
    return read(aperture, arrays)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reacquire", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    summary = verify(args.reacquire)
    if args.verify:
        require(matches(SUMMARY, summary), "Different remote clock summary")
        print("Verified source-energy switches and two remote clock readings at 38 source homes")
    else:
        print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

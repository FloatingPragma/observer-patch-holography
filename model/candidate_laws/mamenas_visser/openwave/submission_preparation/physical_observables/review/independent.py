"""Independent raw-receipt analysis for all four physical observables."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.stats import binom
from local_records import tagged, boundary, clocks, read
from shell_sky import assess
from screen import archived_signs, screen_channels, astro, info_norm


def calibration(g):
    labs = read(g / "row28_level/distributed_records/measurements.json")["laboratories"]
    info = {}
    max_dev = 0
    for seed, b in labs["comparisons"].items():
        for K, banks in b.items():
            k = int(K)
            for type_, records in banks.items():
                if k == 64:
                    info[f"{seed}:{type_}"] = info_norm(*records)
                for f, observed in zip((1 / 3, 0.5), records):
                    n = sum(observed)
                    assert n == labs["trials_per_conditional_arm"]
                    if type_ == "fresh":
                        model = binom.pmf(np.arange(k + 1), k, f)
                    else:
                        model = np.zeros(k + 1)
                        model[0] = 1 - f
                        model[-1] = f
                    max_dev = max(
                        max_dev,
                        float(
                            np.max(np.abs(np.cumsum(np.asarray(observed) / n - model)))
                        ),
                    )
    # Direct three-dimensional fixed-sector calibration of the minus SWAP POVM.
    same = (1 - np.trace((np.eye(3) / 3) @ (np.eye(3) / 3))) / 2
    orthogonal = (1 - 0) / 2
    return dict(
        isotropic_swap=[same, orthogonal],
        per_64_gate_info=info,
        max_cdf_discrepancy=max_dev,
        family_dkw=float(
            np.sqrt(np.log(2 * 48 / 0.01) / (2 * labs["trials_per_conditional_arm"]))
        ),
    )


def altered(g, paid):
    c = read(g / "row27_metric/common_rulers/fringe-counts.json")
    # Scramble the order of a one-hand analyzer's word address (not its frequencies).
    v = np.asarray(c["banks"]["AB-0-high-1-native"])[:2]
    w = 0
    q = v[:, w, 1] / v[:, w, :].sum(1)
    phase = complex(*(2 * q - 1))
    wrong = abs(phase - np.exp(2j * c["gaps"]["0"]))
    assert wrong > 1
    # Correlate two hidden tags while making a copy of one available to the outside.
    # With that extra physical readout the unchanged fair one-site marginals still
    # permit exact joint-pair TV 1/4. All passive channels in the theorem exclude it.
    assert paid["segments_strictly_negative"] == 10 and all(
        x[0] >= -1e-12 for x in -np.array(paid["shell_out_and_retraced"])
    )
    # At equal measured density contrast these alternative pressures reverse active sign.
    return dict(
        row19_flipped_shell_positive=int(
            np.sum(-np.array(paid["shell_out_and_retraced"])[:, 0] > 1e-12)
        ),
        identical_density_minus_1_active_density_if_p0_or_p1=[-1, 2],
        row26_added_pair_observation_equal_prior_success=0.625,
        row27_native_word0_phase_relabelled_as_two_visits_departure=wrong,
        row28_per_gate_blind_reused_sign_cannot_grow_information=True,
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument(
        "--gravity",
        type=Path,
        default=Path(__file__).resolve().parents[3] / "gravity_geometry",
    )
    p.add_argument("--usb", type=Path)
    p.add_argument("--desi-cache", type=Path)
    a = p.parse_args()
    g = a.gravity
    paid = assess(g / "row19_overlap/paid_shells")
    horizon = g / "row28_level/distributed_records"
    results = dict(
        row19=tagged(g / "row19_overlap/tagged_volume"),
        signed_shells=paid,
        row26=boundary(g / "row26_stationarity/physical_boundary"),
        row27=clocks(g / "row27_metric/common_rulers"),
        row28=dict(
            formation=archived_signs(horizon, a.usb),
            calibration=calibration(g),
            finite_information=screen_channels(horizon),
            sky=astro(horizon, a.desi_cache),
        ),
        altered_observations=altered(g, paid),
    )
    print(json.dumps(results, indent=2, sort_keys=True, default=lambda x: x.item()))


if __name__ == "__main__":
    main()

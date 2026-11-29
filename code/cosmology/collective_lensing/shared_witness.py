"""Forward shared-record correlations for the native neighboring-head access rule."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, log

from .measure import HERE, LAB, ROOT

NEIGHBORS = ((1, 0), (-1, 0), (0, 1), (0, -1))


def local_readings(bank, p):
    weights = [
        Q(comb(4, k)) * p**k * (1 - p) ** (4 - k) / row["words"]
        for k, row in enumerate(bank["classes"])
    ]
    cells = [
        sum(
            w * row["magnitude_counts"][j]
            for w, row in zip(weights, bank["classes"], strict=True)
        )
        for j in range(4)
    ]
    a, b, c, d = cells
    odds = a * d / (b * c)
    blind = (b * c - a * d) / sum(cells)
    informed = Q(0)
    labels = set().union(*(row.keys() for row in bank["third_head_counts"]))
    for label in labels:
        aa, bb, cc, dd = [
            sum(
                w * row.get(label, [0] * 4)[j]
                for w, row in zip(weights, bank["third_head_counts"], strict=True)
            )
            for j in range(4)
        ]
        if aa + bb + cc + dd:
            informed += (bb * cc - aa * dd) / (aa + bb + cc + dd)
    flag = sum(
        w * n for w, n in zip(weights, bank["third_magnitude_two_words"], strict=True)
    )
    return flag, blind, informed, odds


def common_queries(offset):
    second = {(x + offset[0], y + offset[1]) for x, y in NEIGHBORS}
    return len(set(NEIGHBORS) & second)


def pair_covariance(flag, offset):
    """Distinct recipients choose their shared classical flag queries independently."""
    if offset == (0, 0):
        return flag * (1 - flag)
    return flag * (1 - flag) * Q(common_queries(offset), 16)


def run():
    path = LAB / "record_density.json"
    bank = json.loads(path.read_text())
    calibration = json.loads((LAB / "record_receiver.json").read_text())[
        "fringe_calibration"
    ]
    p = Q(1, 16)
    flag, blind, informed, odds = local_readings(bank, p)
    delta = informed - blind
    rows = []
    for dx in range(-3, 4):
        for dy in range(-3, 4):
            cov = pair_covariance(flag, (dx, dy))
            rows.append(
                dict(
                    offset=[dx, dy],
                    shared_queries=common_queries((dx, dy)),
                    flag_covariance=str(cov),
                    modular_covariance_nats2=float(cov * delta * delta)
                    * log(float(odds)) ** 2,
                    fringe_covariance_interval=[
                        float(cov * delta * delta) * m * m for m in calibration
                    ],
                )
            )
    return dict(
        scope="Committed classical witness bank; independent fresh native source/receiver copies, one retained uniform neighbor query per recipient.",
        sha256={
            str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest()
            for p in [
                path,
                LAB / "record_receiver.json",
                HERE / "shared_witness.py",
                HERE / "measure.py",
                HERE / "PROOF.md",
            ]
        },
        filling=str(p),
        third_head_flag_probability=str(flag),
        blind_pair_delta=str(blind),
        informed_pair_delta=str(informed),
        reference_odds=str(odds),
        modular_charge_nats=dict(
            blind=-float(blind) * log(float(odds)),
            informed=-float(informed) * log(float(odds)),
        ),
        fringe_calibration=calibration,
        cell_width_kpc=0.8,
        maximum_correlation_separation_kpc=1.6,
        nonzero_distinct_offsets=sum(
            row["flag_covariance"] != "0" and row["offset"] != [0, 0] for row in rows
        ),
        normalized_zero_wave_number_power="7/4",
        normalized_structure_factor="1+(cos(2kx)+cos(2ky))/8+cos(kx)*cos(ky)/2",
        rows=rows,
    )


def main():
    result = run()
    path = HERE / "shared_witness.json"
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == result
    print(
        "Shared-record covariance:",
        result["nonzero_distinct_offsets"],
        "distinct offsets; range",
        result["maximum_correlation_separation_kpc"],
        "kpc; zero-wave-number factor",
        result["normalized_zero_wave_number_power"],
    )


if __name__ == "__main__":
    main()

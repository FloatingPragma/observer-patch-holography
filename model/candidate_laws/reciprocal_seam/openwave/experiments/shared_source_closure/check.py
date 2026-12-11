"""Test the identifiable source contrasts against the electric release and frozen sky sample."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from sympy import Matrix

from ....electric import repair_terms, swap_term
from ..modular_shell_response import rings
from . import guard_arms

HERE = Path(__file__).resolve().parent
WAVE = HERE.parents[1]
LAW = WAVE.parent
ROOT = LAW.parents[2]


def require(test, message):
    if not test:
        raise ValueError(message)


def receipt(name, digests):
    raw = (WAVE / name).read_bytes().replace(b"\r\n", b"\n")
    digests[name] = sha256(raw).hexdigest()
    return json.loads(raw)


def electron(native, threshold):
    allocation = threshold["allocation"]
    design = Matrix(allocation["material_work_rows"])
    w = Matrix(allocation["one_and_two_copy_site_work"])
    labels = allocation["energy_columns"]
    require(
        labels
        == [
            "double",
            "charged_lower",
            "neutral_upper",
            "birth_interaction",
            "joint_interaction",
        ],
        "The work reader changed its columns",
    )
    tag = Matrix([[0, 1, 0, 0, 0]])
    joint = Matrix([[0, 0, 0, 0, 1]])
    require(
        2 * design[0, :] - design[1, :] == joint,
        "Connected work no longer identifies the pair term",
    )
    reference = Matrix([allocation["sufficient_independent_reference_work_row"]])
    require(
        reference - design[0, :] == tag
        and design.col_join(tag).rank() == design.rank() + 1,
        "Incorrect sufficient or necessary independent reference",
    )
    charges = native["weak_constituents"]
    tally = {"repair": 0, "exchange": 0, "withhold": 0}
    for a, b in product(range(7), repeat=2):
        for name, terms in [
            ("repair", repair_terms(a, b)),
            ("exchange", [swap_term(a, b)]),
        ]:
            for term in terms:
                require(
                    charges[a] + charges[b] == charges[term.left] + charges[term.right],
                    "The conserved-stock alternative fails on a native transition",
                )
                tally[name] += 1
        tally["withhold"] += 1
    require(
        all(
            n == native["native_menus"][mode]["nonzero_branches"]
            for mode, n in tally.items()
        ),
        "The signed menu does not cover the Collider records",
    )
    readings = []
    for candidate in allocation["compatible_energy_assignments"][:2]:
        E = Matrix(candidate)
        require(
            design * E == w and (joint * E)[0] == 0,
            "Input assignment is excluded by the work data",
        )
        scale = Q(511, int((tag * E)[0]))
        readings.append(
            dict(
                assignment=candidate,
                keV_per_work_gap=str(scale),
                one_candidate_keV="511",
                separated_candidates_keV="1022",
                held_apparatus_gap_keV=str(scale * int(w[0])),
            )
        )
    require(
        readings[0]["held_apparatus_gap_keV"] != readings[1]["held_apparatus_gap_keV"],
        "Independent gap failed to distinguish the assignments",
    )
    return dict(
        birth=threshold["birth_owners"],
        native_branches=tally,
        rank=design.rank(),
        extra_independent_channels_for_this_balance=1,
        pair_interaction_from_work=str(2 * w[0] - w[1]),
        anchored_assignments=readings,
    )


def rim(modular):
    ref = Matrix(modular["reference_counts"])
    plus = Matrix(modular["positive_counts"])
    minus = Matrix(modular["negative_counts"])
    n = sum(ref)
    delta = plus - ref
    require(
        n == 132 and ref - minus == delta and all(v >= 0 for v in (*plus, *minus)),
        "The equal and opposite preparations changed",
    )
    require(
        all(sum(delta[i, :]) == sum(delta[:, i]) == 0 for i in range(3)),
        "A single guard distinguishes the source",
    )
    # dS/dt at the fixed ordinary preparation. Exponentiating n times
    # the response turns logs back into an exact product of integer counts.
    ratio = Q(1)
    for count, d in zip(ref, delta):
        if d:
            ratio *= Q(int(count)) ** (-int(d))
    require(
        ratio == 4 and modular["charge_in_units_log2"] == "1/66",
        "Modular response changed",
    )
    positive_mask = delta.applyfunc(lambda d: 1 if d > 0 else 0)
    mass = sum(max(0, int(d)) for d in delta)
    require(
        mass == 4 and sum(min(0, int(d)) for d in delta) == -mass, "Unbalanced source"
    )
    tv = Q(mass, int(n))

    # One candidate rim receipt must resolve exactly this interaction
    # contrast. A fixed offset and any sum of two single-guard readings cancel.
    def clicks(table):
        return str(Q(int(sum(positive_mask.multiply_elementwise(table))), int(n)))

    joined = modular["joined_contact"]
    require(
        modular["sharp_field_and_collar_law_equal"]
        and modular["touching_material_energy_contrast"] == 0,
        "Source already distinguishable by a matched control",
    )
    gap = 8 * Q(joined["load_squared_difference"]) + Q(
        joined["odd_probability_difference"]
    )
    require(
        str(gap) == joined["held_energy_difference"]
        and Q(joined["returned_difference"]) == 0,
        "The native joining or return control differs",
    )
    require(
        joined["conditional_enclosed_energy_contrasts"]["enclosed_work_store"]
        == ["0", "0", "0"],
        "The complete-energy rival changed",
    )
    return dict(
        guard_owners=modular["guard_owners"],
        source_change_over_132=[list(map(int, row)) for row in delta.tolist()],
        modular_derivative_in_log_two="1/66",
        maximum_binary_probability_contrast=str(tv),
        optimal_joint_clicks=dict(
            negative=clicks(minus), reference=clicks(ref), positive=clicks(plus)
        ),
        minimum_reader_span_in_eta_times_area_over_log_two=str(Q(1, 66) / tv),
        sufficient_combined_cold_error_in_log_two_strictly_below="1/264",
        joined_exchange_units=str(gap),
        enclosed_work_store_contrast="0",
    )


def shape(original):
    result = rings.read()
    require(
        result == original, "The frozen outer-ring selection or its readings changed"
    )
    tables = ROOT / "code/cosmology/rar_deep_regime/data"
    wanted = {g["name"]: g for g in original["galaxies"]}
    data = {name: {} for name in wanted}
    for line in (tables / "table2.dat").read_text().splitlines():
        name, _, r, v, dv, gas, disk, bulge, *_ = line.split()
        if name in data:
            r, v, dv, gas, disk, bulge = map(Q, (r, v, dv, gas, disk, bulge))
            b = gas * abs(gas) + disk * abs(disk) / 2 + Q(7, 10) * bulge * abs(bulge)
            data[name][r] = (v, dv, b)
    compatible = []
    gaps = []
    for name, reported in wanted.items():
        r, s = map(lambda x: Q(str(x)), reported["radii_kpc"])
        vi, di, bi = data[name][r]
        vo, do, bo = data[name][s]
        lower = s * ((vo - do) ** 2 - bo) / (r * ((vi + di) ** 2 - bi))
        upper = s * ((vo + do) ** 2 - bo) / (r * ((vi - di) ** 2 - bi))
        squared = (s / r) ** 3 * bo / bi
        keep = lower**2 <= squared <= upper**2
        require(
            keep == reported["baryon_square_root_compatible"],
            "Inconsistent independent ratio check",
        )
        if keep:
            compatible.append(name)
        else:
            gap = max(lower**2 / squared, squared / upper**2)
            gaps.append((gap, name, lower, upper, squared))
    gap, name, lo, hi, model = max(gaps)
    return dict(
        galaxies=len(wanted),
        compatible=len(compatible),
        outside=len(gaps),
        largest_squared_factor_needed=str(gap),
        largest_gap_galaxy=name,
        required_ratio_interval=list(map(str, (lo, hi))),
        profile_ratio_squared=str(model),
        baryon_convention="gas plus 0.5 stellar disk and 0.7 bulge, signed squared speeds",
        uncertainty="quoted speed errors only, fixed catalogue distance, inclination and baryons",
        table2_sha256=sha256(
            (tables / "table2.dat").read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest(),
    )


def run():
    hashes = {}
    native = receipt("row_02/electron_weighing/native.json", hashes)
    threshold = receipt("row_02/electron_weighing/threshold.json", hashes)
    source = receipt("experiments/modular_shell_response/result.json", hashes)
    survey = receipt("row_26/rim_capacity/receipt.json", hashes)
    require(
        native["manifest_sha256"]
        == threshold["manifest_sha256"]
        == source["modular"]["manifests"]["level202-r7904"],
        "Mismatched archive release",
    )
    shell = source["gravity"]["native_hop_shells"]
    resistances = {k: Q(v) for k, v in shell["effective_resistances"].items()}
    dilations = [
        resistances["2-4"] / resistances["1-2"],
        resistances["4-8"] / resistances["2-4"],
    ]
    require(
        shell["centre"] in source["modular"]["guard_owners"]
        and list(map(str, dilations))
        == [shell["first_dilation_ratio"], shell["second_dilation_ratio"]],
        "The guard and the shell transfer are not on the named aperture",
    )
    return dict(
        release=source["release"],
        manifest_sha256=source["modular"]["manifests"],
        inputs=hashes,
        electron=electron(native, threshold),
        proper_rim=rim(source["modular"]),
        paired_guard_preparation=guard_arms.read(source["modular"], survey),
        radial_transfer=dict(
            centre=shell["centre"],
            radii_in_hops=[1, 2, 4, 8],
            measured_drop_ratios=list(map(str, dilations)),
            inverse_square_drop_ratio="1/2",
        ),
        galactic_shape=shape(source["deep_outer_rings"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    actual = run()
    if args.verify:
        require(
            actual == json.loads((HERE / "comparisons.json").read_text()),
            "Source comparisons differ",
        )
        print(
            "Verified the electron reference, optimal guard contrast and all galaxy-pair tests."
        )
    else:
        print(json.dumps(actual, indent=2))

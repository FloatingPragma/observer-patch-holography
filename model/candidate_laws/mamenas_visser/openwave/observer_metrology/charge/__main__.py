"""Reproduce the two signed-force and kinetic-work detector histories."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_family_measurements.assignments.colour_matter import (
    __main__ as gateway,
)
from model.experiments.mamenas_visser_family_measurements.electron_prediction.identity import (
    __main__ as identity,
)
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
    actions,
)
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)

from . import balance, native


HERE = Path(__file__).resolve().parent
SEEDS = (714019, 714031)


def audited_gateway():
    data = json.loads((gateway.HERE / "results.json").read_bytes())
    old = data["source_excerpt"]
    return old, gateway.paths(old)


def enrolled_charge(ports, tape, sectors, s, rotations, rng):
    lots = {}
    for p in ports:
        basis, population, _ = identity.checked_source(tape, sectors, p, s)
        names = ("circular_positive", "axial", "circular_negative")
        launched = dict(zip(names, basis.T, strict=True))
        edge = next(e for e in candidate.LABELLING if p in e)
        native_rows = native.twin_signs(
            edge,
            sectors[p],
            launched,
            basis[:, 0],
            basis[:, 2],
            rotations[sectors[p]],
            rng,
        )
        for name, v in launched.items():
            native_rows["stocks"][name]["sector_balance"] = native.material_signs(
                sectors[p], v, rng
            )
        axial_mark = native_rows["stocks"]["axial"]["sector_balance"]["inferred_mark"]
        for name in ("circular_positive", "circular_negative"):
            measured_mark = native_rows["stocks"][name]["sector_balance"][
                "inferred_mark"
            ]
            native_rows["stocks"][name]["charge_against_axial"] = native.differences(
                measured_mark, axial_mark
            )
        native_rows["enrollment"] = native.counts(population, rng)
        for name, pp in zip(names, population, strict=True):
            # Four signed test cohorts per preparation, two polarities at each relative orientation.
            native_rows["stocks"][name]["source_refusals_signed_banks"] = [
                int(rng.negative_binomial(balance.SHOTS, min(float(pp), 1)))
                for _ in range(4)
            ]
        service, _ = rest.material(tape, p, sectors[p], s)
        native_rows["standing"] = {
            name: native.joint_rest_phase(service, basis[:, 1], v, pop, name, rng)
            for name, v, pop in zip(names, basis.T, population, strict=True)
        }
        lots[str(p)] = native_rows
    return lots


def run():
    raw, tape, sectors, ports, settings = identity.archive_inputs()
    old, paths = audited_gateway()
    host = list(paths[1][2])
    hole = list(paths[2][2])
    if sum(host) != 1 or sum(paths[2][2]) != 2:
        raise ValueError("gateway references")
    group = actions()
    rotations = [[R[k] for R in group] for k in (1, 2)]
    rest_data = json.loads((rest.HERE / "results.json").read_bytes())
    labs = []
    for seed, bits in zip(SEEDS, rest_data["clock_bits"], strict=True):
        rng = np.random.default_rng(seed)
        bits = np.array(bits)
        stop = int(np.flatnonzero(bits.cumsum() == 64)[0]) + 1
        cohort = {
            "seed": seed,
            "phase_clock_offers_64_ticks": stop,
            "one_mark_host_census": native.counts(np.full(3, 1 / 3), rng),
            "weighed_ports": enrolled_charge(
                ports, tape, sectors, settings[64], rotations, rng
            ),
            "gateway_polarimeters": {},
            "force": {},
        }
        unit = balance.read([1], [0, 0, 0], "distributed", rng)
        calibration = {
            "positive_unit": unit,
            "kinetic_clock_standards": {
                str(k): balance.rotor_bank({0: 1}, 1, k, True, rng, 0)
                for k in (-3, -2, -1, 0, 1, 2, 3)
            },
        }
        for key, word, ref in (
            ("unit_reversed", [0], [1, 1, 1]),
            ("zero", [1], [1, 1, 1]),
        ):
            row = balance.read(word, ref, "distributed", rng)
            row["calibrated"] = balance.in_units(row, unit)
            calibration[key] = row
        cohort["calibration"] = calibration
        records = [
            ("marked", [hole[hole.index(1)]]),
            ("clear", [host[host.index(0)]]),
            ("two_mark_triple", hole),
            ("one_mark_triple", host),
        ]
        for total in (1, 2):
            _, sites, word, vectors = paths[total]
            i = word.index(total - 1)
            port = sites[i][1]
            edge = next(e for e in candidate.LABELLING if port in e)
            plus = np.array([1, 1j, 0]) / np.sqrt(2)
            cohort["gateway_polarimeters"][str(total)] = {
                "site": sites[i],
                "material": native.material_signs(word[i], vectors[i], rng),
                "angular": native.twin_signs(
                    edge,
                    word[i],
                    {"returned": vectors[i]},
                    plus,
                    plus.conj(),
                    rotations[word[i]],
                    rng,
                ),
            }
        census = cohort["one_mark_host_census"]
        host_mean = (
            sum(bit * count for bit, count in zip(host, census, strict=True))
            / balance.SHOTS
        )
        host_rate = balance.interval(host_mean, balance.RADIUS)
        for meter in cohort["gateway_polarimeters"].values():
            meter["native_material_charge"] = native.differences(
                meter["material"]["inferred_mark"], host_rate
            )
        for key, word in records:
            for label, stock, ref in (
                ("matter", word, host),
                ("hole", [1 - x for x in word], hole),
            ):
                record = {}
                for arm in (
                    "distributed",
                    "same_slot",
                    "fresh_slots",
                    "off",
                    "without_replacement",
                ):
                    if arm == "without_replacement" and len(stock) == 1:
                        continue
                    entry = balance.read(stock, ref, arm, rng)
                    entry["calibrated"] = balance.in_units(entry, unit)
                    record[arm] = entry
                cohort["force"][key + "_" + label] = record
        spatial_seed = (184193, 184211)[len(labs)]
        spatial_rng = np.random.default_rng(spatial_seed)
        profiles = {
            "uniform": [1, 1, 1],
            "quarter_cos": [1, 0, -1],
            "quarter_sin": [0, 1, 0],
            "half_cos": [1, -1, 1],
            "cut": [0, 0, 0],
        }
        cohort["spatial_seed"] = spatial_seed
        cohort["spatial"] = {
            str(k): {
                setting: {
                    o: balance.spatial_record(
                        paths[k][2], host, weights, o, unit, spatial_rng
                    )
                    for o in ("forward", "reverse", "blind")
                }
                for setting, weights in profiles.items()
            }
            for k in (1, 2)
        }
        labs.append(cohort)
    return {
        "schema": "oph.mv.impulse-and-work.v1",
        "shots_per_bank": balance.SHOTS,
        "bernoulli_radius": balance.RADIUS,
        "charge_unit": "force on marked source against three blank slots",
        "source_sha256": sha256(raw).hexdigest(),
        "gateway_source_sha256": sha256(
            json.dumps(old, sort_keys=True).encode()
        ).hexdigest(),
        "public_contrast_mesh64": settings[64],
        "clock_bits": rest_data["clock_bits"],
        "gateway_words_and_sites": {
            str(k): {"word": list(paths[k][2]), "sites": paths[k][1]} for k in (1, 2)
        },
        "one_mark_host": host,
        "two_mark_hole_host": hole,
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-archive", type=Path)
    args = parser.parse_args()
    if args.verify_archive and (
        sphere.extract(args.verify_archive) != json.loads(sphere.EXCERPT.read_bytes())
        or gateway.extract(args.verify_archive) != audited_gateway()[0]
    ):
        raise SystemExit("Sphere source differs from mounted archive")
    result = json.dumps(run(), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    target = HERE / "results.json"
    if args.check:
        if target.read_text() != result:
            raise SystemExit("The impulse, energy and polarimeter records differ")
        print(
            "Both stations reproduced the signed impulses, independent work clocks and native return records."
        )
    else:
        target.write_text(result)


if __name__ == "__main__":
    main()

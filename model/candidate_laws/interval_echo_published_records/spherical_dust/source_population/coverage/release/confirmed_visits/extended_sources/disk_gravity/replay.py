"""Score the orbital records and certify directional bounds on their measured source maps."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor, sqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EXT = (
    HERE.parent
    if (HERE.parent / "disk_bounds.py").is_file()
    else HERE.parent / "extended_sources"
)
VISITS = (
    EXT.parent
    if (EXT.parent / "maps.json").is_file()
    else EXT.parent / "confirmed_visits"
)
CAL = "NGC3198"
CASES = ("fresh", "measured", "permanent", "one_galaxy_fit")


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def input_maps(source):
    maps = read(VISITS / "maps.json")
    if source == "radio":
        radio = read(HERE / "radio_maps.json")["maps"]
        assert radio.keys() == maps["maps"].keys()
        for name, row in maps["maps"].items():
            row.update({k: radio[name][k] for k in ("edges", "surface_msun_pc2")})
    return maps


def predictions(row, data, case, mode):
    values = data["cases"][case]
    if mode == "columns":
        extra = [
            i - o
            for i, o in zip(
                values["column_inward_speed_squared"],
                values["column_outward_speed_squared"],
                strict=True,
            )
        ]
    else:
        extra = values[
            "extra_speed_squared" if mode == "multipole" else "monopole_speed_squared"
        ]
    square = [b * b + g for b, g in zip(row["baryons_kms"], extra, strict=True)]
    return [sqrt(v) if v >= 0 else None for v in square]


def score(records):
    good = slow = fast = undefined = 0
    square = 0.0
    for model, observation, error in records:
        if model is None:
            undefined += 1
            continue
        square += (model - observation) ** 2
        if model < observation - 2 * error:
            slow += 1
        elif model > observation + 2 * error:
            fast += 1
        else:
            good += 1
    n = good + slow + fast
    return dict(
        within=good,
        below=slow,
        above=fast,
        no_circular_solution=undefined,
        rms_kms=round(sqrt(square / n), 6) if n else None,
    )


def ordinary_limits(maps):
    """Radii at which even zero extra inward acceleration exceeds the quoted speed interval."""
    outside = {}
    for name, row in maps.items():
        if name == CAL:
            continue
        rings = []
        for r, v, e, b in zip(
            row["radius_kpc"],
            row["observed_kms"],
            row["error_kms"],
            row["baryons_kms"],
            strict=True,
        ):
            upper = Fraction(str(v)) + 2 * Fraction(str(e))
            ordinary = Fraction(str(b))
            if ordinary > upper:
                rings.append(
                    dict(
                        radius_kpc=r,
                        ordinary_kms=b,
                        upper_kms=float(upper),
                        maximum_extra_squared_speed_in_milli=ceil(
                            1000 * (upper**2 - ordinary**2)
                        ),
                    )
                )
        if rings:
            outside[name] = rings
    return outside


def summaries(source):
    data = input_maps(source)
    prefix = "radio_" if source == "radio" else ""
    fine, coarse = (
        read(HERE / (prefix + name + ".json")) for name in ("refined", "standard")
    )
    for result in (fine, coarse):
        assert result["map_sha256"] == digest(VISITS / "maps.json")
        if source == "radio":
            assert result["radio_maps_sha256"] == digest(HERE / "radio_maps.json")
    output = {}
    for case in CASES:
        held = {key: [] for key in ("multipole", "columns", "monopole", "coarse")}
        per_galaxy = {}
        for name, row in data["maps"].items():
            v, e = row["observed_kms"], row["error_kms"]
            for mode in held:
                product = coarse if mode == "coarse" else fine
                method = "multipole" if mode == "coarse" else mode
                p = predictions(row, product["galaxies"][name], case, method)
                sample = list(zip(p, v, e, strict=True))
                if name != CAL:
                    held[mode].extend(sample)
                if mode == "multipole":
                    per_galaxy[name] = score(sample)
        assert len(held["multipole"]) == 332
        differences = {}
        for other in ("columns", "coarse"):
            pairs = zip(held[other], held["multipole"], strict=True)
            differences[other] = round(
                max(
                    abs(a[0] - b[0])
                    for a, b in pairs
                    if a[0] is not None and b[0] is not None
                ),
                6,
            )
        output[case] = dict(
            held={k: score(v) for k, v in held.items()},
            per_galaxy=per_galaxy,
            maximum_speed_difference_kms=differences,
        )
    return dict(
        calibration=fine["calibration"],
        original=fine["original"],
        cases=output,
        excludes_every_inward_addition_at_fixed_ordinary_force=ordinary_limits(
            data["maps"]
        ),
    )


def directional_job(args):
    name, row, G, conversions = args
    upper = runpy.run_path(str(HERE / "upper_bound.py"))
    step = Fraction(7, 100)
    geometry = upper["exposure_cells"](row, step)
    return name, {
        key: upper["certify"](row, G, low, high, step, geometry)
        for key, (low, high) in conversions.items()
    }


def directional_limits(source, workers):
    data = input_maps(source)
    prefix = "radio_" if source == "radio" else ""
    fine = read(HERE / (prefix + "refined.json"))
    conversions = {
        kind: (
            1000 * floor(fine[name]["m0"] / 1000),
            1000 * ceil(fine[name]["rho"] / 1000),
        )
        for kind, name in (("original", "original"), ("one_galaxy_fit", "calibration"))
    }
    result = {
        k: dict(lower_m0=a, upper_rho=b, galaxies={})
        for k, (a, b) in conversions.items()
    }
    jobs = [
        (name, row, Fraction(str(data["G"])), conversions)
        for name, row in data["maps"].items()
    ]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for galaxy, bounds in pool.map(directional_job, jobs):
            for name, value in bounds.items():
                result[name]["galaxies"][galaxy] = value
    return result


def process(path, result, write):
    if write:
        path.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    else:
        assert read(path) == result, path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", choices=("leroy", "radio"), default="leroy")
    parser.add_argument(
        "--check", choices=("orbits", "directions", "joint"), default="orbits"
    )
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    prefix = "radio_" if args.source == "radio" else ""
    if args.check == "orbits":
        result = summaries(args.source)
        process(HERE / (prefix + "scores.json"), result, args.write)
        for k, v in result["cases"].items():
            print(
                args.source,
                k,
                v["held"]["multipole"],
                v["maximum_speed_difference_kms"],
            )
    elif args.check == "directions":
        result = directional_limits(args.source, args.workers)
        process(HERE / (prefix + "direction_limits.json"), result, args.write)
        for k, v in result.items():
            print(
                args.source,
                k,
                {
                    n: len(r["deficient_radii_kpc"])
                    for n, r in v["galaxies"].items()
                    if n != CAL
                },
            )
    else:
        if args.source == "radio":
            parser.error(
                "The exterior-orbit proof requires the compact Leroy source map."
            )
        joint = runpy.run_path(str(HERE / "common_scales.py"))
        bound = joint["cluster_meter"](read(EXT / "inputs.json"), EXT)
        result = joint["scale_exclusion"](input_maps("leroy"), bound)
        process(HERE / "joint_limits.json", result, args.write)
        print(result["lower_end"], len(result["middle"]), result["upper_end"])

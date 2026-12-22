"""Forecast equatorial orbital speeds on all ten measured disks with common source conversions."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ... import astronomy as prior
from .field import DiskField, truncation
from .gravity import Multipoles, rays

HERE = Path(__file__).resolve().parent
MAP = HERE.parent.parent / "maps.json"
CAL = prior.CAL
LEVELS = {
    "standard": (
        dict(
            grid_step=0.20,
            rel_step=0.055,
            bin_step=0.055,
            clock_step=0.10,
            extent=640.0,
        ),
        dict(lmax=48, angular=76, radial_step=0.35, order=3, radial_ratio=0.065),
    ),
    "refined": (
        dict(
            grid_step=0.12,
            rel_step=0.036,
            bin_step=0.029,
            clock_step=0.058,
            extent=1080.0,
        ),
        dict(lmax=76, angular=120, radial_step=0.23, order=4, radial_ratio=0.043),
    ),
}
HISTORIES = ("fresh", "measured", "permanent")


def read(p):
    return json.loads(p.read_bytes())


def store_number(x):
    return np.round(x, 6).tolist()


def arrays_close(a, b):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(arrays_close(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(
            arrays_close(x, y) for x, y in zip(a, b, strict=True)
        )
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return bool(np.isclose(a, b, atol=4e-5, rtol=1e-6))
    return a == b


class RotationCalibration:
    def __init__(self, field, force, G):
        self.field = field
        self.force = force
        self.G = G
        self.baryon = np.asarray(field.row["baryons_kms"])
        self.observed = np.asarray(field.row["observed_kms"])
        self.error = np.asarray(field.row["error_kms"])

    def kernel(self, L, mass, deep):
        assert L == 23 and not deep
        d = self.field.density(mass, "measured")
        return self.G * (self.force.full @ d.ravel())


def model(level, verbose=False, source="leroy"):
    data = read(MAP)
    if source == "radio":
        radio_file = HERE / "radio_maps.json"
        extra = read(radio_file)["maps"]
        assert data["maps"].keys() == extra.keys()
        for name, row in data["maps"].items():
            row.update({key: extra[name][key] for key in ("edges", "surface_msun_pc2")})
    elif source != "leroy":
        raise ValueError(source)
    previous = read(HERE.parent / "forecasts.json")["fits"]["measured_lifetime"]
    G = data["G"]
    opts, gr = LEVELS[level]
    rows = {}
    for name in [CAL, *(n for n in data["maps"] if n != CAL)]:
        row = data["maps"][name]
        radii = np.asarray(row["radius_kpc"])
        field = DiskField(row, **opts)
        force = Multipoles(field, radii, **gr)
        if name == CAL:
            m0, score, rho = prior.calibrate(RotationCalibration(field, force, G), 23)
            assert isinstance(m0, (float, np.floating)) and rho > 0
            cal = dict(m0=float(m0), rho=rho, weighted_squared_speed_score=score)
            if verbose:
                print(level, "calibration", cal, flush=True)
        f0 = previous["m0"]
        d0 = previous["rho"]
        cases = {}
        levels = []
        for history in HISTORIES:
            A = field.density(f0, history)
            x, m = force.apply(A)
            levels.append(A)
            cases[history] = dict(
                extra_speed_squared=store_number(G * d0 * x),
                monopole_speed_squared=store_number(G * d0 * m),
            )
        A = field.density(cal["m0"], "measured")
        levels.append(A)
        x, m = force.apply(A)
        cases["one_galaxy_fit"] = dict(
            extra_speed_squared=store_number(G * cal["rho"] * x),
            monopole_speed_squared=store_number(G * cal["rho"] * m),
        )
        assert np.all(levels[2] <= levels[1] + 1e-12) and np.all(
            levels[1] <= levels[0] + 4e-4
        )
        if level == "refined":
            # Keep the signed columns, including both limiting lifetimes, for each ring.
            ray = rays(
                field,
                radii,
                levels,
                directions=32,
                azimuths=26,
                ray_step=0.32,
                ray_ratio=0.043,
            )
            for j, namecase in enumerate((*HISTORIES, "one_galaxy_fit")):
                norm = G * (cal["rho"] if j == 3 else d0)
                cases[namecase]["column_inward_speed_squared"] = store_number(
                    norm * ray[:, 0, j]
                )
                cases[namecase]["column_outward_speed_squared"] = store_number(
                    norm * ray[:, 1, j]
                )
        rows[name] = dict(
            cases=cases,
            source_mass_msun=field.mass,
            tail_speed_squared_limit=[
                truncation(
                    field.mass, mu, rh, opts["extent"], max(radii), row["edges"][-1], G
                )
                for mu, rh in ((f0, d0), (cal["m0"], cal["rho"]))
            ],
        )
        if verbose:
            print(level, name, "complete", flush=True)
    result = dict(
        resolution=level,
        source=opts,
        gravity=gr,
        calibration=cal,
        original=dict(m0=f0, rho=d0),
        galaxies=rows,
        map_sha256=sha256(MAP.read_bytes()).hexdigest(),
    )
    if source == "radio":
        result["radio_maps_sha256"] = sha256(radio_file.read_bytes()).hexdigest()
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--resolution", choices=tuple(LEVELS), default="refined")
    p.add_argument("--source", choices=("leroy", "radio"), default="leroy")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    d = model(args.resolution, verbose=True, source=args.source)
    prefix = "radio_" if args.source == "radio" else ""
    dest = HERE / (prefix + args.resolution + ".json")
    if args.write:
        dest.write_text(json.dumps(d, indent=1, allow_nan=False) + "\n")
    else:
        assert arrays_close(d, read(dest)), "directional predictions changed"


if __name__ == "__main__":
    main()

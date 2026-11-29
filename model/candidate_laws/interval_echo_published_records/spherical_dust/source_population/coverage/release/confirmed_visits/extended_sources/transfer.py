"""Transfer two fully specified visit histories to independent ordinary-matter profiles."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .. import astronomy as prior
from . import apertures
from .spatial_transfer import Shells, VisitProfile, cgm_shells

HERE = Path(__file__).resolve().parent
LENGTH = 23
CALIBRATOR = "NGC3198"
PHYSICAL = "a0.8/v4/L23/finite"
DEFAULT = dict(step=0.019, clock_step=0.05, order=4)
FINE = dict(step=0.009, clock_step=0.025, order=6)


def disk_source(row):
    edges = np.asarray(row["edges"])
    masses = np.pi * np.diff(edges**2) * 1e6 * np.asarray(row["surface_msun_pc2"])
    return Shells(edges, masses, power=1)


class Disk:
    def __init__(self, row, source=None, accuracy=None, history="fixed"):
        self.history = history
        self.radius = np.array(row["radius_kpc"])
        self.observed = np.array(row["observed_kms"])
        self.error = np.array(row["error_kms"])
        self.baryon = np.array(row["baryons_kms"])
        self.profile = VisitProfile(
            disk_source(row) if source is None else source,
            self.radius,
            **(accuracy or DEFAULT),
        )

    def kernel(self, L, m0, deep):
        """Persistent inventory on the ordinary calibrator, including both limiting fits."""
        assert not deep and L == LENGTH
        return prior.G * self.profile.mass(m0, self.history) / self.radius

    def speeds(self, m0, rho, history, index=1):
        extra = self.profile.mass(m0, history, index) * rho
        return np.sqrt(self.baryon**2 + prior.G * extra / self.radius)


def calibrations(row, published):
    disk = Disk(row, accuracy=FINE)
    m0, score, rho = prior.calibrate(disk, LENGTH)
    assert isinstance(m0, (float, np.floating)) and rho > 0
    disk.history = "renewed"
    renewed_m0, renewed_score, renewed_rho = prior.calibrate(disk, LENGTH)
    assert isinstance(renewed_m0, (float, np.floating)) and renewed_rho > 0
    return dict(
        fresh=dict(
            history="fresh",
            m0=published["emitter_mass_msun"],
            rho=published["density_coefficient"],
            score=published["calibration_score"],
        ),
        same_scale_fixed=dict(
            history="fixed",
            m0=published["emitter_mass_msun"],
            rho=published["density_coefficient"],
        ),
        measured_lifetime=dict(
            history="renewed",
            m0=published["emitter_mass_msun"],
            rho=published["density_coefficient"],
        ),
        calibrated_lifetime=dict(
            history="renewed",
            m0=float(renewed_m0),
            rho=renewed_rho,
            score=renewed_score,
        ),
        calibrated_fixed=dict(history="fixed", m0=float(m0), rho=rho, score=score),
    )


def disk_results(rows, fits, published):
    held = {k: [[], [], []] for k in fits}
    readings = {}
    reference_error = 0.0
    for name, row in rows.items():
        disk = Disk(row)
        cases = {}
        for key, fit in fits.items():
            speeds = [
                disk.speeds(fit["m0"], fit["rho"], fit["history"], j) for j in range(3)
            ]
            assert np.all(speeds[0] <= speeds[1] + 1e-10)
            assert np.all(speeds[1] <= speeds[2] + 1e-10)
            cases[key] = dict(
                predicted_kms=speeds[1].tolist(),
                summary=prior.summary(speeds[1], disk.observed, disk.error),
            )
            if name != CALIBRATOR:
                for joint, v in zip(held[key], speeds, strict=True):
                    joint.extend(v)
            if key == "fresh":
                original = published["by_galaxy"][name]["predicted"]
                reference_error = max(
                    reference_error, float(max(abs(speeds[1] - original)))
                )
        readings[name] = cases
    observed = np.concatenate(
        [r["observed_kms"] for n, r in rows.items() if n != CALIBRATOR]
    )
    error = np.concatenate([r["error_kms"] for n, r in rows.items() if n != CALIBRATOR])
    summary = {}
    for key, values in held.items():
        low, mid, high = np.asarray(values)
        summary[key] = dict(
            **prior.summary(mid, observed, error),
            guaranteed_within_two_over_kernel_bracket=int(
                np.count_nonzero(
                    (low >= observed - 2 * error) & (high <= observed + 2 * error)
                )
            ),
            possible_within_two_over_kernel_bracket=int(
                np.count_nonzero(
                    (low <= observed + 2 * error) & (high >= observed - 2 * error)
                )
            ),
        )
    return dict(
        galaxies=readings,
        held=summary,
        max_fresh_difference_from_independent_integral_kms=reference_error,
    )


def optical_sources(row, gas):
    inside = disk_source(row)
    assert inside.edges[-1] == 17 and gas["distance_mpc"] == 14.1
    samples = np.array(gas["enclosed_atomic_He_msun"])
    samples = samples[(samples[:, 0] >= 20) & (samples[:, 0] <= 50)]
    assert samples[0, 0] == 20 and samples[-1, 0] == 49.19
    new_edges = np.unique(np.r_[samples[:, 0], 30.0])
    cumulative = np.interp(new_edges**2, samples[:, 0] ** 2, samples[:, 1])
    annuli = np.diff(cumulative)
    edges = np.r_[inside.edges, new_edges]
    inner = np.diff(inside.primitive[1])
    return {
        tag: Shells(edges, np.r_[inner, 0, annuli * (1 + stars)], power=1)
        for tag, stars in (
            ("radio_gas_only", 0),
            ("ratio_inside_30", 3 * (new_edges[1:] <= 30)),
            ("ratio_through_49", 3),
        )
    }


def outer_disk(row, gas, optical, fits):
    keep = np.array(row["radius_kpc"]) >= 20
    obs, err, r = (
        np.array(row[k])[keep] for k in ("observed_kms", "error_kms", "radius_kpc")
    )
    out = {}
    for name, source in optical_sources(row, gas).items():
        disk = Disk(row, source, FINE)
        cases = {}
        for key, f in fits.items():
            v = disk.speeds(f["m0"], f["rho"], f["history"])[keep]
            result = dict(
                predicted_kms=v.tolist(),
                mapped_rings=prior.summary(
                    v[r <= 49.19], obs[r <= 49.19], err[r <= 49.19]
                ),
                beyond_map=prior.summary(v[r > 49.19], obs[r > 49.19], err[r > 49.19]),
            )
            if name == "ratio_inside_30":
                # Subadditivity and Corollary 4.14 bound the marginal storage at any placement.
                stars = optical["stellar_normalization_check"][
                    "published_outer_stars_plus_two_errors_msun"
                ]
                gain = 16 * np.pi * LENGTH * 0.25 * 0.8**3 * f["rho"] / (3 * f["m0"])
                cap = np.sqrt(
                    disk.speeds(f["m0"], f["rho"], f["history"], 2)[keep] ** 2
                    + prior.G * gain * stars / r
                )
                result["max_with_published_stars_kms"] = cap.tolist()
                result["below_even_with_outer_stars"] = (
                    r[cap < obs - 2 * err]
                ).tolist()
            cases[key] = result
        out[name] = dict(input_mass_msun=source.total, forecasts=cases)
    return dict(
        radius_kpc=r.tolist(),
        observed_kms=obs.tolist(),
        error_kms=err.tolist(),
        optical_registration=optical["stellar_normalization_check"],
        cases=out,
    )


def gas_source(bins):
    edges = np.unique(np.r_[0.0, [x[0] for x in bins], [x[1] for x in bins]])
    density = np.zeros(len(edges) - 1)
    for lo, hi, ne, _, _ in bins:
        i, j = np.searchsorted(edges, [lo, hi])
        assert np.all(density[i:j] == 0)
        density[i:j] = apertures.UNIT_M3 * ne
    return Shells(edges, 4 * np.pi / 3 * np.diff(edges**3) * density, power=2)


def cluster_forecasts(data, fits):
    results = {}
    for name, row in data["clusters"].items():
        bins, centre = apertures.gas_bins(name, row)
        sep = apertures.offset_kpc(
            row["redshift"], centre, [row["ra_deg"], row["dec_deg"]]
        )
        R = 1000 * row["radius_mpc"][0]
        targets = np.array([R - sep, R, R + sep])
        source = gas_source(bins)
        p = VisitProfile(source, targets, radial_step=20, **DEFAULT)
        refined = VisitProfile(source, targets, radial_step=10, **FINE)
        gas = source.moments(targets, 0)
        cases = {}
        for key, f in fits.items():
            values = [
                (gas + f["rho"] * p.mass(f["m0"], f["history"], i)) for i in range(3)
            ]
            fine_mass = gas[1] + f["rho"] * refined.mass(f["m0"], f["history"])[1]
            cases[key] = dict(
                xray_center_msun=float(values[1][1]),
                refined_central_mass_msun=float(fine_mass),
                centre_and_kernel_range_msun=[
                    float(values[0][0]),
                    float(values[2][-1]),
                ],
            )
        results[name] = dict(
            lens_aperture_mpc=row["radius_mpc"],
            lens_mass_1e14_msun=row["aperture_mass_1e14_msun"],
            centre_separation_kpc=sep,
            gas_at_xray_center_msun=float(gas[1]),
            cases=cases,
        )
    return results


def gas_stacks(data, maps, fits):
    r = maps["lens"]["radius_kpc"]
    result = {}
    for name, row in data["cgm"].items():
        cases = {}
        for sigma in (-1, 0, 1):
            source, rvir, gas = cgm_shells(row, sigma)
            p = VisitProfile(source, [r], radial_step=6, **DEFAULT)
            ordinary = float(source.centre + source.moments(r, 0))
            cases[str(sigma)] = dict(
                ordinary_msun=ordinary,
                virial_radius_kpc=rvir,
                input_hot_gas_msun=gas,
                forecasts_kms={
                    key: float(
                        np.sqrt(
                            prior.G
                            * (ordinary + f["rho"] * p.mass(f["m0"], f["history"])[0])
                            / r
                        )
                    )
                    for key, f in fits.items()
                },
            )
        star = row["median_stellar_mass_msun"]
        hydrogen = 0.75 - 38.2 * (star / 1.5e24) ** 0.22
        masses = {
            "early": star * (1 + 10 ** (-5.414) * star**0.47),
            "late": star * (1 + (11550 * star ** (-0.46) + 0.07) / hydrogen),
        }
        edges = 10.0 ** np.asarray(maps["log_mass_edges"])

        def match(mass):
            i = int(np.searchsorted(edges, mass, side="right") - 1)
            return (
                dict(
                    bin=i + 1, observed_stat_sys_kms=maps["lens"]["v_stat_syst_kms"][i]
                )
                if 0 <= i < len(edges) - 1
                else None
            )

        result[name] = dict(
            ordinary_mass_proxy_msun=masses,
            nominal_lens_bins={k: match(m) for k, m in masses.items()},
            cases=cases,
        )
    return result


def kernel_controls():
    from .spatial_transfer import renewal_exponent

    radius = 3.0
    sphere = Shells([0, radius], [4 * np.pi * radius**3 / 3], 2, centre=2.0)
    for r in (0.1, 0.8, 2.9, 3.0, 4.0, 7.0):
        distances = np.array([0.3, 0.8, 2.9, 3.0, 4.0, 8.0])
        exact = []
        for d in distances:
            if d + r <= radius or r + radius <= d:
                volume = 4 * np.pi * min(d, radius) ** 3 / 3
            elif r >= radius + d:
                volume = 0.0
            else:
                volume = (
                    np.pi
                    * (radius + d - r) ** 2
                    * (r * r + 2 * r * (radius + d) - 3 * (radius - d) ** 2)
                    / (12 * r)
                )
            exact.append(volume + 2 * (d >= r))
        np.testing.assert_allclose(
            sphere.nearby([r], distances)[0], exact, atol=1e-10, rtol=1e-10
        )
    for a in (0.0001, 0.06, 0.25):
        for t in (1, 2, 11, 126):
            f = total = 0.0
            for i in range(t):
                f = a + 0.75 * (1 - a) * f
                total += 0.25 * f if i < t - 1 else f
            assert abs(total - renewal_exponent(a, t, 0.75)) < 1e-12


def run():
    kernel_controls()
    maps = json.loads((prior.HERE / "maps.json").read_bytes())
    # Validate the enrolled source inputs against the original public astronomy tables.
    assert maps == prior.load()
    published = json.loads((prior.HERE / "galaxies.json").read_bytes())[PHYSICAL]
    data = json.loads((HERE / "inputs.json").read_bytes())
    fits = calibrations(maps["maps"][CALIBRATOR], published)
    from cosmology.paid_trail_bao import __file__ as bao

    extra = Path(bao).parent
    gas = json.loads((extra / "dragonfly_gas.json").read_bytes())
    optical = json.loads((extra / "dragonfly_profile.json").read_bytes())
    inventory = data["optical_inventory"]
    assert (
        inventory["outer_stellar_mass_msun"] + 2 * inventory["quoted_error_msun"]
        == optical["stellar_normalization_check"][
            "published_outer_stars_plus_two_errors_msun"
        ]
    )
    files = [
        prior.HERE / "maps.json",
        prior.HERE / "galaxies.json",
        HERE / "inputs.json",
        extra / "dragonfly_gas.json",
        extra / "dragonfly_profile.json",
    ]
    return dict(
        input_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in files},
        fits=fits,
        disks=disk_results(maps["maps"], fits, published),
        outer_disk=outer_disk(maps["maps"]["NGC2841"], gas, optical, fits),
        clusters=cluster_forecasts(data, fits),
        gas_stacks=gas_stacks(data, maps, fits),
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run()
    path = HERE / "forecasts.json"
    if args.write:
        path.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    else:
        assert result == json.loads(path.read_bytes())
    print(
        json.dumps(
            {
                "calibrations": result["fits"],
                "held": result["disks"]["held"],
                "ordinary_galaxy_check_kms": result["disks"][
                    "max_fresh_difference_from_independent_integral_kms"
                ],
            },
            indent=1,
        )
    )


if __name__ == "__main__":
    main()

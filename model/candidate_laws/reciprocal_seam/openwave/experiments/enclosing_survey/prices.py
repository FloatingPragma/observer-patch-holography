"""How much can stock variation buy if the entire accepted record is charged?"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import log, sqrt
from runpy import run_path

import numpy as np

from ..screen_population import forecast
from ..star_source.chart import require
from ...row_19.active_profile import horizon, screen_fraction
from .read import HERE, SOURCE

DATA = horizon.COSMOLOGY / "rar_deep_regime"
FILES = [
    "86771a7f9f7af768ba7932dc57c6a9d81de16a287d98f4cd49bd2b4fb2a42c5c",
    "7d027e515441c6b4ebbf6aadee0327e6ad81156c4e8b151af2f6d62cb44c3962",
]


def trials():
    return [
        (k, b, c) for k in range(3) for b in range(7) for c in range(7) if k or not b
    ]


def gain(values):
    """Variance accessible to this direction at uniform accepted words."""
    mean = sum(values, F(0)) / len(values)
    z = [s - mean for s in values]
    variance = sum(t * t for t in z) / len(values)
    response = sum(
        t * (k == 0) for t, (k, _, _) in zip(z, trials(), strict=True)
    ) / len(values)
    return response * response / variance


def price(k, b, c):
    # Independent contact reconstruction, after the first strict service.
    q = (0, 1, 1, 1, 0, -3, -3)
    parked = (0, b, c)[k]
    spare = (c, c, b)[k]
    closed = 16 * int(parked in (0, 6)) + int(parked != 4) + F(q[parked] ** 2, 36)
    additional = (
        24 * int(spare in (0, 6))
        + int(spare != 4)
        + F(1, 2)
        - F(int(spare in (4, 5)), 4)
        + (F(q[spare]) - F(3, 2)) ** 2 / 36
    )
    return F(29, 16) + closed + additional


def work_bound(obs):
    # Project onto the 49 input classes and hold the regional mean fixed.
    energy = [price(*entry) for entry in obs]

    def center(xs):
        return [z - sum(xs) / len(xs) for z in xs]

    x = center([F(int(b == 0), 3) for k, b, c in obs])
    work = center(
        [
            sum(price(j, b, c) for j in range(3) if j or not b) / (2 + int(b == 0))
            for k, b, c in obs
        ]
    )

    def dot(xs, ys):
        return sum(a * b for a, b in zip(xs, ys, strict=True)) / len(xs)

    g = dot(x, work) / dot(work, work)
    z = [a - g * b for a, b in zip(x, work, strict=True)]
    require(dot(z, energy) == 0 and dot(z, z) == gain(z), "Orthogonality")
    require(gain(z) == F(341239322, 24900838425), "Work projection changed")
    return gain(z)


def rates():
    original = json.loads(SOURCE.read_text())
    tag = original["panels"][0]["stock_transfer"]
    B, C = tag["B"], tag["C"]
    obs = trials()
    mask = gain([int(k == 0) for k, b, c in obs])
    inputs = gain([int(b == 0) for k, b, c in obs])
    charge = gain([int(b == 0) - int(b == 4) for k, b, c in obs])
    transfer = gain([B[b] + C[c] for k, b, c in obs])
    require(mask == F(14, 225) and inputs == F(4, 225), "Projection normalization")
    # Orthogonality to every function of the input pair, a direct check
    # that no mask-independent choice can improve the leading bound.
    for i in range(7):
        for j in range(7):
            require(
                sum(3 * (k == 0) - (b == 0) for k, b, c in obs if (b, c) == (i, j))
                == 0,
                "Pair score",
            )
    return dict(
        mask=mask,
        inputs=inputs,
        matched_regional_work=work_bound(obs),
        neutral_exchange=charge,
        energy_calibrated=transfer,
        fixed_vacancy=F(0),
    )


def sparc():
    for i, digest in enumerate(FILES, 1):
        require(
            sha256((DATA / f"data/table{i}.dat").read_bytes()).hexdigest() == digest,
            "SPARC input",
        )
    run = run_path(str(DATA / "rar_deep_regime_diagnostic.py"))
    values = run["accelerations"](run["read_table1"](), run["read_table2"]())
    keep = values["g_bar"] < 1.2e-11
    g, o, n = [values[k][keep] for k in ["g_bar", "g_obs", "names"]]
    names, groups, counts = np.unique(n, return_inverse=True, return_counts=True)
    require(len(names) == 115 and len(g) == 960, "Deep rings changed")
    return g, o, names, groups, counts


def rotation(rings, scale, sign):
    g, o, names, groups, counts = rings
    forecast_g = g + sign * np.sqrt(scale * g)
    use = forecast_g > 0
    if not use.all():
        return dict(nonpositive=int((~use).sum()))
    residual = np.log10(o / forecast_g)
    mse = np.bincount(groups, weights=residual**2) / counts
    bias = np.bincount(groups, weights=residual) / counts
    return dict(
        rms_dex=float(np.sqrt(mse.mean())),
        bias_dex=float(bias.mean()),
        galaxies_rms_below_0_1_dex=int(sum(mse < 0.01)),
        by_galaxy={
            name: [int(count), float(mean), sqrt(error)]
            for name, count, mean, error in zip(names, counts, bias, mse, strict=True)
        },
    )


DWARF_HASH = "200a233b8398dfc55255a1b144eb331f7ba46a70cc9187f6912b5ab1404f74cc"


def dwarfs(orbit):
    data = (DATA / "udg_transfer/observations.json").read_bytes()
    require(sha256(data).hexdigest() == DWARF_HASH, "Dwarf table changed")
    series = {}
    for agc, _, _, mass, error, v, low, high in json.loads(data)["table"]:
        limiting = (10**mass * forecast.GM_SUN * orbit) ** 0.25 / 1000
        series[str(agc)] = dict(
            speed_kms=v,
            reported_range_kms=[v - low, v + high],
            limiting_kms=limiting,
            low_mass_limit=limiting * 10 ** (-error / 4),
        )
    return series


def complete_case(var, w, rings, profiles, radius):
    a = F(29, 15)
    c = forecast.C
    response = 9 * log(7) * float(var / a) * c * c / radius
    orbit = response * (1 + w) ** 2
    optical = response * (1 + w / 2) ** 2
    speeds = {}
    for galaxy in forecast.galaxies():
        gm = forecast.GM_SUN * (
            galaxy["helium_hi_msun"] + 0.8 * galaxy["stellar_unit_msun"]
        )
        speeds[galaxy["name"]] = (
            sqrt(gm / (forecast.KPC * galaxy["radius_kpc"]) + sqrt(gm * orbit)) / 1000
        )
    return dict(
        leading_spatial_scale=response,
        orbit_scale=orbit,
        shear_scale=optical,
        deep=rotation(rings, orbit, 1),
        negative=rotation(rings, orbit, -1) if orbit else {},
        total_kms=speeds,
        diffuse_limit=dwarfs(orbit),
        shear={
            k: screen_fraction.shear(profiles[k], optical)
            for k in ("KiDS-bright", "GAMA")
        },
    )


def run():
    v = rates()
    source = horizon.LENSES.read_bytes()
    require(sha256(source).hexdigest() == horizon.LENS_PIN, "Shear input")
    profiles = json.loads(source)["profiles"]
    radius = float(run_path(str(horizon.SCREEN))["report"]()["level202"]["R_dS_m"])
    rings = sparc()
    comparisons = {}
    for name, variance in v.items():
        comparisons[name] = dict(
            variance=str(variance),
            cold=complete_case(variance, 0, rings, profiles, radius),
            paired=complete_case(variance, -0.5, rings, profiles, radius),
        )
    return forecast.precision(
        dict(
            tables=FILES,
            diffuse=DWARF_HASH,
            lens=horizon.LENS_PIN,
            orbit=forecast.RAW,
            cut=forecast.ENROLLED,
            radius_m=radius,
            accepted=len(trials()),
            galaxies=len(rings[2]),
            deep_rings=len(rings[0]),
            records="[ring count, mean observed minus predicted dex, rms dex]",
            comparisons=comparisons,
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        require(data == (HERE / "prices.json").read_text(), "Recheck differences")
        print(
            "Verified mask, stock and calibrated sources on 960 rings, three exterior orbits and two lens samples."
        )
    else:
        print(data, end="")

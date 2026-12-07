"""Check the frozen discrete vacuum levels against late-time distance measurements."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import NormalDist
from urllib.request import urlopen

from discrete_spherical_refinement import report

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "runtime/independent_levels.json"
LENS_COMMIT = "d7f38db341f68be1df0d9ac1fc528c45113f94cf"
SOURCE = f"https://raw.githubusercontent.com/TDCOSMO/TDCOSMO2025_public/{LENS_COMMIT}/chains_export/"
CHAINS = {
    "ULambdaCDM1": (
        "TDCOSMO",
        "96f96ca0c1eb2ad8b7fd1bba0f7ea7c945179c3e553d03322eeee0a8ec632af3",
    ),
    "LambdaCDM1a": (
        "TDCOSMO + Pantheon+",
        "c46bf18d72b03835c1c1cc9bc5b38a752e3e3185d5beaf3833fe750e6c6ef161",
    ),
    "LambdaCDM1b": (
        "TDCOSMO + Pantheon+ + SLACS",
        "5a04e219bbabfc8d16b3448731a35d592d4bd132e30ddf75fb8dde6659ab2acd",
    ),
}
QUANTILES = (0.025, 0.5, 0.975)
OMEGA = 0.334
SIGMA_OMEGA = 0.018


def census(interval, rate):
    """Invert the monotone hierarchy on all nonnegative integer levels."""
    low, high = interval
    if not 0 < low <= high:
        raise ValueError("A positive vacuum-rate interval is needed")
    lower = max(0, math.ceil(202 + math.log2(rate / high)))
    upper = math.floor(202 + math.log2(rate / low))
    return list(range(lower, upper + 1))


def transform(hlo, hhi, olo, ohi):
    return [hlo * math.sqrt(1 - ohi), hhi * math.sqrt(1 - olo)]


def chain_summary(directory, download):
    import h5py
    import numpy as np

    results = {}
    for name, (dataset, digest) in CHAINS.items():
        file = directory / (name + ".h5")
        if download and not file.exists():
            raw = urlopen(SOURCE + file.name, timeout=45).read()
            if sha256(raw).hexdigest() != digest:
                raise ValueError("Download digest changed")
            file.write_bytes(raw)
        if sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected {name} release")
        with h5py.File(file) as data:
            if data.attrs["dataset"] != dataset:
                raise ValueError("Wrong data combination")
            names = [key.decode() for key in data["parameters"][:]]
            samples = data["samples"]
            h = samples[:, names.index("h0")].astype("float64")
            om = samples[:, names.index("om")].astype("float64")
            vacuum = h * np.sqrt(1 - om)
            results[name] = dict(
                dataset=dataset,
                sha256=digest,
                draws=len(h),
                h0_16_50_84=np.quantile(h, [0.16, 0.5, 0.84]).tolist(),
                H_vacuum_quantiles=np.quantile(vacuum, QUANTILES).tolist(),
            )
    return results


def run(chains):
    frozen = report()["level202"]
    rate = float(frozen["H_dS_km_s_Mpc"])
    # Both positive observables have monotone transformations. Two marginal
    # 97.5% Gaussian-summary intervals have at least 95% joint coverage under
    # that approximation for any dependence between the two measurements.
    z = NormalDist().inv_cdf(1 - 0.025 / 2)
    olo, ohi = OMEGA - z * SIGMA_OMEGA, OMEGA + z * SIGMA_OMEGA
    data = {}
    for name, h, sigma in (
        ("maser", 73.9, 3.0),
        ("local_distance_network", 73.50, 0.81),
    ):
        interval = transform(h - z * sigma, h + z * sigma, olo, ohi)
        data[name] = dict(
            h0=h,
            uncertainty=sigma,
            vacuum_interval=interval,
            compatible_levels=census(interval, rate),
            matter_required_at_central_H0=1 - (rate / h) ** 2,
        )
    # This rectangle uses the published asymmetric one-sigma siren limits;
    # it is a compatibility comparison, without a joint 95% interpretation.
    s = transform(70.3 - 5, 70.3 + 5.3, OMEGA - SIGMA_OMEGA, OMEGA + SIGMA_OMEGA)
    lens = {}
    for name, values in chains.items():
        a, _, b = values["H_vacuum_quantiles"]
        lens[name] = census((a, b), rate)
    required = 1 - (rate / 73.50) ** 2
    return dict(
        conditional_Lambda_m2=float(frozen["Lambda_m_minus_2"]),
        conditional_vacuum_rate=rate,
        omega_m_supernovae=OMEGA,
        omega_m_sigma=SIGMA_OMEGA,
        adopted_branch="flat dust plus constant vacuum",
        predicted_H0_at_supernova_shape={
            str(i): rate * 2 ** (202 - i) / math.sqrt(1 - OMEGA)
            for i in (201, 202, 203)
        },
        H0_at_L202_shape_97_5=[rate / math.sqrt(1 - olo), rate / math.sqrt(1 - ohi)],
        lens_release=LENS_COMMIT,
        lens_quantile_probabilities=QUANTILES,
        lens_chains=chains,
        admitted_by_lens_interval=lens,
        gaussian_summary_checks=data,
        siren_and_SN_reported_68pct_marginal_rectangle=s,
        siren_rectangle_levels=census(s, rate),
        matter_required_at_local_network_centre=required,
        references=dict(
            lensing="https://arxiv.org/abs/2506.03023",
            supernovae="https://arxiv.org/abs/2202.04077",
            maser="https://arxiv.org/abs/2001.09213",
            siren="https://doi.org/10.1038/s41550-019-0820-1",
            local_distance_network="https://arxiv.org/abs/2510.23823",
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--chains",
        type=Path,
        help="recompute exact quantiles from the three original HDF5 chains",
    )
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if (args.download or args.write) and not args.chains:
        parser.error("--chains is required for download and write")
    if args.chains:
        if args.download:
            args.chains.mkdir(parents=True, exist_ok=True)
        chains = chain_summary(args.chains, args.download)
    else:
        chains = json.loads(OUTPUT.read_text())["lens_chains"]
    computed = json.loads(json.dumps(run(chains), allow_nan=False))
    if args.write:
        OUTPUT.write_text(json.dumps(computed, indent=2) + "\n")
    elif computed != json.loads(OUTPUT.read_text()):
        raise SystemExit("Published level checks differ")
    print(
        "Reproduced level compatibility, including the local distance network exclusion."
    )

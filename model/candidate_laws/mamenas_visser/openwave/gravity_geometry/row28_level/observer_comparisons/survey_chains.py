"""Compare the fixed OPH amplitude across official DESI DR2 measurement combinations."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
RELEASE = "https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params"
MANIFEST = "dr2_vac_dr2_bao-cosmo-params_v1.0.sha256sum"
LOW = "planck2018-lowl-TT-clik_planck2018-lowl-EE-clik_"
CAM = LOW + "planck-NPIPE-highl-CamSpec-TTTEEE"
LENS = "_planck-act-dr6-lensing"
BAO = "desi-bao-all_"
DATASETS = {
    "cmb_only": CAM + LENS,
    "bao_cmb_no_four_point": BAO + CAM,
    "bao_cmb_plik": BAO + LOW + "planck2018-highl-plik-TTTEEE" + LENS,
    "bao_primordial_abundances": BAO + "schoneberg2024-bbn-fixed-nnu",
}


def download(url, target):
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--connect-timeout",
            "15",
            "--max-time",
            "600",
            "--retry",
            "6",
            "-o",
            str(target),
            url,
        ],
        check=True,
    )


def extract(job, folder, hashes):
    key, index = job
    name = f"cobaya/base/{DATASETS[key]}/chain.{index}.txt"
    target = folder / f"{key}-{index}.txt"
    if (
        not target.exists()
        or hashlib.sha256(target.read_bytes()).hexdigest() != hashes[name]
    ):
        part = target.with_suffix(".part")
        download(f"{RELEASE}/{name}", part)
        if hashlib.sha256(part.read_bytes()).hexdigest() != hashes[name]:
            raise ValueError(f"Downloaded bytes differ for {name}")
        part.replace(target)
    with target.open("rb") as f:
        digest = hashlib.file_digest(f, "sha256").hexdigest()
    if digest != hashes[name]:
        raise ValueError(f"Upstream fingerprint differs for {name}")
    with target.open() as f:
        header = next(f).lstrip("#").split()
        if "omegal" not in header:
            raise ValueError(f"Missing vacuum readout in {key}: {header}")
        wanted = ["weight", "H0", "omegal"]
        wanted += [col for col in ("rdrag", "omegam") if col in header]
        columns = [header.index(col) for col in wanted]
        lines = []
        for line in f:
            if line.strip() and not line.lstrip().startswith("#"):
                values = line.split()
                if len(values) != len(header):
                    raise ValueError(f"Malformed row in {name}")
                lines.append(" ".join([str(index), *(values[j] for j in columns)]))
    return key, index, wanted, lines, name, digest


def save_projection(key, members):
    members = sorted(members, key=lambda r: r[1])
    columns = members[0][2]
    assert [r[1] for r in members] == [1, 2, 3, 4] and all(
        r[2] == columns for r in members
    )
    header = "# chain " + " ".join(columns)
    payload = (
        "\n".join([header, *(line for r in members for line in r[3])]) + "\n"
    ).encode()
    path = HERE / (key + ".txt.gz")
    if path.exists() and gzip.decompress(path.read_bytes()) != payload:
        raise ValueError(f"Newly downloaded rows differ for {key}")
    if not path.exists():
        path.write_bytes(gzip.compress(payload, mtime=0))
    return {r[4]: r[5] for r in members}


def refresh(cache=None):
    provenance = {"release": RELEASE, "source_sha256": {}}
    with nullcontext(cache) if cache else tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        folder.mkdir(exist_ok=True, parents=True)
        manifest = folder / MANIFEST
        download(f"{RELEASE}/{MANIFEST}", manifest)
        provenance["release_manifest_sha256"] = hashlib.sha256(
            manifest.read_bytes()
        ).hexdigest()
        hashes = {
            name.lstrip("*"): h
            for h, name in (
                line.split(maxsplit=1)
                for line in manifest.read_text().splitlines()
                if line.strip()
            )
        }
        jobs = [(key, n) for key in DATASETS for n in range(1, 5)]
        with ThreadPoolExecutor(4) as pool:
            results = list(pool.map(lambda j: extract(j, folder, hashes), jobs))
        for key in DATASETS:
            members = [r for r in results if r[0] == key]
            provenance["source_sha256"].update(save_projection(key, members))
    target = HERE / "input-hashes.json"
    if target.exists() and json.loads(target.read_text()) != provenance:
        raise ValueError("DESI release provenance changed")
    if not target.exists():
        target.write_text(json.dumps(provenance, indent=2) + "\n")


def describe(path, target):
    raw = gzip.decompress(path.read_bytes())
    header = raw.splitlines()[0].decode().lstrip("#").split()
    data = dict(zip(header, np.loadtxt(raw.splitlines()[1:], unpack=True), strict=True))
    w, h, om = data["weight"], data["H0"], data["omegal"]
    assert (w > 0).all() and (h > 0).all() and ((om > 0) & (om < 1)).all()
    sample = (
        3 * om * (h * 1000 / 3.0856775814913673e22 / 299792458.0 * 1.616255e26) ** 2
    )

    def moments(x):
        mean = float(np.average(x, weights=w))
        return mean, float(np.average((x - mean) ** 2, weights=w) ** 0.5)

    def summary(mask):
        weight, value = w[mask], sample[mask]
        order = np.argsort(value)
        cdf = np.cumsum(weight[order])
        quantiles = value[
            order[np.searchsorted(cdf, np.array([0.025, 0.975]) * cdf[-1])]
        ]
        mean = float(np.average(value, weights=weight))
        sd = float(np.average((value - mean) ** 2, weights=weight) ** 0.5)
        return dict(
            rows=len(value),
            Lambda_lP2_mean_in_1e_122=mean,
            sd_in_1e_122=sd,
            level202_offset_posterior_sd=(target - mean) / sd,
            central_95=quantiles.tolist(),
        )

    out = summary(np.ones(len(w), dtype=bool))
    out["H0_km_s_Mpc_mean_and_sd"] = moments(h)
    out["Omega_lambda_mean_and_sd"] = moments(om)
    out["H_lambda_km_s_Mpc_mean_and_sd"] = moments(h * np.sqrt(om))
    if "rdrag" in data:
        out["drag_ruler_Mpc_mean_and_sd"] = moments(data["rdrag"])
    # Sensitivity to early rows is within each released chain.
    held = np.ones(len(w), dtype=bool)
    for index in range(1, 5):
        members = np.flatnonzero(data["chain"] == index)
        assert len(members)
        held[members[: len(members) // 4]] = False
    out["last_three_quarters_per_chain"] = summary(held)
    out["projected_columns_sha256"] = hashlib.sha256(raw).hexdigest()
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", action="store_true")
    parser.add_argument(
        "--cache", type=Path, help="retain verified downloads for a retry"
    )
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    if opt.upstream:
        refresh(opt.cache)
    grid = json.loads((HERE.parent / "results.json").read_text())["grid"]["grid"]
    target = float(next(q for q in grid if q["L"] == 202)["Lambda_lP2"]) * 1e122
    rows = {key: describe(HERE / (key + ".txt.gz"), target) for key in DATASETS}
    rows["bao_cmb_baseline"] = describe(HERE.parent / "bao-cmb-columns.txt.gz", target)
    official = json.loads((HERE.parent / "posterior.json").read_text())["combined"]
    assert np.isclose(
        rows["bao_cmb_baseline"]["level202_offset_posterior_sd"],
        official["level202_offset_sd"],
        rtol=1e-10,
        atol=0,
    )
    overview = dict(level202_in_1e_122=target, comparisons=rows)
    rounded = json.loads(
        json.dumps(overview), parse_float=lambda s: float(f"{float(s):.11g}")
    )
    path = HERE / "survey-chains.json"
    if opt.write:
        path.write_text(json.dumps(rounded, indent=2, allow_nan=False) + "\n")
    elif json.loads(path.read_text()) != rounded:
        raise ValueError("Survey-chain comparison changed")
    print("Verified the fixed screen on all five measurement combinations.")


if __name__ == "__main__":
    main()

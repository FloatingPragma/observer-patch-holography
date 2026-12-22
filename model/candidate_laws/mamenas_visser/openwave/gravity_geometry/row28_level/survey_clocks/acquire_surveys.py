"""Acquire the survey tables and the original weights and vacuum coordinates of each SDSS fit."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SDSS = "https://svn.sdss.org/public/data/eboss/DR16cosmo/tags/v1_0_1"
COBAYA = "https://raw.githubusercontent.com/CobayaSampler/bao_data/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2"
COSMOSIS = "https://raw.githubusercontent.com/joezuntz/cosmosis-standard-library/a51c641cbd028f6d71629bd4072d2d0f6c6901c7/likelihood/bao/des"
SETS = ("CMB", "CMB_BAO", "CMB_BAOnoLya", "BAOonly_BBN")
TRACERS = (
    "ALL",
    "BGS_BRIGHT-21.35",
    "LRG_GCcomb_z0.4-0.6",
    "LRG_GCcomb_z0.6-0.8",
    "LRG+ELG_LOPnotqso",
    "ELG_LOPnotqso_GCcomb_z1.1-1.6",
    "QSO",
    "Lya",
)
SDSS_BLOCKS = ("DR12_LRG", "DR16_LRG", "DR16_QSO")


def members():
    table = {}
    for i, tracer in enumerate(TRACERS):
        stem = tracer if "_GCcomb_" in tracer else tracer + "_GCcomb"
        for field in ("mean", "cov"):
            table[f"desi-{i}-{field}.txt"] = (
                f"{COBAYA}/desi_gaussian_bao_{stem}_{field}.txt"
            )
    for label in SDSS_BLOCKS:
        stem = "sdss_" + label + "_BAO_DMDH"
        for field, tail in (("mean", ".txt"), ("cov", "_covtot.txt")):
            table[f"sdss-{label}-{field}.txt"] = (
                f"{SDSS}/likelihoods/BAO-only/{stem}{tail}"
            )
    for tag, branch, csv, implementation in (
        (
            "all",
            "y6",
            "chi2profile_dvdesy6_cosmoplanck18_covcosmolike.csv",
            "bao_y6_like.py",
        ),
        (
            "masked",
            "y6-no-desi",
            "likelihood_DESY6_DR1tiles_noDESI.csv",
            "bao_y6_noDESI_like.py",
        ),
    ):
        table[f"des-{tag}.csv"] = f"{COSMOSIS}/{branch}/{csv}"
        table[f"des-{tag}-implementation.txt"] = f"{COSMOSIS}/{branch}/{implementation}"
    for label in SETS:
        prefix = f"base_{label}"
        for extension in (
            ".paramnames",
            ".likelihoods",
            ".inputparams",
            "_1.txt",
            "_2.txt",
            "_3.txt",
            "_4.txt",
        ):
            filename = prefix + extension
            table[filename] = f"{SDSS}/mcmc/base/{label}/{filename}"
    return table


def compressed(raw):
    out = BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as sink:
        sink.write(raw)
    return out.getvalue()


def get(cache, name, url, expected):
    path = cache / name
    if not path.exists():
        with tempfile.NamedTemporaryFile(dir=cache, delete=False) as tmp:
            tmp_name = Path(tmp.name)
        try:
            subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--retry",
                    "3",
                    "--retry-all-errors",
                    "--connect-timeout",
                    "20",
                    "--max-time",
                    "1800",
                    "-o",
                    str(tmp_name),
                    url,
                ],
                check=True,
            )
            tmp_name.replace(path)
        finally:
            tmp_name.unlink(missing_ok=True)
    digest = sha256(path.read_bytes()).hexdigest()
    if expected and digest != expected[name]["sha256"]:
        raise ValueError(f"Different survey file: {name}")
    return name, {"url": url, "sha256": digest, "bytes": path.stat().st_size}


def projection(cache, label):
    stem = f"base_{label}"
    params = [
        s.split()[0].rstrip("*")
        for s in (cache / (stem + ".paramnames")).read_text().splitlines()
        if s.strip()
    ]
    fields = [params.index(k) + 2 for k in ("H0", "omegal")]
    buf = BytesIO()
    buf.write(b"# chain weight H0 omegal\n")
    rows = []
    for i in range(1, 5):
        count = 0
        with (cache / f"{stem}_{i}.txt").open("rb") as f:
            for line in f:
                terms = line.split()
                if not terms:
                    continue
                if len(terms) != len(params) + 2 or float(terms[0]) <= 0:
                    raise ValueError(f"Invalid {label} chain record")
                buf.write(
                    b" ".join((str(i).encode(), terms[0], *(terms[k] for k in fields)))
                    + b"\n"
                )
                count += 1
        rows.append(count)
    return buf.getvalue(), rows


def retain(path, data, write, gz=False):
    if not path.exists() and write:
        path.write_bytes(compressed(data) if gz else data)
    read = gzip.decompress(path.read_bytes()) if gz else path.read_bytes()
    if read != data:
        raise ValueError(f"Different projection at {path.name}")


def run(cache, write):
    out = HERE / "tables"
    if write:
        out.mkdir(exist_ok=True)
    manifest = HERE / "survey-inputs.json"
    prior = (
        json.loads(manifest.read_bytes())["released_inputs"]
        if manifest.is_file()
        else None
    )
    cache.mkdir(exist_ok=True, parents=True)
    with ThreadPoolExecutor(6) as pool:
        files = dict(pool.map(lambda item: get(cache, *item, prior), members().items()))
    from sloan_repository import verify_cached

    verify_cached(cache, json.loads((HERE / "sloan-repository.json").read_bytes()))
    products = {}
    for name in files:
        if not name.startswith("base_") or name.endswith(
            (".paramnames", ".likelihoods")
        ):
            retain(out / name, (cache / name).read_bytes(), write)
    for label in SETS:
        data, rows = projection(cache, label)
        retain(out / (label + ".txt.gz"), data, write, True)
        products[label] = {
            "rows_per_chain": rows,
            "uncompressed_sha256": sha256(data).hexdigest(),
        }
    record = {"released_inputs": files, "sdss_projections": products}
    if write and not manifest.exists():
        manifest.write_text(json.dumps(record, indent=2) + "\n")
    if json.loads(manifest.read_bytes()) != record:
        raise ValueError("Survey provenance differs")
    print(
        f"Verified {len(files)} original survey files and four complete SDSS projections."
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path)
    cli.add_argument("--write", action="store_true", help="populate absent outputs")
    opts = cli.parse_args()
    if opts.cache:
        run(opts.cache, opts.write)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(Path(tmp), opts.write)

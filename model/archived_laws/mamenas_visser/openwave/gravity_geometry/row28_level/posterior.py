"""Independently evaluate the level-202 amplitude on the released DESI BAO+CMB samples."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
sys.path.insert(0, str(RER / "code/cosmology/fixed_capacity_wlaw"))
from official_desi_dr2_chain_audit import BASE_LCDM_DATASET, SOURCE_COBAYA_ROOT  # noqa: E402

COLUMNS = HERE / "bao-cmb-columns.txt.gz"
RECEIPT = HERE / "posterior.json"


def acquire(folder, index):
    spec = BASE_LCDM_DATASET
    url = f"{SOURCE_COBAYA_ROOT}/{spec['model']}/{spec['directory']}/chain.{index}.txt"
    path = folder / f"chain.{index}.txt"
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--connect-timeout",
            "15",
            "--max-time",
            "180",
            "--retry",
            "2",
            "-o",
            str(path),
            url,
        ],
        check=True,
    )
    with path.open("rb") as handle:
        if (
            hashlib.file_digest(handle, "sha256").hexdigest()
            != spec["sha256"][index - 1]
        ):
            raise ValueError(
                f"Released chain {index} differs from the published fingerprint"
            )
    with path.open() as handle:
        headings = next(handle).lstrip("#").split()
        indices = [headings.index(key) for key in ("weight", "H0", "omegal")]
        lines = []
        for line in handle:
            if line.strip() and not line.lstrip().startswith("#"):
                values = line.split()
                if len(values) != len(headings):
                    raise ValueError("Bad chain row")
                lines.append(" ".join([str(index), *(values[j] for j in indices)]))
    return lines


def refresh():
    with tempfile.TemporaryDirectory() as td, ThreadPoolExecutor(4) as pool:
        parts = pool.map(lambda i: acquire(Path(td), i), range(1, 5))
        stream = (
            "# chain weight H0 omegal\n"
            + "\n".join(line for rows in parts for line in rows)
            + "\n"
        ).encode()
    if COLUMNS.exists():
        if gzip.decompress(COLUMNS.read_bytes()) != stream:
            raise ValueError(
                "Stored projection differs from the four hash-checked release files"
            )
    else:
        COLUMNS.write_bytes(gzip.compress(stream, mtime=0))


def measure():
    raw = gzip.decompress(COLUMNS.read_bytes())
    chain, weights, h0, omega = np.loadtxt(raw.splitlines(), unpack=True)
    assert set(chain) == {1, 2, 3, 4} and (weights > 0).all()
    assert (h0 > 0).all() and ((0 < omega) & (omega < 1)).all()
    # Work in units of 10^-122 so numerical central moments have ordinary magnitudes.
    hubble_rates = h0 * 1000 / 3.0856775814913673e22
    values = 3 * omega * (hubble_rates / 299792458.0 * 1.616255e-35 * 1e61) ** 2
    grid = json.loads((HERE / "results.json").read_text())["grid"]
    level = next(level for level in grid["grid"] if level["L"] == 202)
    target = float(level["Lambda_lP2"]) * 1e122

    def summary(mask):
        w, v = weights[mask], values[mask]
        mean = float(np.average(v, weights=w))
        sd = math.sqrt(np.average((v - mean) ** 2, weights=w))
        return dict(
            rows=len(w),
            total_weight=float(w.sum()),
            mean=mean,
            standard_deviation=sd,
            level202_offset_sd=(target - mean) / sd,
            rows_at_or_below=int((v <= target).sum()),
            weight_at_or_below=float(w[v <= target].sum()),
            minimum=float(v.min()),
        )

    combined = summary(np.ones(len(chain), dtype=bool))
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    central = values[
        order[np.searchsorted(cumulative, np.array([0.025, 0.975]) * cumulative[-1])]
    ]
    levels = {row["L"]: float(row["Lambda_lP2"]) * 1e122 for row in grid["grid"]}
    assert levels[203] < central[0] < central[1] < levels[201]
    # The exact grid falls by a factor of four per level; these two checks
    # exhaust the other integers outside the three neighboring levels.
    admitted = [
        level for level in (201, 202, 203) if central[0] <= levels[level] <= central[1]
    ]
    truncation = {}
    for fraction in (0.10, 0.25):
        keep = np.ones(len(chain), dtype=bool)
        for index in range(1, 5):
            rows = np.flatnonzero(chain == index)
            keep[rows[: int(fraction * len(rows))]] = False
        truncation[str(fraction)] = summary(keep)
    published = grid["BAO_CMB_flat_LCDM"]
    for key, other in [
        ("mean", "mean_Lambda_lP2"),
        ("standard_deviation", "standard_deviation"),
    ]:
        assert math.isclose(
            combined[key], 1e122 * float(published[other]), rel_tol=2e-12
        )
    return dict(
        units="Lambda times the squared Planck length in units of 1e-122",
        level202=target,
        combined=combined,
        weighted_central_95=central.tolist(),
        integer_levels_inside_central_95=admitted,
        chains=[summary(chain == i) for i in range(1, 5)],
        sensitivity_dropping_first_fraction_of_each_chain=truncation,
        columns_sha256=hashlib.sha256(raw).hexdigest(),
        source=SOURCE_COBAYA_ROOT,
        source_dataset=BASE_LCDM_DATASET,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--upstream",
        action="store_true",
        help="fetch and verify all four original chains",
    )
    parser.add_argument(
        "--write", action="store_true", help="record the recomputed result"
    )
    options = parser.parse_args()
    if options.upstream:
        refresh()
    observed = measure()
    rounded = json.loads(
        json.dumps(observed), parse_float=lambda x: float(f"{float(x):.12g}")
    )
    if options.write:
        RECEIPT.write_text(json.dumps(rounded, indent=2, allow_nan=False) + "\n")
    elif json.loads(RECEIPT.read_text()) != rounded:
        raise ValueError("The direct BAO+CMB posterior comparison changed")
    print(
        f"Verified the independent DESI amplitude comparison on {observed['combined']['rows']} released rows."
    )

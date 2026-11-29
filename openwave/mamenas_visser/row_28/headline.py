"""Offline Mamenas–Visser row 28 headline from released chain rows and repair counts."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import platform
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
C = 299792458.0
MPC = 3.0856775814913673e22


def require(ok, message):
    if not ok:
        raise ValueError(message)


def screen(level, pixel, lp):
    nats = 5 * pixel * 4**level
    dim = 3 * math.pi / nats
    vacuum = dim / lp**2
    rate = C * math.sqrt(vacuum / 3)
    return dict(
        level=level,
        nats=nats,
        lambda_lp2=dim,
        lambda_m2=vacuum,
        H_s1=rate,
        H_kms_Mpc=rate * MPC / 1000,
        acceleration_per_separation_s2=rate**2,
    )


def posterior(blob, lp, target):
    data = []
    rows_per_chain = [0] * 4
    for entry in gzip.decompress(blob).decode("ascii").splitlines():
        if entry.startswith("#"):
            continue
        chain, weight, h0, omega = map(float, entry.split())
        require(
            chain in (1, 2, 3, 4) and weight > 0 and 0 < omega < 1 and h0 > 0,
            "invalid posterior column",
        )
        amplitude = 3 * omega * (h0 * 1000 / MPC / C * lp * 1e61) ** 2
        data.append((amplitude, weight))
        rows_per_chain[int(chain) - 1] += 1
    w = math.fsum(b for _, b in data)
    mean = math.fsum(a * b for a, b in data) / w
    sd = math.sqrt(math.fsum(b * (a - mean) ** 2 for a, b in data) / w)
    data.sort()
    cdf = 0.0
    thresholds = []
    for value, weight in data:
        cdf += weight
        while len(thresholds) < 2 and cdf >= w * (0.025, 0.975)[len(thresholds)]:
            thresholds.append(value)
    return dict(
        rows=len(data),
        rows_per_chain=rows_per_chain,
        weight=w,
        mean=mean,
        population_sd=sd,
        offset_sd=(target - mean) / sd,
        cdf_quantiles=thresholds,
        rows_at_or_below=sum(v <= target for v, _ in data),
        weight_at_or_below=math.fsum(b for v, b in data if v <= target),
    )


def measure(folder):
    src = json.loads((folder / "inputs.json").read_bytes())
    pixel = float(src["pixel"])
    lp = float(src["planck_length_m"])
    ss = {str(depth): screen(depth, pixel, lp) for depth in (122, 201, 202, 203, 212)}
    a, b = ss["202"], ss["212"]
    ratio = 4**10
    require(
        a["nats"] < 3.370e122
        and a["nats"] > 3.368e122
        and math.isclose(b["nats"] / a["nats"], ratio)
        and math.isclose(b["lambda_m2"] / a["lambda_m2"], 1 / ratio)
        and math.isclose(b["H_s1"] / a["H_s1"], 2**-10),
        "screen scale or units",
    )
    windows = []
    for w in src["clock_windows"]:
        cl, ch = w["absolute_clock_interval"]
        fl, fh = w["first_clock_window_factor"]
        interval = [cl / fh, ch / fl]
        require(
            ss["203"]["H_kms_Mpc"]
            < interval[0]
            <= a["H_kms_Mpc"]
            <= interval[1]
            < ss["201"]["H_kms_Mpc"],
            "integer not isolated",
        )
        windows.append(
            dict(
                coverage=w["joint_coverage_at_least"],
                rate_interval=interval,
                only_integer=202,
            )
        )
    p = posterior(
        (folder / "inputs-desi.txt.gz").read_bytes(), lp, a["lambda_lp2"] * 1e122
    )
    require(
        p["rows"] == 59891
        and p["weight"] == 169444
        and -4.285 < p["offset_sd"] < -4.283
        and p["cdf_quantiles"][0] > a["lambda_lp2"] * 1e122
        and p["weight_at_or_below"] == 20,
        "released weighted amplitude discrepancy",
    )
    prob = 15 / 32
    quiet = 1 - prob
    recorded = []
    for level in src["formation_levels"]:
        L = level["level"]
        tot = level["edges"]
        marks = level["opposite_marked"]
        counts = level["four_signs_among_opposite"]
        require(
            tot == 30 * 4**L
            and sum(counts) == level["opposite"]
            and sum(counts[1:]) == marks
            and marks > 0
            and level["reciprocal_errors"] == 0,
            "inconsistent or halted archived screen",
        )
        sig = (marks - prob * tot) / math.sqrt(prob * quiet * tot)
        if L in (12, 13):
            require(abs(sig) < 5, "held repair fraction misses its declared comparison")
        local = level["local_counts"]
        recorded.append(
            dict(
                level=L,
                marks=marks,
                edges=tot,
                signed_binomial_residual=sig,
                cell_fractions={
                    k: v["cell"][0] / v["cell"][1] for k, v in local.items()
                },
            )
        )
    stop = quiet**30 / (1 - quiet**90)
    require(stop < 5.741e-9 and stop > 5.740e-9, "ever-stop bound")
    primary = src["price_branch"]
    last = (float(primary["nats"]) / (5 * float(src["price_pixel"]) * 4**201) - 1) / 3
    alt = []
    for dat in src["full_gateway_file_counts"]:
        faces = dat["root_face_counts_first_four"]
        n = dat["cells"]
        count = sum(x[1] for x in faces)
        require(
            count == dat["four_positive"] and n == 20 * 4 ** dat["level"],
            "whole-file census",
        )
        overspend = (1 + 3 * count / n) / (1 + 3 * last) - 1
        require(
            0.004 < overspend < 0.0042,
            "alternative price rule missed its recorded outcome",
        )
        alt.append(
            dict(level=dat["level"], request=count, trials=n, overspend=overspend)
        )
    return dict(
        screens=ss,
        clock_windows=windows,
        posterior=p,
        edge_mark_probability=prob,
        local_split_probability=1 - quiet**3,
        stopping_probability_upper=stop,
        formation=recorded,
        partial_price_target=last,
        alternate_split=alt,
        full_criterion=False,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--inputs", type=Path, default=HERE)
    cli.add_argument("--record", action="store_true", help="Create first receipt only")
    cli.add_argument("--require-full", action="store_true")
    args = cli.parse_args()
    start = perf_counter()
    values = measure(args.inputs)
    hashes = {
        f: hashlib.sha256((args.inputs / f).read_bytes()).hexdigest()
        for f in ("inputs.json", "inputs-desi.txt.gz")
    }
    path = HERE / "RECEIPT.json"
    if args.record:
        with path.open("x") as out:
            json.dump(
                dict(
                    environment=dict(
                        python=platform.python_version(), platform=platform.platform()
                    ),
                    seconds=perf_counter() - start,
                    exit_code=0,
                    results=values,
                    input_sha256=hashes,
                ),
                out,
                indent=2,
            )
            out.write("\n")
    else:
        saved = json.loads(path.read_bytes())
        require(saved["input_sha256"] == hashes, "input digest changed")

        # Normalize derived floats without erasing counting records.
        def rounded(x):
            if type(x) is float:
                return float(f"{x:.10g}")
            if isinstance(x, dict):
                return {k: rounded(v) for k, v in x.items()}
            if isinstance(x, list):
                return [rounded(v) for v in x]
            return x

        require(
            rounded(values) == rounded(saved["results"]),
            "headline differs from receipt",
        )
    for k in ("202", "212"):
        s = values["screens"][k]
        print(
            f"L={k} N={s['nats']:.9g} nats, Lambda={s['lambda_m2']:.9g} m^-2, H_Lambda={s['H_kms_Mpc']:.9g} km/s/Mpc"
        )
    print(
        f"DESI {values['posterior']['rows']} rows; offset {values['posterior']['offset_sd']:.5f} posterior SD; ever-stop upper {values['stopping_probability_upper']:.6g}; HOLD"
    )
    if args.require_full:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())

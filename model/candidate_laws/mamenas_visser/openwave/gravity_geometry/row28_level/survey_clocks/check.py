"""Replay stopped clocks, physical distances, and posterior weights on published records."""

import argparse
from array import array
from bisect import bisect_right
from csv import reader
import gzip
from hashlib import sha256
import json
from math import comb, exp, fsum, isclose, log, pi, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
TABLES = HERE / "tables"
sys.path.insert(0, str(HERE))
from clock_readings import analyse  # noqa: E402

TRACERS = ("BGS", "LRG1", "LRG2", "LRG3+ELG1", "ELG2", "QSO", "Lyman-alpha")
SDSS = ("DR12_LRG", "DR16_LRG", "DR16_QSO")
K = 3 * (1.616255e26 * 1000 / (3.0856775814913673e22 * 299792458.0)) ** 2


def read_json(path):
    return json.loads(path.read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(value, expected, label, tol=1e-7):
    require(
        isclose(value, expected, abs_tol=tol, rel_tol=tol),
        f"{label}: measured {value:.12g}, expected {expected:.12g}",
    )


def samples(path, digest):
    raw = gzip.decompress(path.read_bytes())
    require(sha256(raw).hexdigest() == digest, f"Changed original columns: {path.name}")
    lines = iter(raw.splitlines())
    labels = next(lines).decode().lstrip("# ").split()
    return labels, [tuple(map(float, row.split())) for row in lines if row.strip()]


def text_rows(path):
    return [
        s.split()
        for s in path.read_text().splitlines()
        if s.strip() and not s.lstrip().startswith("#")
    ]


def invert(matrix):
    dim = len(matrix)
    aug = [
        list(row) + [float(i == j) for j in range(dim)] for i, row in enumerate(matrix)
    ]
    for j in range(dim):
        pivot = max(range(j, dim), key=lambda i: abs(aug[i][j]))
        aug[j], aug[pivot] = aug[pivot], aug[j]
        aug[j] = [x / aug[j][j] for x in aug[j]]
        for i in range(dim):
            if i != j:
                factor = aug[i][j]
                aug[i] = [v - factor * w for v, w in zip(aug[i], aug[j])]
    return [row[dim:] for row in aug]


def group(stem):
    rows = text_rows(TABLES / (stem + "-mean.txt"))
    obs = [(float(z), kind, float(val)) for z, val, kind in rows]
    cov = [[float(v) for v in row] for row in text_rows(TABLES / (stem + "-cov.txt"))]
    return obs, invert(cov)


# Positive half of the 12-node Gauss-Legendre rule on [-1, 1].
NODES = (
    (0.1252334085114689, 0.2491470458134028),
    (0.3678314989981802, 0.2334925365383548),
    (0.5873179542866175, 0.2031674267230659),
    (0.7699026741943047, 0.1600783285433462),
    (0.9041172563704749, 0.1069393259953184),
    (0.9815606342467192, 0.0471753363865118),
)


def quadrature(z):
    points = [(1 + z * (1 + sign * x) / 2, w / 2) for x, w in NODES for sign in (-1, 1)]
    return [(a**3 - 1, a**4 - 1, w) for a, w in points]


def distance(row, z, nodes):
    _, _, h, ol, rd, om, *_ = row
    rad = 1 - ol - om
    norm = 299792.458 / (h * rd)
    dm = norm * z * sum(w / sqrt(1 + om * m + rad * r) for m, r, w in nodes)
    dh = norm / sqrt(1 + om * ((1 + z) ** 3 - 1) + rad * ((1 + z) ** 4 - 1))
    return {
        "DM_over_rs": dm,
        "DH_over_rs": dh,
        "DV_over_rs": (z * dm * dm * dh) ** (1 / 3),
    }


def chi(block, pred):
    obs, precision = block
    residual = [pred[z][kind] - v for z, kind, v in obs]
    return sum(
        a * b * v
        for a, row in zip(residual, precision)
        for b, v in zip(residual, row)
        if v
    )


def interpolate(grid, x):
    i = bisect_right(grid[0], x)
    if i == 0 or i == len(grid[0]):
        return grid[1][0 if i == 0 else -1]
    x0, x1 = grid[0][i - 1 : i + 1]
    y0, y1 = grid[1][i - 1 : i + 1]
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


def verify_distances(cmb, joint, arr, sky, swapped):
    groups = [group("desi-" + str(i)) for i in range(1, 8)]
    other = [group("sdss-" + name) for name in SDSS]
    joint_block = group("desi-0")
    forest = read_json(TABLES / "desi-lya-2026.json")
    zf = forest["z"]
    m, sm = forest["DM_over_rd"]
    h, sh = forest["DH_over_rd"]
    cross = sm * sh * forest["correlation"]
    forests = [(zf, "DM_over_rs", m), (zf, "DH_over_rs", h)]
    fs = (forests, invert([[sm**2, cross], [cross, sh**2]]))
    if swapped:
        fs = ([(zf, "DH_over_rs", m), (zf, "DM_over_rs", h)], fs[1])
    zs = {z for obs, _ in [joint_block, *other, fs] for z, _, _ in obs} | {0.851}
    nodes = {z: quadrature(z) for z in zs}
    grids = []
    for tag in ("all", "masked"):
        with (TABLES / f"des-{tag}.csv").open() as f:
            csv = reader(f)
            next(csv)
            grids.append(list(zip(*(tuple(map(float, row[:2])) for row in csv))))
    for i in range(0, len(cmb), 613):
        pred = {z: distance(cmb[i], z, v) for z, v in nodes.items()}
        alpha = pred[0.851]["DM_over_rs"] * 147.8 / (1627.70 * (1 + 0.851))
        expected = [chi(block, pred) for block in groups] + [
            sum(chi(block, pred) for block in other)
        ]
        expected += [interpolate(grid, alpha) for grid in grids] + [chi(fs, pred)]
        for j, value in enumerate(expected):
            close(
                value,
                arr[i * 11 + j],
                f"original coordinate likelihood CMB row {i}, channel {j}",
                8e-6,
            )
    jnodes = {z: nodes[z] for z, _, _ in joint_block[0]}
    largest = 0.0
    for row in joint:
        pred = {z: distance(row, z, v) for z, v in jnodes.items()}
        largest = max(largest, abs(chi(joint_block, pred) - row[-1]))
    close(
        largest,
        sky["reconstructed_survey_likelihood"]["max_absolute_difference"],
        "largest discrepancy across original DESI chain",
        2e-7,
    )


def check_fit(rows, expected, target, ordinates=None, scale=1.0):
    vals = [K * r[2] ** 2 * r[3] for r in rows]
    if ordinates is None:
        w = [r[1] for r in rows]
    else:
        best = min(ordinates)
        w = [
            r[1] * exp(-(v - best) * scale / 2)
            for r, v in zip(rows, ordinates, strict=True)
        ]
    norm = fsum(w)
    mu = fsum(v * n for v, n in zip(vals, w)) / norm
    sd = sqrt(fsum((v - mu) ** 2 * n for v, n in zip(vals, w)) / norm)
    require(len(rows) == expected["rows"], "Survey lost original records")
    for value, key in ((mu, "mean"), (sd, "sd"), ((target - mu) / sd, "offset_sd")):
        close(value, expected[key], key, 3e-7)


def verify_sky(swap):
    sky = read_json(HERE / "sky.json")
    target = read_json(HERE.parent / "posterior.json")["level202"]
    prim = read_json(HERE / "cmb-inputs.json")
    _, cmb = samples(
        HERE.parent / "observer_comparisons/cmb_only.txt.gz",
        prim["CMB"]["projected_sha256"],
    )
    _, joint = samples(
        TABLES / "joint-likelihood.txt.gz", prim["joint"]["projected_sha256"]
    )
    raw = gzip.decompress((TABLES / "likelihoods.f32.gz").read_bytes())
    arr = array("f")
    arr.frombytes(raw)
    if sys.byteorder != "little":
        arr.byteswap()
    require(
        len(arr) == 11 * len(cmb), "Each original CMB row needs eleven survey ordinates"
    )
    verify_distances(cmb, joint, arr, sky, swap)
    check_fit(joint, sky["DESI_released"], target)
    check_fit(cmb, sky["CMB_only"], target)
    sums = [sum(arr[i : i + 7]) for i in range(0, len(arr), 11)]
    check_fit(cmb, sky["DESI_reweighted"], target, sums)
    check_fit(cmb, sky["double_DESI_standard_errors"], target, sums, 0.25)
    for j, tracer in enumerate(TRACERS):
        dropped = [v - arr[i * 11 + j] for i, v in enumerate(sums)]
        check_fit(cmb, sky["leave_one_tracer_out"][tracer], target, dropped)
        check_fit(cmb, sky["individual_tracers"][tracer], target, arr[j::11])
    alt = sky["other_surveys_common_CMB"]
    for j, key in enumerate(
        (
            "SDSS_eight_gaussian_distances",
            "DES_full_angular_profile",
            "DES_DR2_footprint_removed",
        ),
        7,
    ):
        check_fit(cmb, alt[key], target, arr[j::11])
    masked = arr[9::11]
    replacement = [v - arr[i * 11 + 6] + arr[i * 11 + 10] for i, v in enumerate(sums)]
    for label, vals in (
        ("DESI_plus_DES_DR2_footprint_removed", [v + w for v, w in zip(sums, masked)]),
        ("DESI_replacing_Lyman_alpha_with_2026_full_shape", replacement),
        (
            "DESI_2026_Lyman_alpha_and_masked_DES",
            [v + w for v, w in zip(replacement, masked)],
        ),
    ):
        check_fit(cmb, alt[label], target, vals)
    sdss = read_json(HERE / "survey-inputs.json")
    for name, src in sdss["sdss_projections"].items():
        _, rows = samples(TABLES / (name + ".txt.gz"), src["uncompressed_sha256"])
        require(
            [sum(r[0] == i for r in rows) for i in range(1, 5)]
            == src["rows_per_chain"],
            name,
        )
        check_fit(rows, sky["SDSS_official"][name], target)
    return len(cmb), len(joint)


def verify_quiet_screens():
    quiet = read_json(HERE / "quiet-gates.json")
    require(
        sha256((HERE / "READOUT_BOUND.md").read_bytes()).hexdigest()
        == quiet["design_sha256"],
        "Different silent-gateway protocol",
    )
    other = read_json(
        HERE.parents[1] / "row27_metric/source_rays/refinement-counts.json"
    )
    n = 256
    channel_info = 0.0
    for k in range(n + 1):
        a = comb(n, k) * (1 / 3) ** k * (2 / 3) ** (n - k)
        b = comb(n, k) * 0.5**n
        channel_info += 0.5 * (a * log(2 * a / (a + b)) + b * log(2 * b / (a + b)))
    close(channel_info, quiet["silent_word_information"], "full sign channel", 1e-12)
    silent = {tuple(p) for p in quiet["ordered_quiet_port_pairs"]}
    for level, record in quiet["screens"].items():
        source = other["files"]["L" + level + ".gates"]
        require(
            source["archive_sha256"] == record["sha256"], "Different original formation"
        )
        halves = 0
        for tri, count in source["triples"]:
            for shift in (0, 8, 16):
                byte = (tri >> shift) & 255
                halves += count * ((byte & 15, byte >> 4) in silent)
        require(
            halves == 2 * record["silent"]
            and source["actual_bytes"] == 2 * record["gateways"],
            "Different quiet-seam census",
        )
        close(
            1.5 * record["silent"] / record["gateways"] * channel_info,
            record["complete_record_floor"],
            "all-hand information floor",
            1e-12,
        )


def vacuum_if_information_prices_area(clock):
    result = read_json(HERE.parent / "level202_gateway/results.json")
    cert = result["assignment"]["complete_sign_information"]
    floor = int(cert["population_floor_using_99_lower_numerators"][0]) / int(
        cert["decimal_denominator"]
    )
    numerator = 3 * pi * 1e122 / (20 * 4**202)
    upper = numerator / floor
    lower = numerator / clock["universal_first_click_duration_upper_nats_per_triangle"]
    sky_lo, sky_hi = read_json(HERE.parent / "posterior.json")["weighted_central_95"]
    require(
        upper < sky_lo < sky_hi < lower,
        "The conditional horizon-price bounds now meet the sky interval",
    )
    return {
        "level": 202,
        "units": "Lambda times squared Planck length in units of 1e-122",
        "complete_record_upper_99_sampling": upper,
        "positive_duration_price_lower": lower,
        "original_joint_central95": [sky_lo, sky_hi],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--swap-forest",
        action="store_true",
        help="deliberately interchange the two new forest readings",
    )
    opt = ap.parse_args()
    native = json.loads(gzip.decompress((HERE / "clock-records.json.gz").read_bytes()))
    require(
        sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
        == native["protocol_sha256"],
        "Changed clock design",
    )
    clock = analyse()
    require(clock == read_json(HERE / "clock.json"), "Different native clock reduction")
    require(
        clock["formation"]["6"]["clock_triplets"][0]["silent_gateways"] == 96332,
        "Changed whole-screen premise",
    )
    verify_quiet_screens()
    vacuum_if_information_prices_area(clock)
    ncmb, njoint = verify_sky(opt.swap_forest)
    print(
        f"Verified both material clocks, {ncmb:,} CMB records, all {njoint:,} published DESI likelihoods and four original Sloan fits."
    )


if __name__ == "__main__":
    main()

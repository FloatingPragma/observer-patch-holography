"""Recompute the finite cap, remote comparator and held astronomical tests offline."""

import argparse
from functools import lru_cache
import gzip
import hashlib
import json
import math
from pathlib import Path
import platform
from statistics import median
import sys
from time import perf_counter

HERE = Path(__file__).resolve().parent
SIGNS = (1, -1, -1, 1)


def require(condition, message):
    if not condition:
        raise ValueError(message)


@lru_cache(maxsize=None)
def combinations(n, k):
    return tuple(
        math.lgamma(n + 1) - math.lgamma(j + 1) - math.lgamma(n - j + 1)
        for j in range(k + 1)
    )


def low_tail(k, n, p):
    if k > n // 2:
        return 1 - low_tail(n - k - 1, n, 1 - p)
    a, b = math.log(p), math.log1p(-p)
    return math.fsum(
        math.exp(c + j * a + (n - j) * b) for j, c in enumerate(combinations(n, k))
    )


@lru_cache(maxsize=None)
def upper(k, n, tail):
    if k == n:
        return 1.0
    if k == 0:
        return -math.expm1(math.log(tail) / n)
    lo, hi = 0.0, 1.0
    for _ in range(44):
        p = (lo + hi) / 2
        if low_tail(k, n, p) > tail:
            lo = p
        else:
            hi = p
    return (lo + hi) / 2


def band(k, n, family):
    t = 0.01 / (2 * family)
    return [k / n, 1 - upper(n - k, n, t), upper(k, n, t)]


def contrast(vals, weights):
    return [
        sum(w * v[j if w >= 0 or j == 0 else 3 - j] for w, v in zip(weights, vals))
        for j in range(3)
    ]


def lab(io):
    cap = io["cap"]
    n = cap["trials_per_bank"]
    base, low, high = cap["reference_and_held_joint_counts"]
    require(all(sum(map(sum, b)) == n for b in (base, low, high)), "cap denominator")
    eps = math.sqrt(math.log(2 * 50 / 0.01) / (2 * n))
    b, m = base[1][0] / n, base[2][0] / n
    dk = (sum(high[2]) - sum(low[2])) / n
    products = [
        math.log((b - s * eps) / (m + s * eps)) * (dk + t * 2 * eps)
        for s in (-1, 1)
        for t in (-1, 1)
    ]
    collar = [math.log(b / m) * dk, min(products), max(products)]
    require(
        0 < collar[1] <= math.log(2) / 12 <= collar[2], "one-seam calibrated collar"
    )
    ordinary = []
    for clk in cap["clocks"]:
        x, y = clk["phase_counts"]
        a, z = [
            trial - minus
            for trial, minus in zip(clk["uniform_attempts"], clk["rejected_minus"])
        ]
        ordinary.append([math.atan2(2 * y / n - 1, 2 * x / n - 1), math.log(a / z)])
    terminal = {}
    for gate, records in io["terminal_hit_miss"].items():
        bands = [band(p, p + f, 6) for p, f in records]
        pure = contrast(bands[:4], [s / 12 for s in SIGNS])
        held = contrast(bands[4:], [-1, 1])
        terminal[gate] = dict(hit_miss=records, forecast=pure, held=held)
    pred, held = terminal["spectral"]["forecast"], terminal["spectral"]["held"]
    require(
        held[1] > 0 and max(pred[1], held[1]) <= min(pred[2], held[2]),
        "remote source transfer",
    )
    require(
        all(p == 0 for p, _ in terminal["original"]["hit_miss"]), "original-seam null"
    )
    midpoint = {}
    for col, label in enumerate(("internal", "polarimeter")):
        panels = {}
        for name, detectors in io["midpoint_time_histograms"].items():
            hist = dict(detectors[col])
            count = sum(hist.values())
            require(
                all(1 <= t <= 97 for t in hist) and count in (1024, 4096),
                "invalid probe records",
            )
            panels[name] = band(count - hist.get(97, 0), count, 24)
        contrasts = [
            contrast([panels[f"pair{i}_probe{j}"] for j in (0, 1)], [-1, 1])
            for i in range(4, 10)
        ]
        model = contrast(contrasts[:4], [s / 12 for s in SIGNS])
        observed = contrast(contrasts[4:], [-1, 1])
        require(
            observed[2] < 0
            and max(model[1], observed[1]) <= min(model[2], observed[2])
            and contrasts[2][0] == 1
            and all(contrasts[j][0] == 0 for j in (0, 1, 3)),
            "independent-probe contrast and controls",
        )
        midpoint[label] = dict(
            forecast=model,
            held=observed,
            pure_background_and_probe=[
                panels[f"pair{i}_probe{j}"][0] for i in range(4, 8) for j in (0, 1)
            ],
        )
    changes = {}
    for gate, arms in io["changed_mark"].items():
        stats = []
        for table in arms:
            nt = sum(map(sum, table))
            w = [v[1] / nt for v in table]
            stats.append(
                [
                    -(math.log(2) * sum(table[2]) / nt) if gate == "native" else 0,
                    w[0] + w[3] - (w[3] - w[0]) ** 2,
                ]
            )
        changes[gate] = [a - b for a, b in zip(stats[1], stats[0])]
    require(
        changes["native"][0] > 0.05
        and changes["fair"][0] == 0
        and max(abs(v[1] - 1 / 12) for v in changes.values()) < 0.001,
        "changed mark failed specificity control",
    )
    products = []
    for rep in io["independent_products"]:
        measures = {}
        for size in ("1", "2", "4", "8", "16"):
            arr = []
            for hist in rep["histograms"]:
                words = hist[size]
                nn = sum(c for _, _, c in words)
                w = sum(a * c for _, a, c in words) / nn
                arr.append(
                    [
                        -math.log(2) * sum(m * c for m, _, c in words) / nn,
                        math.sqrt(sum(a * a * c for _, a, c in words) / nn - w * w),
                    ]
                )
            measures[size] = [x - y for x, y in zip(arr[1], arr[0])]
        products.append(measures)
    return dict(
        collar=collar,
        ordinary_gap_and_log_odds=ordinary,
        terminal=terminal,
        midpoint=midpoint,
        changed_mark=changes,
        independent_products=products,
    )


def predictions(catalog):
    selected = []
    excluded = []
    for name, d in catalog.items():
        outer = max(d["rings"])
        rad, v, e, g, disk, _ = outer

        def eligible_ring(r):
            return (
                r[0] >= 4 * d["rd"]
                and 0
                < (r[3] * abs(r[3]) + 0.5 * r[4] * abs(r[4])) / r[0]
                <= 1.2e-11 * 3.085677581491367e13
            )

        if (
            d["quality"] > 2
            or d["i"] < 30
            or d["rd"] <= 0
            or d["lum"] <= 0
            or any(r[5] for r in d["rings"])
            or not eligible_ring(outer)
        ):
            excluded.append(name)
            continue
        inners = [r for r in d["rings"] if eligible_ring(r) and r[0] <= 0.8 * rad]
        train = hashlib.sha256(name.encode("ascii")).digest()[0] % 2
        selected.append((name, d, outer, min(inners) if inners else None, train))
    results = {}
    require((len(catalog), len(selected)) == (175, 74), "SPARC eligibility")
    for power, label in ((1, "additive"), (0.5, "quadrature")):
        cal = []
        held = []
        for name, d, (_, v, e, g, disk, _), _, train in selected:
            if train:
                cal.append(
                    (v * v - g * g - 0.5 * disk**2)
                    / (1.33 * d["hi"] + 0.5 * d["lum"]) ** power
                )
        c = max(0, median(cal))
        radial = {}
        any_broad = []
        for name, d, outer, inner, train in selected:
            if train:
                continue
            rad, v, e, g, disk, _ = outer
            m = 1.33 * d["hi"] + 0.5 * d["lum"]
            b = g * g + 0.5 * disk**2
            estimate = math.sqrt(b + c * m**power)

            def coefficient(direction):
                gas, stars = (1.2, 0.8) if direction == -1 else (0.8, 0.3)
                distance = 1 - direction * d["ed"] / d["d"]
                inc = min(90, d["i"] - direction * d["ei"])
                vel = (
                    max(0, v + direction * (3 * e + 5))
                    * math.sin(math.radians(d["i"]))
                    / math.sin(math.radians(inc))
                )
                mm = distance**2 * (1.33 * gas * d["hi"] + stars * d["lum"])
                return (vel**2 - distance * (gas * g * g + stars * disk**2)) / mm**power

            bounds = [max(0, coefficient(-1)), coefficient(1)]
            any_broad.append(bounds)
            held.append(
                [
                    name,
                    v,
                    e,
                    estimate,
                    abs(estimate - v) <= 3 * e,
                    bounds[0] <= c <= bounds[1],
                ]
            )
            if inner is not None:
                ri, vi, ei, gi, di, _ = inner
                bi = gi * abs(gi) + 0.5 * di**2
                Ai = vi**2 - bi
                require(Ai >= 0, "negative central inner amplitude")
                radial[name] = [
                    abs(math.sqrt(b + Ai) - v),
                    abs(math.sqrt(b + ri / rad * Ai) - v),
                    abs(math.sqrt(bi + c * m**power) - vi) <= 3 * ei
                    and abs(estimate - v) <= 3 * e,
                ]
        common = [max(x for x, _ in any_broad), min(y for _, y in any_broad)]
        results[label] = dict(
            development=len(cal),
            c=c,
            held=held,
            median_error=median(abs(a[3] - a[1]) for a in held),
            count_fixed=sum(a[4] for a in held),
            count_broad=sum(a[5] for a in held),
            broad_joint_bounds=common,
            paired=radial,
            both_fixed=sum(x[2] for x in radial.values()),
            shape_median_error=[median(x[j] for x in radial.values()) for j in (0, 1)],
        )
    require(
        [results[tag]["count_fixed"] for tag in ("additive", "quadrature")] == [15, 25]
        and [results[tag]["count_broad"] for tag in ("additive", "quadrature")]
        == [28, 39]
        and [results[tag]["both_fixed"] for tag in ("additive", "quadrature")]
        == [3, 6],
        "held astronomical outcomes",
    )
    return results, excluded


def lenses(io, orbit):
    edges = [9, 10.5, 10.8, 11.1, 11.5]
    rows = {}
    for pop, samples in io["lens_weights"].items():
        panels = []
        for j, (eff, obs, err) in enumerate(io["effective_stacks"][pop]):
            sig = [r[2][j] for r in samples]
            weight = [s**-2 for s in sig]
            w = [v / sum(weight) for v in weight]
            tv = 0.5 * (((min(sig) + 0.005) / (min(sig) - 0.005)) ** 2 - 1)
            syst = [r[3][j] for r in samples]
            wide = (
                2 * err
                + sum(s * v for s, v in zip(syst, w))
                + 0.005
                + tv * (max(syst) - min(syst))
                + 0.15
            )
            lo, hi = [10 ** ((x - 9) / 4) for x in edges[j : j + 2]]
            res = {}
            for tag in orbit:
                c = orbit[tag]["c"]
                bounds = []
                for direction, m in ((-1, lo), (1, hi)):
                    f = [
                        math.sqrt(
                            (c if tag == "quadrature" else c * m**2)
                            + 4300.917270 * m**2 / (r[0] - direction * 0.005)
                        )
                        for r in samples
                    ]
                    extra = (
                        10 ** ((eff + direction * 0.005 - 9) / 4)
                        + direction * tv * (hi - lo)
                        - lo
                    )
                    target = lo * sum(a * b for a, b in zip(w, f))
                    for idx in sorted(
                        range(len(w)), key=f.__getitem__, reverse=direction == 1
                    ):
                        use = min(w[idx] * (hi - lo), extra)
                        target += f[idx] * use
                        extra -= use
                    bounds.append(target + direction * tv * (max(f) * hi - min(f) * lo))
                res[tag] = [bounds, obs - wide <= bounds[1] and obs + wide >= bounds[0]]
            panels.append(
                dict(observed=obs, sensitivity=[obs - wide, obs + wide], comparison=res)
            )
        rows[pop] = panels
    counts = {
        p: [
            sum(v["comparison"][s][1] for v in panels)
            for s in ("additive", "quadrature")
        ]
        for p, panels in rows.items()
    }
    require(
        counts == {"All": [1, 2], "LTG": [1, 4]},
        "matched lensing stacks or mass weighting",
    )
    return rows, counts


def run(folder):
    io = json.loads((folder / "inputs.json").read_bytes())
    orbit, excluded = predictions(
        json.loads(gzip.decompress((folder / "inputs-sparc.json.gz").read_bytes()))
    )
    lens, counts = lenses(io, orbit)
    return dict(
        laboratory=lab(io),
        sky=orbit,
        excluded_sparc=excluded,
        matched_lensing=lens,
        lens_intersections=counts,
        full_criterion=False,
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--inputs", type=Path, default=HERE)
    cli.add_argument("--record", action="store_true", help="Create first receipt only")
    cli.add_argument("--require-full", action="store_true")
    args = cli.parse_args()
    start = perf_counter()
    values = run(args.inputs)
    hashes = {
        f: hashlib.sha256((args.inputs / f).read_bytes()).hexdigest()
        for f in ("inputs.json", "inputs-sparc.json.gz")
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
    measurements = values["laboratory"]
    print(
        "Collar nats and 99% interval", *[round(x, 8) for x in measurements["collar"]]
    )
    print(
        "Remote and independent midpoint contrasts",
        round(measurements["terminal"]["spectral"]["held"][0], 6),
        round(measurements["midpoint"]["internal"]["held"][0], 6),
    )
    print(
        "Held velocity errors",
        *[
            round(values["sky"][t]["median_error"], 3)
            for t in ("additive", "quadrature")
        ],
        "km/s; lens intersections",
        values["lens_intersections"],
        "HOLD",
    )
    if args.require_full:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""Recompute the native signed shells and compare their most generous cold-gravity ceiling to measured speeds."""

import argparse
import cmath
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
from statistics import median
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
G = 4.300917270e-6
KPC = 3.085677581491367e19
MASS_EDGES = (9.0, 10.5, 10.8, 11.1, 11.5)
TABLE2 = {
    "All": ((137.3, 11.5), (182.1, 10.8), (204.7, 8.2), (260.2, 6.2)),
    "LTG": ((137.4, 11.9), (180.1, 13.6), (200.5, 11.9), (236.1, 15.9)),
}


def norm2(x):
    return sum(y * y for y in x)


def angular_form(u, v):
    c = [
        u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3]
        for i in range(3)
    ]
    return norm2([a + b for a, b in zip(u, v)]) / 8 + norm2(c) / 16


def cos_deficit(u, v):
    # The native conjugate axes have entries 0, ±1, ±(sqrt(5)-1)/2.
    assert (2 * F(618033, 10**6) + 1) ** 2 < 5 < (2 * F(618035, 10**6) + 1) ** 2

    def coord(x):
        if x in (-1, 0, 1):
            return F(int(x))
        assert abs(abs(x) - 0.618034) < 1e-6
        return F(618034, 10**6) * (1 if x > 0 else -1)

    u, v = (list(map(coord, k)) for k in (u, v))
    if all(x == -y for x, y in zip(u, v)):
        return F(0), F(0)
    center = angular_form(u, v)
    # Replacing each coordinate by a number within 1e-6 changes the three
    # squared sums by <27e-6 and the squared cross product by <75e-6.
    error = F(9, 10**6)
    z0 = (F("3.14159") / 5) ** 2 * (center - error)
    z1 = (F("3.14160") / 5) ** 2 * (center + error)
    assert 0 < z0 < z1 < F(1, 4)
    return z0 / 2 - z1**2 / 24, z1 / 2 - z0**2 / 24 + z1**3 / 720


def moment_interval(a, x0, x1, passes):
    # Real component of M or M² at unlimited retries. M's denominator grows
    # and its squared sine uses monotonic 2x−x² in this measured domain.
    if passes == 1:
        n0, n1 = 1 - 2 * a * a * x1, 1 - 2 * a * a * x0
    else:
        n0 = (1 - 2 * a * a * x1) ** 2 - 4 * a * a * (2 * x1 - x1 * x1)
        n1 = (1 - 2 * a * a * x0) ** 2 - 4 * a * a * (2 * x0 - x0 * x0)
    assert n0 > 0
    t0 = (1 + 2 * a * (1 + a) * x0) ** passes
    t1 = (1 + 2 * a * (1 + a) * x1) ** passes
    timeout = 2 * passes * F(1, 2**32)
    return n0 / t1 - timeout, n1 / t0 + timeout


def bounds(u, v, passes):
    lo, hi = cos_deficit(u, v)
    if hi == 0:
        return [0.0, 0.0]
    p = moment_interval(F(1, 2), lo, hi, passes)
    q = moment_interval(F(15, 32), lo, hi, passes)
    # Difference is (Re M_pure^passes − Re M_mixed^passes)/36.
    low, high = (p[0] - q[1]) / 36, (p[1] - q[0]) / 36
    assert high < 0
    return [float(low), float(high)]


def shell_value(angle, passes):
    vals = []
    for a in (0.5, 15 / 32):
        z = (1 - a + a * cmath.exp(1j * angle)) / 2
        mt = sum(z**i for i in range(1, 33)) / (1 - 2**-32)
        vals.append((mt**passes).real)
    return (vals[0] - vals[1]) / 36


def native(data, flip):
    v = data["host_vectors"]
    path = data["route"]
    ss = []
    for a, b in zip(path[1:], path[2:]):
        u, w = v[a % 12], v[b % 12]
        angle = data["theta"] * math.sqrt(angular_form(u, w))
        nums = [shell_value(angle, j) for j in (1, 2)]
        certs = [bounds(u, w, j) for j in (1, 2)]
        for x, (lo, hi) in zip(nums, certs):
            y = -x if flip else x
            assert lo - 1e-15 <= y <= hi + 1e-15 and hi <= 0, (
                "A shell violates the signed source inference"
            )
        ss.append(
            {
                "from": a,
                "to": b,
                "out": nums[0],
                "retraced": nums[1],
                "rational_bounds": certs,
            }
        )
    t = data["cohort_trials"]
    d = len(ss)
    eps = 2 * math.sqrt(math.log(2 * 65536 / 0.01) / (2 * t))
    histories = []
    for lab in data["rows"]:
        h = []

        def sink(bank):
            return sum(k % 4 * n for k, n in enumerate(bank[1:])) / t

        for key, lo in lab["source"]["low"].items():
            z, back = map(int, key.split("/"))
            x = sum(
                v["out"] if i < z - back else v["retraced"]
                for i, v in enumerate(ss[:z])
            )
            hi = lab["source"]["high"][key]
            y = 2 * z * (sink(hi) - sink(lo))
            margin = 4 * z * (eps + 1 - (1 - 2**-32) ** (z + back))
            assert abs(y - x) <= margin + 1e-12
            h.append(
                dict(
                    outward=z,
                    back=back,
                    separation=1 + z - back,
                    computed_host=x,
                    measured_host=y,
                    host_count_band=[y - margin, y + margin],
                    measured_cold_sinks=y / 2,
                )
            )
        # At registration the same twelve destined hosts are all in the
        # common untravelled preparation. The untouched ticket bank weighs
        # them at their actual initial size; multiplying by zero would make
        # the starting measurement insensitive to a preloaded contrast.
        before = (
            2
            * d
            * (sink(lab["source"]["high"]["0/0"]) - sink(lab["source"]["low"]["0/0"]))
        )
        initial_width = 4 * d * eps
        final = next(row for row in h if row["outward"] == d and row["back"] == d)
        closure = [
            final["host_count_band"][0] - before - initial_width,
            final["host_count_band"][1] - before + initial_width,
        ]
        assert abs(before) < initial_width and closure[1] < 0
        histories.append(
            dict(
                seed=lab["seed"],
                stages=h,
                initial_same_twelve_rungs=before,
                initial_same_twelve_band=[
                    before - initial_width,
                    before + initial_width,
                ],
                returned_minus_initial_same_twelve=final["measured_host"] - before,
                returned_minus_initial_same_twelve_band=closure,
            )
        )
    return dict(
        shells=ss,
        active=sum(v["rational_bounds"][0][1] < 0 for v in ss),
        histories=histories,
    )


def rings_and_stocks(t1, t2):
    rings = defaultdict(list)
    for line in t2.splitlines():
        name, _, r, v, e, gas, disk, bulge, *_ = line.split()
        gs, ds = float(gas), float(disk)
        rings[name].append(
            (float(r), float(v), float(e), gs * abs(gs), ds * abs(ds), float(bulge))
        )
    assert len(rings) == 175 and sum(map(len, rings.values())) == 3391
    for line in t1.splitlines():
        name = line[:11].strip()
        if sha256(name.encode("ascii")).digest()[0] & 1:
            continue

        def f(a, b):
            return float(line[a - 1 : b])

        d, ed, inc, ei, lum, scale, hi, rhi, quality = (
            f(*ab)
            for ab in (
                (16, 21),
                (23, 27),
                (31, 34),
                (36, 39),
                (41, 47),
                (72, 76),
                (87, 93),
                (94, 99),
                (113, 115),
            )
        )
        rs = sorted(rings[name])

        def eligible(row):
            rad, _, _, gas, disk, _ = row
            return (
                rad >= 4 * scale
                and 0 < (gas + 0.5 * disk) * 1e6 / (rad * KPC) <= 1.2e-11
            )

        if (
            quality > 2
            or inc < 30
            or min(lum, scale) <= 0
            or any(row[5] for row in rs)
            or not eligible(rs[-1])
        ):
            continue
        other = [row for row in rs if row[0] <= 0.8 * rs[-1][0] and eligible(row)]
        yield (name, d, ed, inc, ei, rhi), rs[-1], min(other) if other else None


def orbit(star, row, broad):
    _, dist, ed, inc, ei, _ = star
    radius, velocity, delta, gas, disk, _ = row
    levels = (0.8, 1.2) if broad else (1.0,)
    stars = (0.3, 0.8) if broad else (0.5,)
    distances = (1 - ed / dist, 1 + ed / dist) if broad else (1.0,)
    assert min(distances) > 0

    def ordinary(rat, w, m):
        return rat * (w * gas + m * disk)

    vc2 = max(ordinary(*xyz) for xyz in product(distances, levels, stars))
    low = max(0, velocity - 3 * delta - (5 if broad else 0))
    proj = math.sin(math.radians(inc)) / math.sin(
        math.radians(min(90, inc + (ei if broad else 0)))
    )
    mass_needed = low**2 * proj**2 - vc2
    return dict(
        required_extra_v2_lower=mass_needed,
        vobs_lower=low * proj,
        vbar_upper=math.sqrt(vc2),
        positive_floor_acceleration_m_s2=max(0, mass_needed)
        * 1e6
        / (max(distances) * radius * KPC),
    )


def galaxies(t1, t2):
    rows = []
    for star, outer, inner in rings_and_stocks(t1, t2):

        def record(row):
            r, v, _, g, d, _ = row
            return dict(
                r_kpc=r,
                central_extra_v2=v * v - g - 0.5 * d,
                fixed=orbit(star, row, False),
                broad=orbit(star, row, True),
            )

        rows.append(
            dict(
                name=star[0],
                beyond_hi=0 < star[-1] <= outer[0],
                outer=record(outer),
                inside_pair=record(inner) if inner else None,
            )
        )
    joint = {}
    for label, cohort in (
        ("outer", rows),
        ("outer_beyond_hi", [r for r in rows if r["beyond_hi"]]),
    ):
        joint[label] = dict(
            n=len(cohort),
            central=sum(r["outer"]["central_extra_v2"] > 0 for r in cohort),
        )
        for tag in ("fixed", "broad"):
            joint[label][tag] = sum(
                r["outer"][tag]["required_extra_v2_lower"] > 0 for r in cohort
            )
        floors = [
            r["outer"]["broad"]["positive_floor_acceleration_m_s2"] for r in cohort
        ]
        joint[label]["median_minimum_missing_acceleration_m_s2"] = median(floors)
    pairs = [row for row in rows if row["inside_pair"]]
    joint["two_rings"] = {"n": len(pairs)}
    for tag in ("fixed", "broad"):

        def need(row):
            return row[tag]["required_extra_v2_lower"] > 0

        joint["two_rings"][tag] = {
            "both_rings": sum(
                need(r["outer"]) and need(r["inside_pair"]) for r in pairs
            ),
            "at_least_one": sum(
                need(r["outer"]) or need(r["inside_pair"]) for r in pairs
            ),
        }
    return {"subsets": joint, "galaxies": rows}


def lenses(raw):
    z = {}
    for name, tab in TABLE2.items():
        source = []
        for line in raw.splitlines():
            if line[:24].strip() != name:
                continue
            rad = float(line[25:32])
            if 50 < rad < 300:
                data = list(map(float, line[33:].split()))
                source.append((rad, data[::3], data[1::3], data[2::3]))
        assert len(source) == 6 and source[-1][0] == 291.07
        rows = []
        for j, (mean, sigma) in enumerate(tab):
            m = 10 ** (MASS_EDGES[j + 1] + 0.1)
            radii, vs, errors, systematics = map(
                list, zip(*[(r, v[j], e[j], s[j]) for r, v, e, s in source])
            )
            uppers = [math.sqrt(G * m / (r - 0.005)) for r in radii]
            w = [1 / e**2 for e in errors]
            w = [p / sum(w) for p in w]
            tv = 0.5 * (((min(errors) + 0.005) / (min(errors) - 0.005)) ** 2 - 1)

            def weighted(values):
                return sum(p * x for p, x in zip(w, values))

            obs = (
                mean
                - 2 * sigma
                - weighted(systematics)
                - 0.005
                - tv * (max(systematics) - min(systematics))
                - 0.15
            )
            denom = weighted(uppers) + tv * (max(uppers) - min(uppers))
            assert abs(weighted(vs) - mean) < 0.1
            outer = vs[-1] - 2 * errors[-1] - systematics[-1] - 0.020
            rows.append(
                dict(
                    mass_bin=MASS_EDGES[j : j + 2],
                    granted_mass_upper=m,
                    outermost_kpc=radii[-1],
                    outer_vobs_lower=outer,
                    outer_vmax=uppers[-1],
                    six_radius_vobs_lower=obs,
                    six_radius_vmax=denom,
                    excludes_outer=outer > uppers[-1],
                    excludes_six_radius=obs > denom,
                )
            )
        z[name] = rows
    return z


def primary_copies(cds, author, columns, expected):
    original = [line.split() for line in cds.splitlines()]
    ids = {r[0] for r in original}
    deposited = [
        line.split()
        for line in author.splitlines()
        if line.split() and line.split()[0] in ids
    ]

    def all_rows(values):
        return Counter((r[0], *(float(x) for x in r[1 : columns + 1])) for r in values)

    assert len(original) == len(deposited) == expected and all_rows(
        original
    ) == all_rows(deposited)
    return {"matched_records": expected, "numeric_fields_per_record": columns}


def run(flip):
    with ZipFile(HERE / "observations.zip") as z:
        sources = json.loads(z.read("source.json"))
        for k, ch in sources["files_sha256"].items():
            assert sha256(z.read(k)).hexdigest() == ch
        t1, t2 = (z.read(k).decode("ascii") for k in ("table1.dat", "table2.dat"))
        return dict(
            originals={
                "sample": primary_copies(
                    t1, z.read("author1.mrt").decode("ascii"), 17, 175
                ),
                "rings": primary_copies(
                    t2, z.read("author2.mrt").decode("ascii"), 9, 3391
                ),
            },
            native=native(json.loads(z.read("native.json")), flip),
            disks=galaxies(t1, t2),
            lensing=lenses(z.read("lensing.txt").decode("ascii")),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--emit", action="store_true")
    p.add_argument("--mutate-sign", action="store_true")
    a = p.parse_args()
    result = run(a.mutate_sign)
    if a.emit:
        print(json.dumps(result, indent=2))
    else:
        print(
            "Native strictly negative outward and retraced shells",
            result["native"]["active"],
            "of",
            len(result["native"]["shells"]),
        )
        print("SPARC sign requirements", result["disks"]["subsets"])
        for lab, rows in result["lensing"].items():
            print(
                lab,
                "outer speed floors/ceilings in km/s",
                [
                    (round(r["outer_vobs_lower"], 2), round(r["outer_vmax"], 2))
                    for r in rows
                ],
            )

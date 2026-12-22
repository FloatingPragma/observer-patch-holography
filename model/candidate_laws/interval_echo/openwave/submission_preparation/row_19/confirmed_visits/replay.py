"""Independent standard-library reduction of the first-visit records and held astronomical forecasts."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, cos, exp, expm1, isclose, log, log1p, pi, sqrt
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent


def response(x, L):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    a = sqrt(x)
    v = L * (log1p(-a) - log1p(a))
    return a * (-expm1(v)) / (1 + exp(v))


def rational(L, h):
    return sum(comb(L, q) * h ** ((q + 1) // 2) for q in range(1, L + 1, 2)) / sum(
        comb(L, q) * h ** (q // 2) for q in range(0, L + 1, 2)
    )


def chance(p, m, k, L, mode):
    if mode == "frozen":
        return p**k * response(0.25, L)
    if mode == "double_probe":
        return 0.0
    return response(-expm1(m * log1p(-0.25 * p**k)), L)


def ci(count, N, budget=4096):
    assert isinstance(count, int) and 0 <= count <= N and N > 0
    q = count / N
    limit = log(2 * budget / 0.01) / N

    def kl(p):
        return (q * log(q / p) if q else 0.0) + (
            (1 - q) * log((1 - q) / (1 - p)) if q < 1 else 0.0
        )

    def end(a, b, low):
        for _ in range(55):
            m = (a + b) / 2
            if m == a or m == b:
                break
            if (kl(m) > limit) == low:
                a = m
            else:
                b = m
        return a if low else b

    return [end(0.0, q, True) if q else 0.0, end(q, 1.0, False) if q < 1 else 1.0]


def panel(lab):
    survey = lab["survey"]
    cal = lab["calibration"]
    N = lab["terminal_shots"]
    width = sqrt(log(2 * lab["comparison_budget"] / 0.01) / (2 * N))
    pfields = {}
    for part in ("native", "coordinate_chart"):
        for k, row in survey[part].items():
            truth = row.get("p", row.get("predicted"))
            band = ci(row["hits"], row["enrolled"]) if "hits" in row else [truth, truth]
            assert band[0] - 1e-13 <= truth <= band[1] + 1e-13
            pfields[k] = (truth, band)
    q = Q(1, 64)
    for length in (3, 23):
        assert abs(float(rational(length, q)) - response(float(q), length)) < 1e-14
    assert cal["ordinary_single_gain"] == 0.25 and cal["ordinary_double_gain"] == 0
    d = Q(51, 1024)
    dense = [0.25] * 4
    sparse = [float(Q(1, 4) + d * x) for x in (-1, 1, 1, -1)]
    assert all(abs(x - y) < 1e-13 for x, y in zip(cal["reversed"], sparse, strict=True))
    # The undisturbed facing source is a common modular reference for all arms.
    score = [-log(x) for x in (sparse[1], sparse[0], sparse[0], sparse[1])]
    K = sum((x - y) * z for x, y, z in zip(sparse, dense, score, strict=True))

    def work(counts, k, menu):
        u, v = counts
        c = 4 * k
        return menu * (c * u + (c + 1 - c * (1 + cos(pi / c)) / 2) * v) / N

    def head_work(counts):
        u, v = counts
        return (8 * u + (9 - 8 * (1 + cos(pi / 8)) / 2) * v) / N

    bank = {}
    for key, row in lab["cases"].items():
        loc = row["location"]
        p, band = pfields[loc]
        m = row["emitters"]
        k = row["visits"]
        L = row["L"]
        mode = row["control"]
        predicted = chance(p, m, k, L, mode)
        assert abs(predicted - row["predicted"]) < 1e-12
        forecast = [chance(v, m, k, L, mode) for v in band]
        c, n = row["return_counts"]
        observed = ci(c, n + c)
        assert observed[0] <= predicted <= observed[1]
        base = lab["cases"][f"{loc}:4/4/23/double_probe"]
        weights = [a + predicted * (b - a) for a, b in zip(dense, sparse, strict=True)]
        assert sum(row["words"]) == N
        for n, prob in zip(row["words"], weights, strict=True):
            assert abs(n / N - prob) < width
        for k2, n in enumerate(row["rail_dark"]):
            expected = sum(
                q * x[k2] for q, x in zip(weights, cal["rail_sharp_dark"], strict=True)
            )
            assert abs(n / N - expected) < width
        for n, z in zip(row["head_dark"], cal["head_conditional_dark"], strict=True):
            assert abs(n / N - z * predicted) < width
        meter = work(row["rail_dark"], 8, cal["rail_menu"]) - work(
            base["rail_dark"], 8, cal["rail_menu"]
        )
        price = head_work(row["head_dark"])
        entropy = sum(
            (n - b) * v / N
            for n, b, v in zip(row["words"], base["words"], score, strict=True)
        )
        # The two-valued modular score is itself one bounded trial variable.
        for readings, expected in ((row["words"], weights), (base["words"], dense)):
            assert abs(
                sum(
                    (n / N - w) * s
                    for n, w, s in zip(readings, expected, score, strict=True)
                )
            ) <= width * (max(score) - min(score))
        rail_error = 2 * width * cal["rail_menu"] * (33 + 16 * (1 - cos(pi / 32)))
        head_error = width * (9 + 4 * (1 - cos(pi / 8)))
        entropy_error = 2 * width * (max(score) - min(score))
        assert abs(meter - 65 * float(d) * predicted) <= rail_error + 1e-10
        assert abs(price - 8.5 * predicted) <= head_error + 1e-10
        assert abs(entropy - K * predicted) <= entropy_error + 1e-10
        z = 0.25 * m * p**k
        bank[key] = dict(
            exact=predicted,
            ordinary_record_forecast=forecast,
            return_interval=observed,
            connected_entropy=[entropy, entropy_error],
            local_rail_work=[meter, rail_error],
            persistent_head_work=[price, head_error],
            square_root_fraction=predicted / sqrt(z) if mode == "fresh" and z else None,
        )
    j = lab["joined"]
    p, pband = pfields[j["location"]]
    measured = ci(j["arrivals"], j["enrolled"])
    exact = chance(p, 1, 4, 23, "fresh")
    assert (
        measured[0] < exact < measured[1]
        and j["appointments"] >= j["enrolled"]
        and sum(j["words"]) == j["enrolled"]
    )
    for i, n in enumerate(j["words"]):
        lo, hi = ci(n, j["enrolled"])
        assert lo <= 0.25 + exact * (sparse[i] - 0.25) <= hi
    return dict(
        cases=len(bank),
        ordinary_per_success=dict(
            connected_entropy_nats=K,
            rail_contact_work=65 * float(d),
            retained_head_work=8.5,
        ),
        joined=dict(
            **j,
            observed=measured,
            from_ordinary=[chance(v, 1, 4, 23, "fresh") for v in pband],
        ),
        arms=bank,
    )


def shell_kernel4(r, t, a):
    # Closed antiderivative of d min(1,(a/d)^4), evaluated at the angular endpoints.
    if r == 0 or t == 0:
        return min(1.0, (a / max(r, t, 1e-100)) ** 4)
    near, far = abs(r - t), r + t

    def primitive(d):
        return d * d / 2 if d <= a else a * a - a**4 / (2 * d * d)

    return (primitive(far) - primitive(near)) / (2 * r * t)


def independent_speeds(row, a, L, m0, rho, G):
    shells = []
    for lo, hi, s in zip(
        row["edges"][:-1], row["edges"][1:], row["surface_msun_pc2"], strict=True
    ):
        # Midpoints in area, retaining the measured mass of each original annulus exactly.
        num = max(12, int((hi - lo) * 40 / a))
        weight = pi * (hi * hi - lo * lo) * s * 1e6 / num
        if weight:
            shells.extend(
                (sqrt(lo * lo + (hi * hi - lo * lo) * (j + 0.5) / num), weight)
                for j in range(num)
            )
    prev = mass = 0.0
    speeds = []
    for end, ordinary in zip(row["radius_kpc"], row["baryons_kms"], strict=True):
        n = max(4, int((end - prev) * 28 / a))
        size = (end - prev) / n
        for j in range(n):
            r = prev + (j + 0.5) * size
            J = sum(m * shell_kernel4(r, t, a) for t, m in shells)
            mass += 4 * pi * size * r * r * rho * response(-expm1(-0.25 * J / m0), L)
        speeds.append(sqrt(ordinary**2 + G * mass / end))
        prev = end
    return speeds


def astro(data, j, table=None):
    fit = j["a0.8/v4/L23/finite"]
    L = 23
    a = 0.8
    A = fit["density_coefficient"]
    m0 = fit["emitter_mass_msun"]
    assert fit["calibrator"] == "NGC3198" and len(data["maps"]) == 10
    if table is not None:
        raw = table.read_bytes()
        assert sha256(raw).hexdigest() == data["lens_table_sha256"]
        (row,) = [
            x.split()
            for x in raw.decode().splitlines()
            if len(x.split()) == 14 and x.split()[:2] == ["All", "291.07"]
        ]
        assert list(map(float, row[2:])) == sum(data["lens"]["v_stat_syst_kms"], [])
    errors = []
    held = []
    bare = []
    within = 0
    bare_within = 0
    G = data["G"]
    for name, row in data["maps"].items():
        v = independent_speeds(row, a, L, m0, A, G)
        errors.extend(
            abs(x - y)
            for x, y in zip(v, fit["by_galaxy"][name]["predicted"], strict=True)
        )
        if name != "NGC3198":
            for v1, v0, obs, e in zip(
                v,
                row["baryons_kms"],
                row["observed_kms"],
                row["error_kms"],
                strict=True,
            ):
                within += abs(v1 - obs) <= 2 * e
                bare_within += abs(v0 - obs) <= 2 * e
                held.append(abs(v1 - obs))
                bare.append(abs(v0 - obs))
    assert max(errors) < 0.15
    assert (
        within == fit["held"]["within_2"]
        and bare_within == fit["ordinary_only"]["within_2"]
    )
    assert (
        len(held) == 332
        and abs(median(held) - fit["held"]["median_absolute_kms"]) < 0.1
    )
    cap = A * 0.25 * L * 16 * pi * a**3 / (3 * m0)
    assert isclose(
        cap, fit["absolute_additional_to_baryonic_ceiling_any_placement"], rel_tol=1e-13
    )
    for lens in fit["compact_lenses"]:
        high = lens["bin_edge_masses"][1]
        R = lens["radius_kpc"]
        v, stat, syst = lens["measured"]
        unbounded_clock = sqrt(
            G * high / R + 4 * pi * G * A * a * a * sqrt(0.25 * high / m0)
        )
        assert isclose(
            unbounded_clock, lens["all_clock_compact_upper_kms"], rel_tol=1e-12
        )
        for tag, mult, sigma in (
            ("nominal_bin_ceiling", 1.0, 2.0),
            ("doubled_baryons", 2.0, 2.0),
            ("simultaneous_doubled", 2.0, 2.2414027276),
        ):
            b = lens["extent_bounds"][tag]
            req = (v * v - 2 * v * (sigma * stat + syst)) * R / G * 999 / 1001
            assert isclose(req, b["minimum_total_mass_msun"], rel_tol=1e-12)
            assert (
                0 < b["minimum_noncentral_fraction"] < 1
                and req > b["compact_total_mass_msun"]
            )
            # Independently integrate the three pieces of min(1,t²/s²,L*t⁴/s⁴),
            # s = r-D. The certified lower extent rounds down to a tenth of a kpc.
            mass = high * mult
            t = a * (0.25 * mass / m0) ** 0.25
            j = t * sqrt(L)

            def stock(D):
                inner = (D + t) ** 3 / 3
                middle = t * t * (j - t + 2 * D * log(j / t) + D * D * (1 / t - 1 / j))
                outer = L * t**4 * (1 / j + D / j**2 + D * D / (3 * j**3))
                return 4 * pi * A * (inner + middle + outer)

            lower = b["analytic_support_lower_kpc"]
            assert lower <= b["minimum_support_radius_kpc"] + 1e-8
            if lower:
                assert (
                    stock(int(10 * lower) / 10) + mass
                    < req
                    <= stock((int(10 * lower) + 1) / 10) + mass
                )
            else:
                assert stock(0) + mass >= req
    return dict(
        held_rings=len(held),
        held_within_two=int(within),
        ordinary_within_two=int(bare_within),
        median_absolute_kms=median(held),
        ordinary_median_absolute_kms=median(bare),
        max_independent_speed_difference_kms=max(errors),
        universal_homogeneous_stock_ratio=cap,
        compact_lenses=fit["compact_lenses"],
    )


def run():
    def data(name):
        return json.loads((HERE / name).read_bytes())

    local_table = HERE / "published_lensing_table.txt"
    table = (
        local_table
        if local_table.is_file()
        else HERE.parent / "data/flow_lens_table.txt"
    )
    return dict(
        native=panel(data("records.json")),
        astronomy=astro(data("maps.json"), data("galaxies.json"), table),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    j = run()
    dst = HERE / "analysis.json"
    if a.write:
        dst.write_text(json.dumps(j, indent=1) + "\n")
    else:

        def matches(x, y):
            if isinstance(x, dict):
                return x.keys() == y.keys() and all(
                    matches(v, y[k]) for k, v in x.items()
                )
            if isinstance(x, list):
                return len(x) == len(y) and all(matches(u, v) for u, v in zip(x, y))
            if isinstance(x, float):
                return isclose(x, y, abs_tol=1e-9, rel_tol=1e-9)
            return x == y

        assert matches(j, json.loads(dst.read_bytes()))
    print(j["native"]["joined"])
    print(
        j["astronomy"]["held_within_two"],
        j["astronomy"]["held_rings"],
        j["astronomy"]["max_independent_speed_difference_kms"],
    )

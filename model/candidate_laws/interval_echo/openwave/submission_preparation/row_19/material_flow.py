"""Independent offline reduction of the two-double current, radial work and light records."""

from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from math import log, sqrt
from pathlib import Path
import json

DATA = Path(__file__).resolve().parent / "data"


def read(name):
    return json.loads((DATA / name).read_bytes())


def digest(name):
    return sha256((DATA / name).read_bytes()).hexdigest()


def close(a, b, eps=2e-9):
    assert abs(a - b) <= eps, (a, b)


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


@lru_cache(maxsize=120000)
def frequency(k, n):
    """Find the endpoints satisfying both binomial Bernstein inequalities."""
    assert isinstance(k, int) and 0 <= k <= n
    mean = k / n
    L = log(4 * 131072 / 0.01)

    def accept(p):
        return abs(mean - p) <= sqrt(2 * L * min(p, 1 - p) / n) + 2 * L / (3 * n)

    def endpoint(edge):
        inner = mean
        if accept(edge):
            return edge
        for _ in range(57):
            m = (inner + edge) / 2
            if accept(m):
                inner = m
            else:
                edge = m
        return edge

    return max(0.0, endpoint(0.0) - 3e-15), min(1.0, endpoint(1.0) + 3e-15)


def weighed(k, n, w=1):
    return tuple(x * w for x in frequency(k, n))


def decode(board, bank, n, t):
    hist = bank["selected_double"]
    assert sum(sum(sum(v) for v in shell) for shell in hist) == n
    assert all(
        len(s) == 2 and all(len(row) == 3 and min(row) >= 0 for row in s) for s in hist
    )
    k = 4 * board["kappa"]
    cap = board["cap"]
    assert (
        len(hist)
        == len(bank["odd"])
        == len(bank["energy"])
        == len(cap)
        == len(board["seams"])
    )
    out = []
    for i, shell in enumerate(hist):
        occupied = sum(sum(sum(r) for r in s) for s in hist[: i + 1])
        bonds = sum(sum(s[1]) for s in hist[: i + 1])
        N = weighed(occupied, n, 2)
        B = weighed(bonds, n)
        K = weighed(bank["odd"][i], n, board["seams"][i])
        E = weighed(bank["energy"][i], n, cap[i])
        inc = sum(row[0] for row in hist[i + 1]) if i + 1 < len(hist) else 0
        outgo = sum(row[2] for row in shell)
        S = (
            minus(weighed(inc, n, k), weighed(outgo, n, k))
            if i + 1 < len(hist)
            else (0.0, 0.0)
        )
        expected = (
            6 * k * N[0] - 2 * k * B[1] + K[0] + S[0],
            6 * k * N[1] - 2 * k * B[0] + K[1] + S[1],
        )
        assert expected[0] <= E[1] and E[0] <= expected[1]
        out.append(dict(key=[t, i], N=N, B=B, K=K, S=S, E=E))
    return out


def audit_order(items, declared):
    pairs = [(a, b) for a in items for b in items if a["N"][1] < b["N"][0]]
    assert declared["strict_comparisons"] == len(pairs)
    best = [0.0, 0.0, 0.0]
    low, high = 0.0, 1.0
    for a, b in pairs:
        at0 = a["E"][0] - b["E"][1]
        at1 = at0 + b["S"][0] - a["S"][1]
        best = [
            max(candidate, old)
            for candidate, old in zip((at0, at1, min(at0, at1)), best, strict=True)
        ]
        slope = b["S"][0] - a["S"][1]
        if slope > 0:
            high = min(high, -at0 / slope)
        elif slope < 0:
            low = max(low, -at0 / slope)
        elif at0 > 0:
            low, high = 1.0, 0.0
    for v, kind in zip(best, ("symmetric", "occupied_endpoint", "both"), strict=True):
        witness = declared["best"][kind]
        close(v, witness["energy_lower"] if witness else 0, 3e-8)
        if witness:
            a, b = (
                next(p for p in items if p["key"] == witness[key])
                for key in ("fewer", "more")
            )
            assert a["N"][1] < b["N"][0]
    allowed = declared["remaining_boundary_weights"]
    assert (low > high) == (allowed is None)
    if allowed is not None:
        for a, b in zip((low, high), allowed, strict=True):
            close(a, b, 2e-7)


def native(raw, summary, base):
    assert raw["input_sha256"] == digest("release_transport.json")
    assert (
        raw["shots"] == 2**44
        and raw["comparison_budget"] == 131072
        and raw["family_error"] == 0.01
    )
    for name, board in raw["panels"].items():
        parent = base["panels"][name]
        result = summary["panels"][name]
        degrees = {v: 0 for e in parent["seams"] for v in e}
        edges = {tuple(e) for e in parent["seams"]}
        for a, b in edges:
            degrees[a] += 1
            degrees[b] += 1
        bounds = []
        for (a, b), word in zip(parent["launches"], board["sharp"], strict=True):
            adj = (a, b) in edges
            degree = degrees[a] + degrees[b] - 2 * adj
            assert word == {"adjacent": adj, "moves": degree}
            bounds.append(
                ((max(degree / 2, 12 - degree / 2) + sqrt(degree) / 2) / 64) ** 2
            )
        if board["kappa"] == 8:
            lo, hi = (51 / 1024) * (1 - sum(bounds[1:])), (51 / 1024) * (1 + bounds[0])
            for v, b in zip(
                (lo, hi), result["binding"]["all_time_facing_excess"], strict=True
            ):
                close(v, b)
        for sample_key in ("samples", "frozen"):
            histories = {}
            for t, arms in board[sample_key].items():
                for arm, bank in arms.items():
                    points = decode(board, bank, raw["shots"], int(t))
                    histories.setdefault(arm, []).extend(points)
                    if board["kappa"] == 8 and arm in ("00", "01", "10", "11"):
                        err = bounds[("00", "01", "10", "11").index(arm)]
                        B = points[-1]["B"]
                        assert B[1] >= 1 - err if arm == "11" else B[0] <= err
            for arm, points in histories.items():
                if sample_key == "frozen":
                    audit_order(points, result["frozen"][arm])
                else:
                    for s, times in (
                        ("combined", raw["old_times"] + raw["new_times"]),
                        ("held", raw["new_times"]),
                        ("original", raw["old_times"]),
                    ):
                        audit_order(
                            [p for p in points if p["key"][0] in times],
                            result["comoving_order"][arm][s],
                        )


def selection(raw, matched, summary):
    assert (
        matched["input_sha256"] == digest("flow_records.json")
        and matched["shots"] == 2**48
    )
    targets = list(map(Q, ("3/4", "1", "5/4", "3/2", "7/4", "15/8", "31/16")))
    assert sorted(map(Q, matched["calibration_targets"])) == targets
    assert sorted(map(Q, list(summary["matched"]) + matched["unbracketed"])) == targets
    assert sorted(map(Q, summary["matched"])) == targets[-2:]
    b = raw["panels"]["80/8"]
    for q, result in summary["matched"].items():
        arms = {}
        for cap in (0, 1):
            for sign in (0, 1):
                reading = matched["measurements"][f"{q}/{cap}/{sign}"]
                t = reading["tick"] / matched["time_denominator"]
                assert reading["cut"] == cap and Q(reading["target"]) == Q(q)
                last, counts = reading["calibration"][-1]
                f = (
                    2
                    * sum(
                        w * v for w, v in zip((205, 307, 307, 205), counts, strict=True)
                    )
                    / (1024 * matched["shots"])
                )
                assert (
                    last == reading["tick"]
                    and abs(f - float(Q(q) + Q(reading["offset"]))) < 6e-6
                )
                for arm, bank in reading["arms"].items():
                    p = decode(b, bank, matched["shots"], t)[cap]
                    arms.setdefault(arm, []).append(p)
                    if arm == "reversed/sparse":
                        assert p["N"][0] > Q(q) if sign else p["N"][1] < Q(q)
        for name, pts in arms.items():
            audit_order(pts, result["all_arms"][name])
        pts = arms["reversed/sparse"]
        a, bp = (
            next(p for p in pts if p["key"] == result[k]) for k in ("late", "early")
        )
        for key in ("N", "B", "K", "E", "S"):
            recorded = result["components"]["surface" if key == "S" else key]
            for r, new in zip(recorded, minus(a[key], bp[key]), strict=True):
                close(r, new)
        lo = result["components"]["E"][0]
        lo1 = lo - result["components"]["surface"][1]
        close(2 * lo / 780, result["lower_optical_mass_change"])
        close(
            2 * min(lo, lo1) / 780,
            result["lower_optical_mass_change_all_boundary_weights"],
        )


def captured_mass(bank, cap, n, q, weight):
    prevN = prevE = Q(0)
    tot = 0
    hist = bank["selected_double"]
    for i, row in enumerate(hist):
        tot += sum(map(sum, row))
        nxt = Q(2 * tot, n)
        surface = Q(32, n) * (
            (sum(r[0] for r in hist[i + 1]) if i + 1 < len(hist) else 0)
            - sum(r[2] for r in row)
        )
        E = Q(cap[i]) * bank["energy"][i] / n - weight * surface
        if prevN <= q <= nxt and nxt > prevN:
            return (prevE + (q - prevN) * (E - prevE) / (nxt - prevN)) / 780
        prevN, prevE = nxt, E
    raise ValueError("unresolved tracer aperture")


def population_intervals(board, bank, n, q, weight):
    """Interpolate both energy meters at a count resolved between two shells."""
    previous_n = (0.0, 0.0)
    previous_e = [(0.0, 0.0)] * 2
    for row in decode(board, bank, n, 0):
        count, bond, odd, surface = (row[k] for k in ("N", "B", "K", "S"))
        direct = minus(row["E"], tuple(weight * s for s in surface))
        component = tuple(
            192 * count[i] - 64 * bond[1 - i] + odd[i] + (1 - weight) * surface[i]
            for i in (0, 1)
        )
        totals = (direct, component)
        if previous_n[1] < q < count[0]:
            fractions = [(q - a) / (b - a) for a in previous_n for b in count]
            result = []
            for left, right in zip(previous_e, totals, strict=True):
                candidates = [
                    ((1 - f) * a + f * b) / 780
                    for a in left
                    for b in right
                    for f in fractions
                ]
                result.append((min(candidates) - 1e-13, max(candidates) + 1e-13))
            return result
        previous_n, previous_e = count, totals
    raise ValueError("population count crosses a shell boundary")


def rays(geo):
    h, tick = Q(1, 256), Q(1, 2**48)

    def velocity(raw):
        v = (raw[2] - raw[0]) * tick / (2 * h)
        err = h * h / 600 + tick / h
        return v - err, v + err

    doubles = []
    for row in geo["readings"]:
        raw = row["raw"]
        assert all(
            len(v) == 3 and all(type(k) is int and k > 0 for k in v)
            for v in raw.values()
        )
        assert raw["screen"][1] == raw["outgoing"][1] == raw["incoming"][1]
        r = [tick * (raw["screen"][1] + s) for s in (-1, 1)]
        optical = [
            x * (1 + y * z)
            for x in r
            for y in velocity(raw["outgoing"])
            for z in velocity(raw["incoming"])
        ]
        accel = (
            (raw["screen"][2] + raw["screen"][0] - 2 * raw["screen"][1]) * tick / h**2
        )
        er = h * h / 1200 + 4 * tick / h**2
        assert all(
            a * x + v * v > 0
            for a in (accel - er, accel + er)
            for x in r
            for v in velocity(raw["screen"])
        )
        pressure = [
            -a / x - v * v / (2 * x * x)
            for x in r
            for v in velocity(raw["screen"])
            for a in (accel - er, accel + er)
        ]
        for numbers, key, source in [
            (optical, "twice_optical_mass", "source_twice_mass"),
            (pressure, "four_pi_G_pressure", "source_four_pi_G_pressure"),
        ]:
            for v, w in zip(
                (min(numbers), max(numbers)), row["interval"][key], strict=True
            ):
                close(float(v), w, 2e-15)
            assert float(min(numbers)) <= row[source] <= float(max(numbers))
        doubles.append((float(min(optical)), float(max(optical))))
    return minus(doubles[-1], doubles[0])


def optical(raw, matched, summary, optic):
    assert (Q(optic["tick"]), Q(optic["span"])) == (Q(1, 2**48), Q(1, 256))
    assert all(
        optic["input_sha256"][k + ".json"] == digest(f"flow_{k}.json")
        for k in ("records", "matched", "analysis")
    )
    assert min(rays(optic["ordinary"])) <= 0 <= max(rays(optic["ordinary"]))
    for key, c in optic["cases"].items():
        q, w = key.rsplit("/", 1)
        mass = [
            captured_mass(
                matched["measurements"][f"{q}/{part}"]["arms"]["reversed/sparse"],
                raw["panels"]["80/8"]["cap"],
                matched["shots"],
                Q(q),
                int(w),
            )
            for part in ("0/1", "1/0")
        ]
        body = c["geometry"]
        assert list(map(Q, body["endpoint_mass"])) == mass
        low = summary["matched"][q][
            "lower_optical_mass_change"
            if w == "0"
            else "lower_optical_mass_change_all_boundary_weights"
        ]
        close(c["interpolation_free_lower"], low)
        actual = rays(body)
        assert actual[0] > low and actual[0] <= 2 * (mass[1] - mass[0]) <= actual[1]
        assert body["readings"][1]["interval"]["four_pi_G_pressure"][0] > 0
        zero = rays(c["constant_mass_control"])
        assert zero[0] <= 0 <= zero[1]
        start, end = [
            population_intervals(
                raw["panels"]["80/8"],
                matched["measurements"][f"{q}/{part}"]["arms"]["reversed/sparse"],
                matched["shots"],
                float(Q(q)),
                int(w),
            )
            for part in ("0/1", "1/0")
        ]
        for before, after, declared in zip(
            start, end, c["direct_and_component_population_intervals"], strict=True
        ):
            computed = [2 * v for v in minus(after, before)]
            for v, reported in zip(computed, declared, strict=True):
                close(v, reported, 3e-12)
            assert (
                computed[0] > 0
                and computed[0] <= actual[1]
                and computed[1] >= actual[0]
            )


def lenses(j):
    inputs = read("flow_lens_inputs.json")
    table = inputs["mistele_all"]["outer"]
    published = DATA / "flow_lens_table.txt"
    assert digest(published.name) == inputs["mistele_table1_sha256"]
    lines = [
        line
        for line in published.read_text().splitlines()
        if line[:24].strip() == "All"
    ]
    assert len(lines) == 15
    at_300 = max(
        (line for line in lines if float(line[25:32]) <= 300),
        key=lambda r: float(r[25:32]),
    )
    assert float(at_300[25:32]) == table["radius_kpc"]
    speeds = list(map(float, at_300[33:].split()))
    assert (
        len(speeds) == 12
        and [speeds[i : i + 3] for i in range(0, 12, 3)] == table["v_stat_syst_kms"]
    )
    assert table["radius_kpc"] == j["radius_kpc"] == 291.07
    assert Q(j["mass_storage_bounds"]["universal_fixed_inventory"]) == Q(792, 455)
    assert Q(j["mass_storage_bounds"]["measured_two_double_reference"]) == Q(1584, 1493)
    assert j["input_sha256"]["inputs.json"] == digest("flow_lens_inputs.json") and j[
        "input_sha256"
    ]["packing.json"] == digest("release_packing.json")
    for label, sigma in (
        ("two_systematic_double_baryons", 2),
        ("bonferroni_four_normal_95_double_baryons", 2.2414027276),
    ):
        for logm, (v, s, t), row in zip(
            (10.5, 10.8, 11.1, 11.5),
            table["v_stat_syst_kms"],
            j["cases"][label],
            strict=True,
        ):
            assert row["measured_velocity_stat_systematic_kms"] == [v, s, t]
            assert row["log10_catalogue_baryon_upper"] == logm
            m = 0.29107 * (v * v - 2 * v * (sigma * s + t)) / 4.300917270e-9
            ratio = m / (2 * 10**logm) * 999 / 1001
            close(ratio, row["minimum_total_mass_over_allowed_baryons"])
            for key, cap in j["mass_storage_bounds"].items():
                bounds = row["ceilings"][key]
                close(ratio / float(Q(cap)), bounds["required_inventory_multiplier"])
                reduced = bounds[
                    "required_multiplier_after_25_percent_optical_reduction"
                ]
                close(0.75 * ratio / float(Q(cap)), reduced)
                assert reduced > 1


if __name__ == "__main__":
    base = read("release_transport.json")
    raw, matched, summary, opt, sky = [
        read(f"flow_{n}.json")
        for n in ("records", "matched", "analysis", "optics", "lenses")
    ]
    assert summary["input_sha256"] == {
        k + ".json": digest(f"flow_{k}.json") for k in ("records", "matched")
    }
    native(raw, summary, base)
    selection(raw, matched, summary)
    optical(raw, matched, summary, opt)
    lenses(sky)
    print(
        json.dumps(
            dict(
                contact_excess=summary["panels"]["80/8"]["binding"][
                    "all_time_facing_excess"
                ],
                radial_work=summary["matched"]["15/8"]["components"]["E"],
                light=opt["cases"]["15/8/0"]["geometry"]["optical_change"],
                four_lens_multipliers=[
                    r["ceilings"]["universal_fixed_inventory"][
                        "required_inventory_multiplier"
                    ]
                    for r in sky["cases"]["two_systematic_double_baryons"]
                ],
            ),
            sort_keys=True,
        )
    )

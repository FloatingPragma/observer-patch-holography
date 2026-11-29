"""Replay native observation coverage, the spherical exterior and the SPARC bounds."""

from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import isclose, lcm, log, prod, sqrt
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
previous = runpy.run_path(str(HERE / "population.py"))
survey = previous["BASE"]
mass = previous["mass"]


def quantile(n, family):
    return sqrt(log(2 * family / 0.01) / (2 * n))


def phase(q, n):
    """Sum over actual read masks; each coherent interval ends at a measured rail."""
    contrast = Q(0)
    for flags in product((0, 1), repeat=n - 1):
        prob = q ** flags.count(0) * (1 - q) ** sum(flags)
        times = [0] + [i + 1 for i, f in enumerate(flags) if f] + [n]
        contrast += prob * prod(
            (1, 0, -1, 0)[(b - a) % 4] for a, b in zip(times, times[1:])
        )
    c = (1 - contrast) / 4
    return (c, Q(1, 2) - c, Q(1, 2) - c, c)


def counts(bank):
    return [sum(col) for col in zip(*bank["terminal_by_tick"], strict=True)]


def check_mass(raw, total, gains):
    assert max(abs(m - g * total) for m, g in zip(mass(raw), gains, strict=True)) < Q(
        1, 10**8
    )


def two_station(data):
    assert data["reference_word_counts"] == [12, 10, 3, 8]
    gains = [v / Q(data["ordinary_stock"]) for v in mass(data["ordinary_calibration"])]
    assert list(map(str, gains)) == data["ordinary_gains"]
    e = quantile(data["shots_per_bank"], 512)
    for text, panel in data["panels"].items():
        q = Q(text)
        by_time = [[v / Q(2 ** min(8, n)) for v in phase(q, n)] for n in range(1, 10)]
        words = list(map(sum, zip(*by_time, strict=True)))
        assert words == list(map(Q, panel["word_probability"])) and words[3] - Q(
            1, 4
        ) == Q(panel["connected"])
        for name in ("source", "reference_source", "exterior_source", "energy_source"):
            bank = panel[name]
            n = bank["shots"]
            observed = counts(bank)
            assert sum(observed) == n == data["shots_per_bank"]
            assert (
                max(abs(Q(a, n) - b) for a, b in zip(observed, words, strict=True)) <= e
            )
            assert (
                sum(map(sum, bank["retained_intermediate"])) == bank["physical_reads"]
            )
        bank = panel["source"]
        for observed, expected in zip(bank["terminal_by_tick"], by_time, strict=True):
            assert (
                max(abs(Q(a, n) - b) for a, b in zip(observed, expected, strict=True))
                <= e
            )
        times = list(map(sum, bank["terminal_by_tick"]))
        assert times[1] - times[3] > 2 * e * n and times[5] - times[7] > 2 * e * n
        _, h, t, both = counts(bank)
        t, h = Q(t + both, n), Q(h + both, n)
        hits = panel["reference_comparison"]
        u = Q(hits["matched"], hits["total"])
        inferred = (33 * u - 12 + 9 * t + 2 * h) / 7
        assert [t, h, u, inferred] == list(map(Q, panel["local_t_h_u_c"]))
        assert abs(inferred - words[3]) <= 44 * e / 7
        check_mass(panel["population_geometry"], Q(1, 2) + words[3], gains)
        assert abs(mass(panel["blind_geometry"])[0] - gains[0] / 2) < 1e-8
        assert mass(panel["blind_geometry"])[1] == mass(panel["population_geometry"])[1]
        ec = counts(panel["exterior_source"])
        check_mass(panel["independent_stock_geometry"], Q(ec[2] + 2 * ec[3], n), gains)
        for mounted, target in zip(
            panel["energy_counts"], [1 - 2 * words[3], 2 * words[3]], strict=True
        ):
            assert sum(mounted) == n
            assert (
                abs(Q(32 * mounted[1] + 33 * mounted[2], n) - Q(65, 2) * target)
                < 34 * e
            )
    dense = data["panels"]["0"]["source"]
    erase = data["passive_deletion"]
    assert (
        erase["terminal_by_tick"] == dense["terminal_by_tick"]
        and erase["physical_reads"] == dense["physical_reads"]
    )
    assert sum(map(sum, erase["retained_intermediate"])) == 0
    for bank in data["changed_exchange"]:
        assert (
            counts(bank)[0] == counts(bank)[3] == 0
            and sum(counts(bank)) == bank["shots"]
        )
    for bank in data["independent_source"]:
        assert max(
            abs(Q(i, bank["shots"]) - Q(1, 4)) for i in counts(bank)
        ) <= quantile(bank["shots"], 512)
    assert Q(data["sparse_minus_dense_mass_length"]["exact"]) == Q(51, 4096)
    return gains


def killed_walk(cell, adj, unit):
    """Propagate a dictionary of actual arrival counts, omitting killed destinations."""
    current = Counter({i: 1 for i in range(12)})
    den = 12
    out = []
    for n in range(1, 8):
        following = Counter()
        for i, weight in current.items():
            following[i] += weight * (unit // 2)
            edge = weight * (unit // (2 * len(adj[i])))
            for dest in adj[i]:
                following[dest] += edge
        if n % 2:
            for port in range(12 * cell, 12 * cell + 12):
                following.pop(port, None)
        current = following
        den *= unit
        if n % 2:
            out.append(Q(sum(current.values()), den))
    return out


def spatial(data, gains):
    adj = data["native_adjacency"]
    assert len(adj) == 960 and all(
        i in adj[k] for i, row in enumerate(adj) for k in row
    )
    unit = lcm(*(2 * len(ns) for ns in adj))
    assert unit == data["transition_denominator"]
    links = [set() for _ in range(80)]
    for i, row in enumerate(adj):
        links[i // 12].update(j // 12 for j in row if i // 12 != j // 12)
    dist = {0: 0}
    todo = deque([0])
    while todo:
        c = todo.popleft()
        for v in links[c] - dist.keys():
            dist[v] = dist[c] + 1
            todo.append(v)
    rows = data["cell_results"]
    assert len(dist) == len(rows) == 80
    cal = data["calibration_shots"]
    shots = data["endpoint_shots_per_cell"]
    predictions = []
    bary = []
    split = (64, -16, 4, -1)
    for i, row in enumerate(rows):
        assert row["cell"] == i and row["handoffs"] == dist[i]
        b = killed_walk(i, adj, unit)
        assert b == list(map(Q, row["avoidance"]))
        assert max(
            abs(Q(v, cal) - p) for v, p in zip(row["avoidance_counts"], b, strict=True)
        ) <= quantile(cal, 1024)
        g = sum(n * p for n, p in zip(split, b, strict=True)) / 1024
        assert g == Q(row["connected"]) and 3 * b[0] / 64 <= g <= b[0] / 16
        obs = row["endpoint_counts"]
        assert sum(obs) == shots
        assert max(
            abs(Q(v, shots) - (Q(1, 4) + s * g))
            for v, s in zip(obs, (1, -1, -1, 1), strict=True)
        ) <= quantile(shots, 1024)
        predictions.append(g)
        bary.append(Q(obs[2] + 2 * obs[3], shots))
    for k, ap in enumerate(data["apertures"]):
        ids = [i for i in dist if dist[i] <= k]
        d = sum(predictions[i] for i in ids) / 80
        assert Q(ap["connected"]) == d and len(ids) == ap["cells"]
        check_mass(ap["population_geometry"], Q(3 * len(ids), 320) + d, gains)
        check_mass(ap["held_geometry"], sum(bary[i] for i in ids) / 80, gains)
    near, far = data["near_far_cells"]
    assert near == 0 and far == min(
        i for i, v in dist.items() if v == max(dist.values())
    )
    diff = data["near_far_mass_length"]
    exact = (predictions[far] - predictions[near]) / 4
    assert Q(diff["exact"]) == exact
    precise = data["precision_cohorts"]
    assert [x["cell"] for x in precise] == [near, far]
    for row in precise:
        n = sum(row["counts"])
        assert n == shots * data["precision_batches"]
        check_mass(row["tickets"], Q(row["counts"][2] + 2 * row["counts"][3], n), gains)
    high = [
        float(a - b)
        for a, b in zip(
            mass(precise[1]["tickets"]), mass(precise[0]["tickets"]), strict=True
        )
    ]
    assert high == diff["precision_readings"]
    estimated = sum(
        sign
        * sum(a * z for a, z in zip(split, rows[i]["avoidance_counts"], strict=True))
        for sign, i in ((1, far), (-1, near))
    ) / (4096 * cal)
    err = 2 * 85 / 4096 * quantile(cal, 1024)
    assert all(
        isclose(a, b, abs_tol=1e-14)
        for a, b in zip(
            diff["from_ordinary_visits"],
            (estimated - err, estimated + err),
            strict=True,
        )
    )
    assert (
        diff["from_ordinary_visits"][0]
        <= float(exact)
        <= diff["from_ordinary_visits"][1]
    )
    assert all(
        abs(v - estimated) < err + 4 * float(max(gains)) * quantile(n, 1024) + 2e-8
        for v in high
    )
    lower = (
        3
        * (min(row["avoidance_counts"][0] for row in rows) / cal - quantile(cal, 1024))
        / 64
    )
    assert lower == data["all_sites_connected_lower_from_first_access"] and lower > 0
    return {"cells": len(rows), "near_far": high, "connected_lower_everywhere": lower}


def galaxy(data):
    cat, geo = survey["read_catalogue"]()
    assert all(
        sha256((DATA / name).read_bytes()).hexdigest() == digest
        for name, digest in data["table_sha256"].items()
    )
    totals = {}
    for label, hi in (("independent", Q(819, 512)), ("arbitrary_visits", Q(13, 8))):
        case = data["models"][label]
        lo = Q(3, 2)
        assert list(map(Q, case["multipliers"])) == [lo, hi] and set(
            case["galaxies"]
        ) == set(cat)
        nominal = Counter()
        excluded = Counter()
        for name, rings in cat.items():
            row = case["galaxies"][name]
            assert row["rings"] == [r.line for r in rings]
            for width in (2, 5):
                good = []
                for r in rings:
                    argument = survey["dot"](r.template, (Q(1), Q(1, 2), Q(7, 10)))
                    if (
                        lo * argument <= (r.speed + width * r.error) ** 2
                        and hi * argument >= max(0, r.speed - width * r.error) ** 2
                    ):
                        good.append(r.line)
                assert good == row["nominal"][str(width)]
                nominal[f"rings_{width}"] += len(good)
                nominal[f"galaxies_{width}"] += len(good) == len(rings)
            for extra in (0, 10):
                cons = survey["constraints"](
                    rings, "ordinary", 5, extra, geo[name], Q(1)
                )
                for r in rings:
                    for suffix, g in (("lower", hi), ("upper", lo)):
                        k = f"{r.line}/{suffix}"
                        vec, rhs = cons[k]
                        cons[k] = ([g * v for v in vec], rhs)
                excluded[str(extra)] += (
                    survey["validate"](cons, row["envelope"][str(extra)]) == "excluded"
                )
        assert case["counts"] == dict(
            galaxies=len(cat),
            rings=sum(map(len, cat.values())),
            nominal=dict(nominal),
            excluded=dict(excluded),
        )
        totals[label] = dict(excluded)
    totals["any_mass"] = verify_arbitrary_mass(data["free_mass"], cat, geo)
    return totals


def verify_arbitrary_mass(case, catalogue, geometry):
    # A free coincidence mass m >= 0 gives a normalized radial spread
    # (1+5m/8)/(1+m/2) <= (5/8)/(1/2).
    cap = Q(5, 8) / Q(1, 2)
    assert Q(case["radial_multiplier_cap"]) == cap and set(case["galaxies"]) == set(
        catalogue
    )
    excluded = Counter()
    for name, rings in catalogue.items():
        for allowance in (0, 10):
            rows = survey["constraints"](
                rings, "free_tracers", 5, allowance, geometry[name], Q(1)
            )
            for ring in rings:
                key = f"{ring.line}/lower"
                vector, bound = rows[key]
                rows[key] = ([cap * v for v in vector], bound)
            certificate = case["galaxies"][name][str(allowance)]
            excluded[str(allowance)] += (
                survey["validate"](rows, certificate) == "excluded"
            )
    assert dict(excluded) == case["excluded"]
    pair = case["NGC1003"]
    rings = {r.line: r for r in catalogue["NGC1003"]}
    a, b = rings[pair["inner_line"]], rings[pair["outer_line"]]
    assert (a.radius, b.radius) == (Q("14.49"), Q("26.08"))
    assert all(
        i > 0 or i == j == 0 for i, j in zip(a.template, b.template, strict=True)
    )
    slope = Q(pair["max_tracer_ratio"])
    assert all(o <= slope * i for i, o in zip(a.template, b.template, strict=True))
    assert any(
        i > 0 and o == slope * i for i, o in zip(a.template, b.template, strict=True)
    )
    for extra in (0, 10):
        lower = max(0, b.speed - 5 * b.error - extra) ** 2
        upper = (a.speed + 5 * a.error + extra) ** 2
        assert Q(pair["missing_outer_fraction"][str(extra)]) == max(
            0, (lower - cap * slope * upper) / lower
        )
    return dict(excluded)


if __name__ == "__main__":

    def read(name):
        return json.loads((DATA / f"coverage_{name}.json").read_bytes())

    gains = two_station(read("records"))
    print(
        json.dumps(
            dict(
                connected_mass_length="51/4096",
                traffic=spatial(read("spatial"), gains),
                excluded_galaxies=galaxy(read("galaxies")),
            ),
            sort_keys=True,
        )
    )

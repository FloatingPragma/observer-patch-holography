"""Offline audit of the released native digits, common geometry and astronomical bounds."""

from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from math import atan2, comb, log, prod, sqrt
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
survey = runpy.run_path(str(HERE / "replay.py"))
WORDS = ((0, 0), (0, 1), (1, 0), (1, 1))
D = Q(51, 1024)


def read(name):
    return json.loads((DATA / f"release_{name}.json").read_bytes())


def shot_width(n):
    return sqrt(log(2 * 8192 / 0.01) / (2 * n))


def close(a, b, eps=2e-8):
    assert abs(a - b) <= eps, (a, b, eps)


def radial_graph(panel):
    edges = panel["seams"]
    assert all(a < b for a, b in edges) and len({tuple(z) for z in edges}) == len(edges)
    degree = Counter(v for e in edges for v in e)
    assert set(degree) == set(range(panel["ports"])) and max(degree.values()) <= 6
    links = [set() for _ in range(panel["owners"])]
    for u, v in edges:
        i, j = u // 12, v // 12
        links[i].add(j)
        links[j].add(i)
    dist = {p[0] // 12: 0 for p in panel["digits"]}
    todo = deque(dist)
    while todo:
        here = todo.popleft()
        for other in links[here] - dist.keys():
            dist[other] = 1 + dist[here]
            todo.append(other)
    assert panel["distance"] == [dist[i] for i in range(len(dist))]
    cap = [Q(0)] * (max(dist.values()) + 1)
    k = panel["kappa"]
    for port, d in degree.items():
        cap[dist[port // 12]] += 4 * k * (6 - d)
    for a, b in edges:
        for p in (a, b):
            cap[dist[p // 12]] += Q(4 * k + 1, 2)
    return degree, set(map(tuple, edges)), cap


def energy(bank, caps, k, n):
    result = []
    for h, c in zip(bank, caps, strict=True):
        assert len(h) == 4 and sum(h) == n and min(h) >= 0
        result.append(float(c * (Q(4 * k, 4 * k + 1) * h[1] + h[2] + h[3]) / n))
    return result


def transport(j):
    assert (
        j["source_sha256"]
        == sha256((DATA / "coverage_records.json").read_bytes()).hexdigest()
    )
    ns, n = j["source_shots"], j["meter_shots"]
    assert (ns, n) == (2**38, 2**48)
    for arm, d in (("dense", 0), ("sparse", D)):
        for counts in j["source_banks"][arm].values():
            assert sum(counts) == ns
            for x, (t, h) in zip(counts, WORDS, strict=True):
                close(x / ns, 0.25 + (d if t == h else -d), shot_width(ns))
    result = {}
    for name, p in j["panels"].items():
        degree, edges, caps = radial_graph(p)
        if p["owners"] == 80:
            adj = json.loads((DATA / "coverage_spatial.json").read_bytes())[
                "native_adjacency"
            ]
            assert edges == {(a, b) for a, row in enumerate(adj) for b in row if a < b}
        assert comb(p["ports"], 2) == p["configurations"]
        energies = []
        for (t, h), positions in zip(WORDS, p["launches"], strict=True):
            a, b = positions
            ds = p["digits"]
            assert sorted((ds[0][1 - t], ds[1][1 - h])) == positions
            energies.append(
                48 * p["kappa"]
                + Q(degree[a] + degree[b], 2)
                - (8 * p["kappa"] + 1) * ((a, b) in edges)
            )
        assert list(map(Q, p["exact_word_energies"])) == energies
        if name == "20/8":
            assert 0 <= p["krylov_column_error"] < 8e-11
        for time, row in p["readings"].items():
            assert list(map(Q, row["caps"])) == caps
            measured = [energy(x, caps, p["kappa"], n) for x in row["ordinary"]]
            for E, exact, load, cal in zip(
                energies, row["word_energy"], row["word_load"], measured, strict=True
            ):
                close(sum(exact), E)
                close(sum(load), 2)
                for a, b, w in zip(exact, cal, caps, strict=True):
                    close(a, b, float(w) * shot_width(n) + 1e-9)
            diff = []
            for ws in zip(*row["word_energy"], strict=True):
                diff.append(float(D) * (ws[0] - ws[1] - ws[2] + ws[3]))
            for a, b in zip(diff, row["facing_population_change"], strict=True):
                close(a, b)
            close(sum(diff), -D * (8 * p["kappa"] + 1))
            for mount, perm in (("facing", (0, 1, 2, 3)), ("reversed", (1, 0, 3, 2))):
                for arm in ("dense", "sparse"):
                    raw = row["arms"][mount][arm]
                    readout = energy(raw["energy_counts"], caps, p["kappa"], n)
                    for z, cap in enumerate(caps):
                        src = j["source_banks"][arm]
                        predicted = sum(
                            src["calibration"][m] * measured[i][z] / ns
                            for i, m in enumerate(perm)
                        )
                        words = [v[z] for v in row["word_energy"]]
                        er = (
                            2 * float(cap) * shot_width(n)
                            + 4 * shot_width(ns) * (max(words) - min(words))
                            + 1e-8
                        )
                        close(predicted, raw["forecast"][z])
                        close(er, raw["forecast_halfwidth"][z])
                        close(readout[z], raw["energy"][z])
                        close(readout[z], predicted, er)
                        pop = sum(
                            src["held"][m] * row["word_load"][i][z] / (2 * ns)
                            for i, m in enumerate(perm)
                        )
                        close(raw["load_counts"][z] / n, pop, shot_width(n))
                    assert sum(raw["load_counts"]) == n
        held = p["readings"]["12"]
        for mount in ("facing", "reversed"):
            arms = held["arms"][mount]
            delta = sum(arms["sparse"]["energy"][1:]) - sum(arms["dense"]["energy"][1:])
            result[f"{name}/{mount}"] = delta
            raw = p["outside"][mount]
            close(delta, raw["held"])
            pred = sum(arms["sparse"]["forecast"][1:]) - sum(
                arms["dense"]["forecast"][1:]
            )
            close(pred, raw["ordinary_forecast"])
            pop = sum(held["facing_population_change"][1:]) * (
                1 if mount == "facing" else -1
            )
            close(pop, raw["population"])
            ens = [sum(a[1:]) for a in held["word_energy"]]
            band = 2 * shot_width(n) * float(sum(caps[1:])) + 4 * shot_width(ns) * (
                max(ens) - min(ens)
            )
            close(band, raw["simultaneous_population_halfwidth"])
            close(delta, pop, band)
        if name == "80/8":
            frozen = p["frozen"]
            assert frozen and frozen["caps"] == list(map(float, caps))
            for sharp, base in zip(
                frozen["word_energy"], p["readings"]["0"]["word_energy"], strict=True
            ):
                for a, b in zip(sharp, base, strict=True):
                    close(a, b)
            for a in frozen["arms"].values():
                for sample in a.values():
                    observed = energy(sample["energy_counts"], caps, p["kappa"], n)
                    for x, y in zip(observed, sample["energy"], strict=True):
                        close(x, y)
                    assert sum(observed[1:]) < 1e-8

    assert result["80/8/facing"] < -3 and result["80/8/reversed"] > 3
    assert abs(result["80/0/reversed"]) < 0.01
    return result


def packing(j, board):
    degrees, edges, _ = radial_graph(board)
    raw = j["digits"]
    assert len(raw) == 38
    for mount, case in j["cases"].items():
        labels = {}
        for word, pair in enumerate(raw):
            for bit, digit in enumerate(pair):
                for index, port in enumerate(digit[:2]):
                    assert port not in labels
                    labels[port] = (
                        word,
                        bit,
                        1 ^ index ^ (mount == "reversed" and bit == 1),
                    )
        for arm, d in [("dense", 0), ("sparse", D)]:
            # Enumerate both printed words at each physical contact; multiple
            # independent enrolments can touch one contact.
            freq = [Q(1, 4) + (d if a == b else -d) for a, b in WORDS]
            expected = 32 * sum(6 - degrees[x] for x in labels) * Q(1, 2)
            for edge in edges:
                selected = [labels.get(x) for x in edge]
                if selected == [None, None]:
                    continue
                if None in selected or selected[0][0] != selected[1][0]:
                    unlike = Q(1, 2)
                else:
                    (_, u, x), (_, v, y) = selected
                    unlike = sum(
                        p * ((w[u] == x) != (w[v] == y))
                        for p, w in zip(freq, WORDS, strict=True)
                    )
                expected += Q(65, 2) * unlike
            assert expected == Q(case["exact_energy"][arm == "sparse"])
            a = case["arms"][arm]
            rebuilt = (32 * (a["onsite"] + a["unlike"]) + a["odd"]) / j["shots"]
            close(rebuilt, a["energy"])
            close(rebuilt, expected, a["simultaneous_mean_halfwidth"])
            assert sum(a["word_counts"]) == j["shots"] * len(raw)
        e0, e1 = map(Q, case["exact_energy"])
        assert abs(e1 - e0) == len(raw) * 65 * D and abs(e1 - e0) <= 4 * D * e0 / 3
    for name, assembly in (("one", raw[:1]), ("array", raw)):
        digit = {
            p: (j, b)
            for j, pair in enumerate(assembly)
            for b, rails in enumerate(pair)
            for p in rails[:2]
        }
        n = 2 * len(assembly)
        k = j["spectral_capacity"][name]
        degree_sum = sum(degrees[p] for p in digit)
        cross = sum(
            a in digit and b in digit and digit[a] != digit[b] for a, b in edges
        )
        dense = Q(192 * n) + Q(degree_sum - 65 * cross, 4)
        assert (
            k["doubles"] == n
            and k["installed_degree"] == degree_sum
            and k["cross_edges"] == cross
        )
        assert Q(k["dense_energy"]) == dense and Q(k["energy_upper"]) == 198 * n
        assert Q(k["maximum_ratio"]) == 198 * n / dense <= Q(792, 455) < Q(1139, 500)
    return len(raw)


def infer(raw, tick):
    a, b = map(Q, (raw["inner_radius"], raw["outer_radius"]))
    e, r = raw["emission_ticks"], raw["reception_ticks"]
    y = Q(r[1] - r[0], e[1] - e[0]) ** 2
    clock = (y - 1) * a * b / (2 * (y * b - a))
    bounds = []
    for i, rad in enumerate(raw["release_radius_ticks"]):
        dt = Q(1, 4 * 2**i)
        est = []
        for sign in (-1, 1):
            x = float(max(0, a - tick * (rad + sign)) / a)
            theta = atan2(sqrt(x), sqrt(1 - x)) + sqrt(x * (1 - x))
            est.append(float(a**3 / (2 * dt**2)) * theta**2)
        bounds.append(sorted(est))
    lo = max(v[0] for v in bounds)
    hi = min(v[1] for v in bounds)
    assert lo <= hi
    return float(clock), (lo + hi) / 2


def geometry(j, board):
    assert (
        j["input_sha256"]
        == sha256((DATA / "release_transport.json").read_bytes()).hexdigest()
    )
    unit = Q(j["native_energy_per_ordinary_unit"])
    assert unit == 195
    tick = Q(j["tick"])
    for g in infer(j["ordinary_calibration"], tick):
        close(g, 0.25, 3e-7)
    diff = {}
    for mount, arms in j["arms"].items():
        for arm, rows in arms.items():
            energies = board["readings"]["12"]["arms"][mount][arm]["energy"]
            assert len(rows) == len(energies) == 11
            for i, r in enumerate(rows):
                assert r["raw"]["inner_radius"] == 8 + 10 * i
                mu = sum(energies[: i + 1]) / (4 * float(unit))
                close(mu, r["source"])
                for obs, arch in zip(infer(r["raw"], tick), r["readings"], strict=True):
                    close(obs, arch)
                    close(mu, obs, 3e-7)
        diff[mount] = [
            s - d
            for s, d in zip(
                arms["sparse"][-1]["readings"],
                arms["dense"][-1]["readings"],
                strict=True,
            )
        ]
    for i, c in enumerate(j["ordinary_optics_control"]):
        a, b = infer(c["raw"], tick)
        close(a, j["arms"]["reversed"]["dense"][i]["source"], 3e-7)
        close(b, j["arms"]["reversed"]["sparse"][i]["source"], 3e-7)
    return diff


def screen_mass(x, time, counts, tick, span, cap):
    assert len(counts) == 5 and all(type(z) is int and z >= 0 for z in counts)
    if x == 0:
        assert counts == [0] * 5
        return [0.0, 0.0]
    collapse = 2 * x**1.5 / (3 * sqrt(2 * cap))
    factor = abs(prod(Q(2, 3) - i for i in range(6)))
    sixth = (
        x
        * float(factor)
        / collapse**6
        * (1 - float(time + span) / collapse) ** (-16 / 3)
    )
    err = float(span**4 / 864) * sixth + float(32 * tick / (3 * span**2))
    accel = float(
        tick
        * (16 * (counts[1] + counts[3]) - counts[0] - 30 * counts[2] - counts[4])
        / (3 * span**2)
    )
    rad = float(tick * counts[2])
    ends = [
        -((rad + s * float(tick)) ** 2) * (accel + v * err)
        for s in (-1, 1)
        for v in (-1, 1)
    ]
    return [max(0, min(ends) - 2e-13), max(0, max(ends) + 2e-13)]


def interior(j, orbit, board):
    for name in ("geometry", "transport"):
        assert (
            j["input_sha256"][name + ".json"]
            == sha256((DATA / f"release_{name}.json").read_bytes()).hexdigest()
        )
    tick, span, cap = map(Q, (j["tick"], j["half_span"], j["mass_cap"]))
    assert (tick, span, cap) == (Q(1, 2**66), Q(1, 16), Q(3, 5))
    edges = [0, 4] + [x for i in range(1, 11) for x in (10 * i + 3, 10 * i + 5)]
    native = board["readings"]["12"]
    radii = {}
    resolved = {}
    for mount in ("facing", "reversed"):
        for arm in ("dense", "sparse"):
            counts = native["arms"][mount][arm]["energy_counts"]
            masses = [
                Q(c) * (Q(32, 33) * v[1] + v[2] + v[3]) / (780 * sum(v))
                for c, v in zip(native["caps"], counts, strict=True)
            ]
            assert 0 <= sum(masses) < cap
            recovered = []
            for meas, time in zip(j["arms"][mount][arm], (Q(0), Q(1, 2)), strict=True):
                assert (
                    Q(meas["time"]) == time
                    and sorted(map(int, meas["screens"])) == edges
                )
                obs = meas["screens"]
                limits = {}
                for x in edges:
                    item = obs[str(x)]
                    limits[x] = screen_mass(
                        x, time, item["radius_ticks"], tick, span, cap
                    )
                    for got, arch in zip(limits[x], item["mass_interval"], strict=True):
                        close(got, arch, 2e-15)
                assert (len(meas["layers"]), len(meas["vacuum"])) == (11, 10)
                for i, (a, b) in enumerate(zip(edges, edges[1:])):
                    row = meas["vacuum" if i % 2 else "layers"][i // 2]
                    measured = masses[i // 2] if i % 2 == 0 else Q(0)
                    assert (
                        row["radii"] == [a, b]
                        and Q(row["calorimeter_mass"]) == measured
                    )
                    interval = [
                        limits[b][0] - limits[a][1],
                        limits[b][1] - limits[a][0],
                    ]
                    assert interval[0] <= measured <= interval[1]
                    aa, bb = [tick * obs[str(x)]["radius_ticks"][2] for x in (a, b)]
                    for v, r, ricci in zip(
                        interval,
                        row["measured_mass_interval"],
                        row["geometric_ricci_average_interval"],
                        strict=True,
                    ):
                        close(v, r, 2e-15)
                        close(v * float(3 / (bb**3 - aa**3)), ricci, 2e-15)
                recovered.append(
                    sum(row["measured_mass_interval"][0] > 0 for row in meas["layers"])
                )
                if mount == "reversed":
                    radii[(arm, time)] = tick * obs["15"]["radius_ticks"][2]
            resolved[f"{mount}/{arm}"] = recovered
        area = []
        for s, d in zip(
            orbit["arms"][mount]["sparse"], orbit["arms"][mount]["dense"], strict=True
        ):
            rs, rd = [
                Q(orbit["tick"]) * v["raw"]["release_radius_ticks"][0] for v in (s, d)
            ]
            area.append(float(rs**2 - rd**2))
        assert j["release_area_change_over_4pi"][mount] == area

    widths = [
        (cap_i * shot_width(2**48) + 2 * (max(w) - min(w)) * shot_width(2**38) + 1e-8)
        / 780
        for cap_i, w in zip(
            native["caps"], zip(*native["word_energy"], strict=True), strict=True
        )
    ]
    err = j["population_uncertainty"]
    for a, b in zip(widths, err["mass_length_halfwidths"], strict=True):
        close(a, b, 1e-15)
    half = sum(widths[:2])
    mass = [
        sum(native["arms"]["reversed"][k]["energy"][:2]) / 780
        for k in ("sparse", "dense")
    ]
    vol_bounds = []
    for s in (1, -1):
        u, v = mass[0] + s * half, mass[1] - s * half
        vol_bounds.append(
            100
            * (
                ((15**1.5 - 0.75 * sqrt(2 * u)) / (15**1.5 - 0.75 * sqrt(2 * v))) ** 2
                - 1
            )
        )
    for a, b in zip(vol_bounds, err["reversed_volume_change_percent"], strict=True):
        close(a, b, 8e-13)
    assert radii["sparse", Q(0)] == radii["dense", Q(0)]
    pct = 100 * float((radii["sparse", Q(1, 2)] / radii["dense", Q(1, 2)]) ** 3 - 1)
    assert vol_bounds[0] <= pct <= vol_bounds[1] < 0
    controls = []
    for s, d in zip(
        j["arms"]["reversed"]["sparse"], j["arms"]["reversed"]["dense"], strict=True
    ):
        controls.append(
            [
                a["radii"]
                for a, b in zip(s["layers"], d["layers"], strict=True)
                if not b["measured_mass_interval"][0]
                <= Q(a["calorimeter_mass"])
                <= b["measured_mass_interval"][1]
            ]
        )
    assert controls == j["dense_geometry_rejected_layers"] and list(
        map(len, controls)
    ) == [8, 8]
    return dict(
        positive_layers=resolved,
        volume_change_percent=pct,
        population_interval_percent=vol_bounds,
    )


def astronomy(j):
    cat, geometry = survey["read_catalogue"]()
    for k, h in j["inputs"].items():
        assert sha256((DATA / k).read_bytes()).hexdigest() == h
    out = {}
    for baseline in (Q(1), Q(3, 2)):
        for mode, gain in (("arbitrary", Q(1, 4)), ("independent", 4 * D)):
            key = f"{baseline}/{mode}"
            case = j["cases"][key]
            lo, hi = baseline * (1 - gain), baseline * (1 + gain)
            assert list(map(Q, case["multipliers"])) == [lo, hi] and set(
                case["galaxies"]
            ) == set(cat)
            excluded = Counter()
            nominal = Counter()
            for name, rings in cat.items():
                stored = case["galaxies"][name]
                assert stored["rings"] == [r.line for r in rings]
                for sigma in (2, 5):
                    good = []
                    for r in rings:
                        val = survey["dot"](r.template, (Q(1), Q(1, 2), Q(7, 10)))
                        if (
                            lo * val <= (r.speed + sigma * r.error) ** 2
                            and hi * val >= max(0, r.speed - sigma * r.error) ** 2
                        ):
                            good.append(r.line)
                    assert stored["nominal"][str(sigma)] == good
                    nominal[f"rings_{sigma}"] += len(good)
                    nominal[f"galaxies_{sigma}"] += len(good) == len(rings)
                for extra in (0, 10):
                    rows = survey["constraints"](
                        rings, "ordinary", 5, extra, geometry[name], Q(1)
                    )
                    for r in rings:
                        for s, f in (("upper", lo), ("lower", hi)):
                            k = f"{r.line}/{s}"
                            vec, rhs = rows[k]
                            rows[k] = ([f * v for v in vec], rhs)
                    excluded[str(extra)] += (
                        survey["validate"](rows, stored["envelope"][str(extra)])
                        == "excluded"
                    )
            assert (
                dict(excluded) == case["counts"]["excluded"]
                and dict(nominal) == case["counts"]["nominal"]
            )
            assert case["counts"]["galaxies"] == len(cat) and case["counts"][
                "rings"
            ] == sum(map(len, cat.values()))
            out[key] = dict(excluded)
    floor = Q(j["flat_total_floor"])
    assert floor == Q(1139, 500)
    for label, cap in (("arbitrary", Q(5, 4)), ("independent", Q(307, 256))):
        c = j["counts"][label]
        k = c["joint_order_needed"]
        assert (
            Q(c["single_ratio"]) == cap
            and Q(c["minimum_baseline_per_baryon"]) == floor / cap
        )
        assert (
            Q(c["prior_order_ceiling"])
            == cap ** (k - 1)
            < floor
            <= cap**k
            == Q(c["first_ceiling_above_floor"])
        )
    return out


if __name__ == "__main__":
    native = read("transport")
    board = native["panels"]["80/8"]
    orbit = read("geometry")
    print(
        json.dumps(
            dict(
                outside_writer_energy=transport(native),
                simultaneous_pairs=packing(read("packing"), board),
                common_outer_mass_length=geometry(orbit, board),
                material_interior=interior(read("focusing"), orbit, board),
                galaxy_exclusions=astronomy(read("astronomy")),
            ),
            sort_keys=True,
        )
    )

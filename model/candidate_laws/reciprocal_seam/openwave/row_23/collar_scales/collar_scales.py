"""Row 23: the colour coupling that owners read on collars of three sizes of the complete Level 2 sphere.

The pre-registration is prereg.json beside this file; its SHA-256 is held below. The reader, the collars, the
threshold, the forecasts and the controls are those of that file. The sphere, the registered electric code and the
rebuilt shot cohorts come through experiments/held_reference_class/sphere_arms.py without modification.

Run from the RER root:
    python -B -m model.candidate_laws.reciprocal_seam.openwave.row_23.collar_scales.collar_scales --verify
    python -B -m model.candidate_laws.reciprocal_seam.openwave.row_23.collar_scales.collar_scales --verify \
        --archive "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"

--verify recomputes every reading, compares it with collar-scales.json and writes nothing. --archive also checks the
run manifest of the release on the mounted archive.
"""

import argparse
import hashlib
import json
import math
import struct
from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import numpy as np

from ...experiments.held_reference_class import sphere_arms as arms
from ...receipts import matches

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
OUT = HERE / "collar-scales.json"
PREREG = HERE / "prereg.json"
PREREG_SHA256 = "07de3548ebf94b4da90b74b86a1fcdc96b331d7dca7c3c69a06f614d3dce528f"
RELEASE = "20261203-electric-seams-v1"
SEED = arms.SEED
RUN_FILE = LAW / "runs/level2-seed2026120113.npz"
DIGESTS = {
    "run_manifest_sha256": "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    "run_file_sha256": "81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb",
    "rows_u8_sha256": "a3f989aa83af6d3b13746c03f96d9c7421e86f4aa4d6a9a3a2c713e5d7967976",
    "electric_i8_sha256": "9280cfcdaaa5ab654f365e88a8881784b8e8275cfcd64974fa893d3a3b7e419c",
}
SHOTS = 64
THRESHOLD = 3.5
SIZES = {"A": 2, "B": 7, "C": 19}
SEPARATIONS = tuple(range(1, 9))
COLOUR = (1, 2, 3)
PLANT_DOMAIN = b"row23-collar-scales-plant"
PLANT_UNLIKE = F(5, 6)
FREE_UNLIKE = F(2, 3)
T_PLANT = 0.5 * math.log(10 / 7)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def rounded(x):
    return round(float(x), 9)


def load(archive=None):
    """The Level 2 run file of RER, bound to the digests of the release's run manifest."""
    require(sha(RUN_FILE.read_bytes()) == DIGESTS["run_file_sha256"], "run file differs from the release")
    with np.load(RUN_FILE, allow_pickle=False) as z:
        arr = {k: z[k] for k in z.files}
    require(sha(np.ascontiguousarray(arr["primary_rows"]).tobytes()) == DIGESTS["rows_u8_sha256"], "rows differ")
    require(sha(np.ascontiguousarray(arr["electric"]).tobytes()) == DIGESTS["electric_i8_sha256"], "cohort differs")
    runs = json.loads((LAW / "runs/manifest.json").read_text())["runs"]
    run = next(r for r in runs if r["level"] == 2 and r["seed"] == SEED)
    require(run["primary_rows_sha256"] == DIGESTS["rows_u8_sha256"], "RER run manifest differs")
    if archive is not None:
        manifest = (Path(archive) / "level2" / "manifest.json").read_bytes()
        require(sha(manifest) == DIGESTS["run_manifest_sha256"], "archive run manifest differs")
        files = json.loads(manifest)["files"]
        require(files[f"level2/{RUN_FILE.name}"]["sha256"] == DIGESTS["run_file_sha256"], "archive run file differs")
        require(files["level2/material/rows.u8"]["sha256"] == DIGESTS["rows_u8_sha256"], "archive rows differ")
        require(files["level2/material/electric.i8"]["sha256"] == DIGESTS["electric_i8_sha256"],
                "archive cohort differs")
    return arr


def enrolled_distances(sphere):
    out = []
    for v in range(sphere.n):
        d, queue = {v: 0}, deque([v])
        while queue:
            x = queue.popleft()
            for y in sphere.adj[x]:
                if y not in d:
                    d[y] = d[x] + 1
                    queue.append(y)
        out.append(d)
    return out


def collars(sphere, dist):
    """Collar families of the pre-registration, from enrollment alone. Each collar is (centre, owners)."""
    fam = {"A": [(min(a, b), tuple(sorted((a, b)))) for a, b in sphere.edges]}
    for name in ("B", "C"):
        size = SIZES[name]
        fam[name] = [(v, tuple(sorted(sorted(dist[v], key=lambda p: (dist[v][p], p))[:size])))
                     for v in range(sphere.n) if len(dist[v]) >= size]
    return fam


def pair_weights(family):
    w = Counter()
    for _, owners in family:
        for pair in combinations(owners, 2):
            w[pair] += 1
    return dict(w)


def separation_pairs(dist, d):
    return {(i, j): 1 for i in range(len(dist)) for j, x in dist[i].items() if j > i and x == d}


def settled_colours(sphere, shot, el):
    """Owner -> colour level (1, 2, 3) of its settled stock on one shot. Sphere.labels asserts the charges."""
    _, settled = sphere.labels(shot, el)
    return {v: x for v, x in enumerate(settled) if x in COLOUR}


def plant_draw(shot, a, b):
    trial = 0
    while True:
        byte = sha(PLANT_DOMAIN + b"\0" + struct.pack("<5Q", SEED, shot, a, b, trial))
        byte = int(byte[:2], 16)
        if byte < 252:
            return byte % 12
        trial += 1


def plant(sphere, shot, colour):
    """Control K2: matched contact pairs are unlike with probability 5/6; every other pair stays independent."""
    used, matched, new = set(), [], dict(colour)
    for a, _, b, _, _ in sphere.seams:
        if a in colour and b in colour and a not in used and b not in used:
            used.update((a, b))
            matched.append((a, b))
            r, base = plant_draw(shot, a, b), colour[a]
            new[b] = base if r < 2 else base % 3 + 1 if r < 7 else (base + 1) % 3 + 1
    return new, matched


def count(weights, colour, matched=()):
    """(pairs, unlike pairs, matched pairs) of colour stocks, each weighted by the number of collars holding it."""
    n = u = 0
    for (i, j), w in weights.items():
        if i in colour and j in colour:
            n += w
            u += w * (colour[i] != colour[j])
    m = sum(weights.get(pair, 0) for pair in matched)
    return n, u, m


def t_of(n, u):
    """Two-stock edge-sector reading: t = (1/2) ln(2 p_a / (1 - p_a)) with p_a = u / 2."""
    x = u / n
    return 0.5 * math.log(2 * x / (2 - x))


def t_expected(n, m):
    x = float((PLANT_UNLIKE * m + FREE_UNLIKE * (n - m)) / n)
    return 0.5 * math.log(2 * x / (2 - x))


def jackknife(fn, table, keys):
    """Delete-one-shot jackknife of fn(totals) with totals[key] = summed (pairs, unlike, matched)."""
    total = {k: tuple(map(sum, zip(*table[k]))) for k in keys}
    estimate = fn(total)
    loo = [fn({k: tuple(x - y for x, y in zip(total[k], table[k][s])) for k in keys}) for s in range(SHOTS)]
    mean = sum(loo) / SHOTS
    se = math.sqrt((SHOTS - 1) / SHOTS * sum((x - mean) ** 2 for x in loo))
    return estimate, se


def stat(value, se):
    return {"value": rounded(value), "standard_error": rounded(se), "ratio": rounded(value / se),
            "resolved": bool(abs(value / se) > THRESHOLD)}


def g2_fn(key, area):
    return lambda tot: 2 * t_of(tot[key][0], tot[key][1]) / area


def family_reading(table, key, area, collar_count):
    n, u, _ = map(sum, zip(*table[key]))
    t = jackknife(lambda tot: t_of(tot[key][0], tot[key][1]), table, [key])
    g2 = jackknife(g2_fn(key, area), table, [key])
    return {"owners_per_collar": area, "collars": collar_count, "pairs": n, "unlike_pairs": u,
            "unlike_fraction": str(F(u, n)), "antisymmetric_weight": rounded(u / n / 2),
            "t": stat(*t), "g2": stat(*g2)}


def separation_reading(table, prefix):
    out = {}
    for d in SEPARATIONS:
        key = (prefix, "sep", d)
        n, u, _ = map(sum, zip(*table[key]))
        t = jackknife(lambda tot: t_of(tot[key][0], tot[key][1]), table, [key])
        out[str(d)] = {"pairs": n, "unlike_pairs": u, "unlike_fraction": str(F(u, n)), "t": stat(*t)}
    return out


def forecasts(table, readings):
    """Both forecasts for scale C, from the readings of A and B alone."""
    ga, gb = readings["A"]["g2"], readings["B"]["g2"]
    wa, wb = 1 / ga["standard_error"] ** 2, 1 / gb["standard_error"] ** 2
    const = (wa * ga["value"] + wb * gb["value"]) / (wa + wb)
    diff = jackknife(lambda tot: g2_fn(("native", "A"), 2)(tot) - g2_fn(("native", "B"), 7)(tot), table,
                     [("native", "A"), ("native", "B")])
    defined = bool(ga["resolved"] and gb["resolved"] and ga["value"] * gb["value"] > 0
                   and abs(diff[0] / diff[1]) > THRESHOLD)
    run = None
    if defined:
        inverse = 1 / gb["value"] + (1 / gb["value"] - 1 / ga["value"]) * math.log(19 / 7) / math.log(7 / 2)
        run = rounded(1 / inverse)
    return {"structural": 0, "F_const": rounded(const), "F_const_weights": [rounded(wa / (wa + wb)),
                                                                             rounded(wb / (wa + wb))],
            "F_run_defined": defined, "F_run": run, "read_from": ["A", "B"]}


def read_held_out(forecast, table, counter):
    """Scale C is counted here, after the forecasts exist."""
    require({"structural", "F_const", "F_run_defined"} <= set(forecast), "forecasts must be written first")
    counter("C")
    reading = family_reading(table, ("native", "C"), SIZES["C"], counter.collar_count["C"])
    wa, wb = forecast["F_const_weights"]
    keys = [("native", x) for x in "ABC"]
    g = {x: g2_fn(("native", x), SIZES[x]) for x in "ABC"}
    reading["g2_minus_F_const"] = stat(*jackknife(lambda tot: g["C"](tot) - wa * g["A"](tot) - wb * g["B"](tot),
                                                 table, keys))
    reading["g2_minus_F_run"] = None
    if forecast["F_run_defined"]:
        def against_run(tot):
            a, b = g["A"](tot), g["B"](tot)
            return g["C"](tot) - 1 / (1 / b + (1 / b - 1 / a) * math.log(19 / 7) / math.log(7 / 2))
        reading["g2_minus_F_run"] = stat(*jackknife(against_run, table, keys))
    return reading


def gauss_control(sphere, el0, fam):
    """K1 and K1w on shot 0, opening arm U, with the registered electric code."""
    arm = arms.Arm(sphere, 0, el0, "U", "smallest")
    out = {}
    for name, family in fam.items():
        cut = enclosed = equal = weak_differs = 0
        for _, owners in family:
            c, q = arm.region_cut(owners), sum(arm.gauss(v) for v in owners)
            cut, enclosed, equal = cut + abs(c), enclosed + abs(q), equal + (c == q)
            weak_differs += sum(v for _, _, v in arm.field.boundary(owners)[:-1]) != q
        out[name] = {"collars": len(family), "cuts_equal_to_enclosed_charge": equal,
                     "sum_of_absolute_cuts_thirds": cut, "sum_of_absolute_enclosed_charges_thirds": enclosed,
                     "electric_coupling": str(F(cut, enclosed)),
                     "weakened_reader_collars_that_differ": int(weak_differs)}
    return out


def potential_control(sphere, dist, fam):
    """K1b: potential steps across each collar boundary in the minimum-norm field of a unit probe (supplied)."""
    members = sphere.giant
    pos = {v: i for i, v in enumerate(members)}
    inside = [(a, b) for a, b in sphere.edges if a in pos]
    lap = np.zeros((len(members), len(members)))
    for a, b in inside:
        i, j = pos[a], pos[b]
        lap[i, i] += 1
        lap[j, j] += 1
        lap[i, j] -= 1
        lap[j, i] -= 1
    green = np.linalg.pinv(lap)
    out = {}
    for name, family in fam.items():
        worst, seams, steps, used = 0.0, F(0), F(0), 0
        for centre, owners in family:
            if centre not in pos:
                continue
            far = max(dist[centre], key=lambda p: (dist[centre][p], -p))
            region = set(owners)
            require(far not in region, "the compensating unit lies inside a collar")
            phi = green[:, pos[centre]] - green[:, pos[far]]
            total, crossing = 0.0, 0
            for a, b in inside:
                if (a in region) != (b in region):
                    u, w = (a, b) if a in region else (b, a)
                    total += phi[pos[u]] - phi[pos[w]]
                    crossing += 1
            worst, seams, steps, used = max(worst, abs(total - 1)), seams + crossing, steps + F(1, crossing), used + 1
        out[name] = {"collars_on_the_317_owner_component": used, "boundary_sum_is_one_within_1e-9": bool(worst < 1e-9),
                     "mean_boundary_seams": str(seams / used), "mean_boundary_seams_decimal": rounded(seams / used),
                     "mean_potential_step_per_seam_per_unit_charge": str(steps / used),
                     "mean_potential_step_per_seam_decimal": rounded(steps / used)}
    return out


class Counter3:
    """Counts one family on all shots, for the native labels and the plant, into the shared table."""

    def __init__(self, table, weights, labels, planted, collar_count):
        self.table, self.weights, self.labels, self.planted, self.collar_count = (table, weights, labels, planted,
                                                                                    collar_count)

    def __call__(self, name):
        w = self.weights[name]
        self.table["native", name] = [count(w, self.labels[s]) for s in range(SHOTS)]
        self.table["plant", name] = [count(w, *self.planted[s]) for s in range(SHOTS)]


def context(archive=None):
    arr = load(archive)
    sphere = arms.Sphere(arr)
    el0 = arr["electric"].astype(np.int64)
    require(np.array_equal(sphere.cohort(0), el0), "rebuilt shot 0 differs from the archived cohort")
    dist = enrolled_distances(sphere)
    fam = collars(sphere, dist)
    labels = [settled_colours(sphere, s, el0 if s == 0 else sphere.cohort(s)) for s in range(SHOTS)]
    return sphere, el0, dist, fam, labels


def criteria(native, held):
    a, b, c = native["A"], native["B"], held
    d = native["differences"]
    r = {
        "R1": bool(a["t"]["resolved"] and b["t"]["resolved"]),
        "R2": bool(d["A-B"]["resolved"]),
        "R3": bool(held["g2_minus_F_run"] is not None and not held["g2_minus_F_run"]["resolved"]
                   and held["g2_minus_F_const"]["resolved"]),
        "R4": bool(any(native["separation"][str(k)]["t"]["resolved"] for k in SEPARATIONS[1:])),
    }
    r["N"] = bool(not any(x["t"]["resolved"] for x in (a, b, c)) and not any(x["resolved"] for x in d.values()))
    return r


def report(archive=None):
    require(sha(PREREG.read_bytes()) == PREREG_SHA256, "the pre-registration changed")
    sphere, el0, dist, fam, labels = context(archive)
    planted = [plant(sphere, s, labels[s]) for s in range(SHOTS)]
    weights = {name: pair_weights(family) for name, family in fam.items()}
    table = {}
    counter = Counter3(table, weights, labels, planted, {name: len(family) for name, family in fam.items()})
    counter("A")
    counter("B")
    native = {x: family_reading(table, ("native", x), SIZES[x], len(fam[x])) for x in "AB"}
    forecast = forecasts(table, native)
    held = read_held_out(forecast, table, counter)

    keys = [("native", x) for x in "ABC"]
    g = {x: g2_fn(("native", x), SIZES[x]) for x in "ABC"}
    native["differences"] = {f"{x}-{y}": stat(*jackknife(lambda tot, x=x, y=y: g[x](tot) - g[y](tot), table, keys))
                             for x, y in (("A", "B"), ("A", "C"), ("B", "C"))}
    for d in SEPARATIONS:
        w = separation_pairs(dist, d)
        table["native", "sep", d] = [count(w, labels[s]) for s in range(SHOTS)]
        table["plant", "sep", d] = [count(w, *planted[s]) for s in range(SHOTS)]
    native["separation"] = separation_reading(table, "native")
    shot0 = {}
    for x in "ABC":
        n, u, _ = table["native", x][0]
        shot0[x] = {"pairs": n, "unlike_pairs": u, "unlike_fraction": str(F(u, n)), "t": rounded(t_of(n, u))}
    native["shot_0_alone"] = shot0
    verdict = criteria(native, held)

    # K2: the planted contact coupling
    plant_keys = [("plant", x) for x in "ABC"]
    table["plant", "matched"] = [(len(m), sum(new[a] != new[b] for a, b in m), len(m)) for new, m in planted]
    k2 = {"planted_unlike_probability_on_matched_pairs": str(PLANT_UNLIKE), "planted_t": rounded(T_PLANT)}
    key = ("plant", "matched")
    n, u, _ = map(sum, zip(*table[key]))
    k2["matched_pairs_alone"] = {
        "pairs": n, "unlike_pairs": u, "unlike_fraction": str(F(u, n)),
        "t": stat(*jackknife(lambda tot: t_of(tot[key][0], tot[key][1]), table, [key])),
        "t_minus_planted": stat(*jackknife(lambda tot: t_of(tot[key][0], tot[key][1]) - T_PLANT, table, [key]))}
    for x in "ABC":
        kx = ("plant", x)
        reading = family_reading(table, kx, SIZES[x], len(fam[x]))
        n, _, m = map(sum, zip(*table[kx]))
        reading["matched_pairs_counted"] = m
        reading["exact_expected_unlike_fraction"] = str((PLANT_UNLIKE * m + FREE_UNLIKE * (n - m)) / n)
        reading["exact_expected_t"] = rounded(t_expected(n, m))
        reading["t_minus_expected"] = stat(*jackknife(
            lambda tot, kx=kx: t_of(tot[kx][0], tot[kx][1]) - t_expected(tot[kx][0], tot[kx][2]), table, [kx]))
        k2[x] = reading
    gp = {x: g2_fn(("plant", x), SIZES[x]) for x in "ABC"}
    k2["differences"] = {f"{x}-{y}": stat(*jackknife(lambda tot, x=x, y=y: gp[x](tot) - gp[y](tot), table, plant_keys))
                         for x, y in (("A", "B"), ("A", "C"), ("B", "C"))}
    k2["separation"] = separation_reading(table, "plant")
    k2["pass"] = {
        "i": bool(not k2["matched_pairs_alone"]["t_minus_planted"]["resolved"]),
        "ii": bool(k2["A"]["t"]["resolved"]),
        "iii": bool(k2["differences"]["A-B"]["resolved"]),
        "iv": bool(not any(k2[x]["t_minus_expected"]["resolved"] for x in "ABC")),
        "v": bool(k2["separation"]["1"]["t"]["resolved"]
                  and not any(k2["separation"][str(d)]["t"]["resolved"] for d in SEPARATIONS[1:])),
    }
    k2["passes"] = all(k2["pass"].values())

    k1 = gauss_control(sphere, el0, fam)
    k1b = potential_control(sphere, dist, fam)
    stocks = [len(x) for x in labels]
    controls = {
        "K1_gauss": k1,
        "K1_passes": all(v["cuts_equal_to_enclosed_charge"] == v["collars"] and v["electric_coupling"] == "1"
                         for v in k1.values()),
        "K1w_passes": all(v["weakened_reader_collars_that_differ"] > 0 for v in k1.values()),
        "K1b_static_potential": k1b,
        "K1b_passes": all(v["boundary_sum_is_one_within_1e-9"] for v in k1b.values()),
        "K2_planted_contact_coupling": k2,
        "K3_release_binding": {"shot_0_colour_stocks": stocks[0], "load_one_homes": len(sphere.homes),
                               "shots_with_charge_assertions_passed": SHOTS,
                               "rebuilt_shot_0_equals_archived_cohort": True},
        "K3_passes": stocks[0] == 125 and len(sphere.homes) == 223,
    }
    verdict["R5"] = bool(controls["K1_passes"] and controls["K1w_passes"] and controls["K1b_passes"]
                         and k2["passes"] and controls["K3_passes"])
    for_row = all(verdict[k] for k in ("R1", "R2", "R3", "R4", "R5"))
    outcome = ("for the row: R1 to R5 hold" if for_row else
               "N: the coupling is constant across the three collar scales within the reader's resolution"
               if verdict["N"] else "mixed")
    return {
        "release": RELEASE, "seed": SEED, "level": 2, "prereg_sha256": PREREG_SHA256, "inputs": DIGESTS,
        "shots": SHOTS, "threshold_in_standard_errors": THRESHOLD,
        "geometry": {"owners": sphere.n, "enrolled_seams": len(sphere.seams),
                     "components": sorted((len(m) for m in sphere.comps), reverse=True),
                     "collars": {x: len(fam[x]) for x in "ABC"},
                     "distinct_owner_pairs_inside_collars": {x: len(weights[x]) for x in "ABC"}},
        "colour_stocks_per_shot": {"total": sum(stocks), "least": min(stocks), "most": max(stocks)},
        "forecast_under_independent_equiprobable_levels": {"unlike_fraction": str(FREE_UNLIKE), "t": 0, "g2": 0},
        "native": {"A": native["A"], "B": native["B"], "forecasts_for_C": forecast, "C": held,
                   "differences_of_g2": native["differences"], "separation": native["separation"],
                   "shot_0_alone": native["shot_0_alone"]},
        "criteria": verdict,
        "outcome": outcome,
        "controls": controls,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    cli.add_argument("--archive", type=Path, help="observations folder of the release; checks its run manifest")
    args = cli.parse_args()
    result = report(args.archive)
    if args.verify:
        require(matches(OUT, result), "the recomputed readings differ from collar-scales.json")
        print("Verified the three collar scales, the held-out reading, the separation table and every control."
              + (" Archive run manifest checked." if args.archive else ""))
        return
    OUT.write_text(json.dumps(result, indent=1) + "\n")
    print(result["outcome"])


if __name__ == "__main__":
    main()

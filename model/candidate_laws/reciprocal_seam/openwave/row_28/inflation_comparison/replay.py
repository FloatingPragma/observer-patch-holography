#!/usr/bin/env python3
"""Bounded native comparison for Reciprocal Seam, not a microwave-sky fit.

Disjoint ancestry lemma. Let finite primitive source records U have a product
law. Let named readouts Y and Z be deterministic functions of disjoint sets
A and B of the primitive coordinates. For any y,z, the sum of the product
weights on {Y=y,Z=z} splits into the two marginal sums (the other factors
sum to one). Thus P(Y=y,Z=z)=P(Y=y)P(Z=z), and Cov(Y,Z)=0. The same proof
works for independent blocks, including local instrument randomness in
the respective blocks. Disjoint readable histories alone do not give the
product-law premise. A common source, correlated marks, conditioning on
receipt, or unmeasured detector couplings can invalidate factorization.

Inputs are deposited Atlas receipts, with optional mounted release manifest
and bounded raw block verification. No new simulation or astronomical fit.
"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import isclose, sqrt
from pathlib import Path
from struct import unpack
import json

RELEASE = "20261203-electric-seams-v1"
SCALES = ("level8", "level10", "level13", "level202-r7904")
STATS = (
    "surface-statistics.json", "sphere_census.json", "block-fluctuations.json",
    "defects.json", "causal-four-step-audit.json",
)


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def dig(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def fraction(x):
    return {"exact": str(x), "decimal": float(x)}


def equal(a, b, reason):
    require(isclose(a, b, rel_tol=2e-13, abs_tol=2e-15), reason)


def counts(row):
    n = row["stations"]
    formed = row["formed_negative"] + row["formed_neutral"]
    f = F(formed, n)
    equal(f, row["formed_share"], "Stored formed fraction differs from integer counts")
    return {"reporters": n, "formed_halves": formed, "formed_share": fraction(f)}


def bounds():
    # A strict 2+0→1+1 seam transfers at most one load; its flux branch
    # does not change that stock transition. A triangle has at most 3·2^k
    # enrolled crossing seams, even if all its geometric gateways enroll.
    triangles = []
    for k in (0, 1, 2, 4, 7, 10, 15):
        stations, boundary = 4**k, 3 * 2**k
        bound = min(stations, boundary)
        triangles.append({
            "depth": k, "reporters": stations, "geometric_boundary_gateways": boundary,
            "max_removed_load_bound": bound,
            "after_mean_inside_lower_bound": fraction(F(2) - F(bound, stations)),
            "remaining_excess_above_uniform_one_lower_bound": fraction(F(1) - F(bound, stations)),
        })

    # Ideal IID product weights. At most 3·2^(r−1) simple paths. Along
    # a fixed path each next site is opposite extreme (1/7) and the two
    # independent facing offers admit the step with probability (15/16)^2.
    tails = []
    for r in (1, 2, 4, 6, 8, 10, 12):
        tail = (3 * 2**(r-1)) * F(2, 7) * (F(1, 7)*F(15, 16)**2)**r
        require(tail == F(3, 7) * F(225, 896)**r, "Path bound formula")
        # Disjoint radius-r reads factor above 2r. Replacing the two full
        # flags with local flags moves E[YZ] by at most 2p and
        # E[Y]E[Z] by at most 2p.
        tails.append({
            "truncation_radius_hops": r, "minimum_graph_separation_hops": 2*r+1,
            "active_path_probability_upper_bound": fraction(tail),
            "absolute_formed_flag_covariance_upper_bound": fraction(min(F(1,4),4*tail)),
        })
    return {
        "loaded_triangle": {"preparation": "All interior reports start at load 2 and all exterior reports start at 0; exact saturating count is not required. The trivial one-transfer-per-owner bound improves the geometric bound for very small triangles.",
                            "scope": "Primary stock repair only, not later flux propagation, radiation transport, or a fitted density field.",
                            "rows": triangles},
        "formed_covariance": {"scope": "Ideal independent load, facing offer and priority marks; graph separation and binary formed flags, not sky angles or physical mass and not measured covariance of the fixed seeded sample.",
                              "rows": tails},
    }


def pair_toy():
    def formation(bit):
        before = (1, 1) if not bit else (2, 0)
        after = (1, 1)
        return int(before != after)

    uniforms = list(product((0, 1), repeat=2))
    result = {}
    for name, coupling in (("independent", lambda a,b: (a,b)),
                           ("shared_source", lambda a,b: (a,a))):
        rows = [tuple(map(formation, coupling(a,b))) for a,b in uniforms]
        pa,pb,pab = (F(sum(v), len(rows)) for v in zip(*((a,b,a*b) for a,b in rows)))
        result[name] = {
            "outcomes_00_01_10_11_counts": [rows.count(x) for x in uniforms],
            "left_formed_probability": fraction(pa), "right_formed_probability": fraction(pb),
            "both_formed_probability": fraction(pab),
            "formed_covariance": fraction(pab-pa*pb),
        }
    require([r["left_formed_probability"]["exact"] for r in result.values()] == ["1/2", "1/2"], "Toy left marginal")
    require([r["right_formed_probability"]["exact"] for r in result.values()] == ["1/2", "1/2"], "Toy right marginal")
    require([r["formed_covariance"]["exact"] for r in result.values()] == ["0", "1/4"], "Toy covariance")
    return {"scope":"An exact two-seam primary-rule fixture. Both enrolled seams are isolated from other candidates, and repair changes 20 to 11 while 11 stays unchanged. The correlated preparation is a counterexample about inference, not the seeded archive or a physical radiation experiment.",
            "equally_weighted_source_draws": [list(x) for x in uniforms], "results": result}


def check_manifest(archive, run, expected):
    if archive is None:
        return {"deposited_sha256": expected, "raw_manifest_verified": False}
    path = archive / run / "manifest.json"
    require(dig(path) == expected, f"Manifest hash mismatch for {run}")
    document = read(path)
    require(document["run"] == run and document["release"] == RELEASE, f"Wrong native release for {run}")
    return {"deposited_sha256": expected, "raw_manifest_verified": True}


def verify_panels(archive, row):
    run = row["run"]
    files = archive / run / "material"
    manifest = read(archive / run / "manifest.json")
    count = row["stations_per_panel"]
    popped = row["panel_first_native_offsets"]
    starts = []
    ids_and_loads = sha256()
    rows_path = files / "rows.u8"
    require(rows_path.stat().st_size == 48 * manifest["owners"], f"Wrong material size {run}")
    require(manifest["files"][f"{run}/material/rows.u8"]["sha256"] ==
            row["registered_material_rows_sha256"], f"Wrong material manifest pointer {run}")
    if manifest["closure_certified"]:
        starts = popped
    else:
        with (files / "keys.u64").open("rb") as keys, (files / "core-mask.u8").open("rb") as mask:
            def key(index):
                keys.seek(8*index)
                return unpack("<Q", keys.read(8))[0]
            for target in popped:
                low, high = 0, manifest["owners"]
                while low < high:
                    mid = (low+high)//2
                    if key(mid) < target:
                        low = mid + 1
                    else:
                        high = mid
                keys.seek(8*low)
                require(all(value == target+i for i,value in enumerate(unpack(f"<{count}Q", keys.read(8*count)))),
                        f"Readout panel lacks contiguous native keys {run}")
                mask.seek(low)
                require(mask.read(count) == bytes([1])*count, f"Panel includes an unreported owner {run}")
                starts.append(low)
    sums0, sums1 = [], []
    with rows_path.open("rb") as handle:
        for address,start in zip(popped,starts):
            handle.seek(start*48)
            blob = handle.read(count*48)
            before, after = blob[::48], blob[1::48]
            require(len(blob) == count*48 and max(before) <= 2 and max(after) <= 2,
                    f"Invalid exact block read {run}")
            ids_and_loads.update(b"".join(i.to_bytes(8, "little") for i in range(address,address+count)))
            ids_and_loads.update(b"".join(map(bytes,zip(before,after))))
            sums0.extend(n-1 for n in before)
            sums1.extend(n-1 for n in after)
    require(len(sums0) == row["total_stations_read_at_both_cuts"], f"Wrong panel count {run}")
    require(ids_and_loads.hexdigest() == row["sampled_addresses_and_loads_sha256"],
            f"Wrong independently hashed sampled records {run}")
    size, check = 1, []
    for recorded in row["paired_statistics"]:
        n = len(sums0)
        d = [y-x for x,y in zip(sums0,sums1)]
        require(n == recorded["subtriangles"] and size == recorded["stations_per_subtriangle"], f"Scale count {run}")
        require(max(map(abs,d)) == recorded["largest_absolute_net_load_change"], f"Crossing transfer {run}")
        rms0 = sqrt(sum(x*x for x in sums0) / n) / size
        rms1 = sqrt(sum(x*x for x in sums1) / n) / size
        equal(rms0, recorded["initial_RMS_about_load_one"], f"Initial block RMS {run}")
        equal(rms1, recorded["settled_RMS_about_load_one"], f"Settled block RMS {run}")
        equal(sqrt(sum(x*x for x in d)/n)/size, recorded["RMS_mean_load_change_in_paired_regions"], f"Paired block RMS {run}")
        check.append({"m":size, "squared_load_excess_sum_prepared":sum(x*x for x in sums0),
                      "squared_load_excess_sum_settled":sum(x*x for x in sums1),
                      "sum_net_block_transfer_squared":sum(x*x for x in d),
                      "sum_initial_excess_times_net_transfer":sum(x*y for x,y in zip(sums0,d))})
        if size < count:
            require(n%4 == 0, "Was not a union of complete subtriangles")
            sums0 = [sum(sums0[i:i+4]) for i in range(0,n,4)]
            sums1 = [sum(sums1[i:i+4]) for i in range(0,n,4)]
        size *= 4
    require(size == 4*count, f"Wrong panel hierarchy {run}")
    return {"verified_bulk_rows": len(popped)*count, "sample_address_and_load_sha256":ids_and_loads.hexdigest(),
            "exact_integer_sums":check}


def replay(atlas, archive, verify):
    s,c,b,d,g = (read(atlas/name) for name in STATS)
    require(all(x["release"] == RELEASE for x in (s,c,b,d,g)), "Mixed archived releases")
    receipt_digests = {name: dig(atlas/name) for name in STATS}
    for name, expected in s["input_sha256"].items():
        require(dig(atlas/name) == expected, f"Surface receipt dependency hash mismatch: {name}")
        receipt_digests[name] = expected
    surface_runs = {x["run"]: x for x in s["open_level202_windows_same_preparation"]}
    largest = surface_runs["level202-r7904"]
    cases = {r: row for r,row in s["complete_spheres"].items()}
    cases.update(surface_runs)
    manifests = {r:check_manifest(archive,r,row["manifest_sha256"]) for r,row in sorted(cases.items())}
    census = c["level202_sectors"]
    require(census["manifest_sha256"] == largest["manifest_sha256"] == g["run_manifest_sha256"]["level202-r7904"],
            "Mismatched Level 202 manifest among independent receipts")
    rates = [counts(cases[r]) | {"run":r} for r in SCALES[:-1]]
    for r in SCALES[-1:]:
        rates.append(counts(cases[r]["reporting_core"]) | {"run":r})
    exact_forecast = sum(F(v["formed_share"]["exact"]) for v in rates[:3])/3
    diff = 100*(exact_forecast-F(rates[-1]["formed_share"]["exact"]))
    equal(diff,s["bulk_rate_check"]["difference_in_percentage_points"],"Wrong level transfer difference")
    scopes = {n:counts(largest[n]) for n in ("reporting_core","heard_from","not_heard_from")}
    require(scopes["heard_from"]["reporters"]+scopes["not_heard_from"]["reporters"] == scopes["reporting_core"]["reporters"],
            "The heard/unheard reporters do not partition the same core")
    sector_rows = []
    fkeys = ("formed_half_negative_e","formed_half_neutral")
    for label,full,heard,unheard in zip(census["chart_sectors"],census["all_reporting_by_sector"],
                                      census["heard_by_sector"],census["not_heard_by_sector"],strict=True):
        def f(row):
            return F(sum(row[k] for k in fkeys),row["origins"])
        require(all(full[k] == heard[k]+unheard[k] for k in ("origins",*fkeys)),f"Non-partition for {label}")
        if label == "home":
            require(full["origins"] == heard["origins"] == 1 and not unheard["origins"], "Unexpected centre sector")
            continue
        gap = f(heard)-f(unheard)
        require(gap>0,f"Coverage selection does not hold for {label}")
        sector_rows.append({"sector":label,"all_reporting":fraction(f(full)), "heard":fraction(f(heard)),
                            "not_heard":fraction(f(unheard)),"gap_percentage_points":fraction(100*gap)})
    outer = s["outer_level202_band"]
    d_large = next(z for z in d["runs"] if z["run"] == "level202-r7904")
    bands = [a for a in d_large["arrival_bands"] if (a["first_version"],a["last_version"]) == (outer["first_version"],outer["last_version"])]
    require(len(bands)==1, "Missing Level 202 load band")
    blocks = []
    require(all(x["manifest_sha256"] == manifests[x["run"]]["deposited_sha256"] for x in b["runs"]),
            "Incorrect block receipt manifest")
    for row in b["runs"]:
        if row["run"] not in SCALES:
            continue
        out = {"run":row["run"],"paired_statistics":row["paired_statistics"],"panel_rows":row["total_stations_read_at_both_cuts"]}
        for z in row["paired_statistics"]:
            equal(z["independent_preparation_RMS_reference"],sqrt(2/(7*z["stations_per_subtriangle"])),"Wrong ideal IID baseline")
            equal(z["settled_RMS_about_load_one"]/z["initial_RMS_about_load_one"],z["settled_to_initial_RMS_ratio"],"Wrong RMS reduction ratio")
            require(z["largest_absolute_net_load_change"]<=z["native_boundary_transfer_bound"],"Primary transfer exceeds cut")
        if verify:
            out["raw_panel_control"] = verify_panels(archive,row)
        blocks.append(out)
    require(len(blocks)==4, "Missing a fixed scale")
    return {
        "release":RELEASE,
        "scope":"Named stations' comparable primary readouts on saved preparations. No global clock, radiation transfer, fitted cosmological correlation, or uniquely identified spacetime is inferred.",
        "provenance":{"atlas_input_sha256":receipt_digests,"run_manifests":manifests,"full_run_replayed":False},
        "formed_share":{"per_run":rates,"complete_sphere_equal_weight_forecast":fraction(exact_forecast),
                        "forecast_minus_r7904_percentage_points":fraction(diff),"r7904_coverage":scopes,
                        "r7904_heard_minus_not_heard_percentage_points":fraction(100*(F(scopes["heard_from"]["formed_share"]["exact"])-F(scopes["not_heard_from"]["formed_share"]["exact"]))),
                        "r7904_sectors":sector_rows,"r7904_outer_arrival_band":{
                            "arrival_versions":[outer["first_version"],outer["last_version"]],
                            "reporters":outer["total"]["stations"],"formed_share":counts(outer["total"])["formed_share"],
                            "sector_load_statistic":bands[0]["chart_sector_load_statistic"],
                        }},
        "block_fluctuations":{"scope":b["fixed_observer_comparison"],"scale":b["address_scale"],"runs":blocks},
        "causal_cut":{"counts":g["measurements"],"flat_2_plus_1_and_3_plus_1_witnesses_recorded":all(k in g for k in ("planar_assignment","nonplanar_assignment")),
                      "scope":"Finite consistency of receipt order, not unique physical dimension, distances, or flatness."},
        "exact_native_bounds":bounds(),
        "disjoint_ancestry_countermodel":pair_toy(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas-data", type=Path, required=True, help="Atlas data/universe-history directory")
    parser.add_argument("--archive", type=Path, help="Mounted observations directory; omit for published receipt replay only")
    parser.add_argument("--verify-raw-panels", action="store_true", help="Independently stream the raw fixed panels for L8/L10/L13/r7904")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.verify_raw_panels and args.archive is None:
        parser.error("--verify-raw-panels needs --archive")
    result = replay(args.atlas_data, args.archive, args.verify_raw_panels)
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n")

"""Check the causal order and the entropy trade on the same four birth stations."""

import argparse
from cmath import phase
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ....observer_tests.causality.observer_past import checked_preparation, predecessors
from ...row_28.clocked_waist_ambiguity import inventory, relay
from ...row_30.cross_level import enrolled_graph, roundtrip_reads
from ...row_19.late_collar_readout import ARCHIVE, MANIFESTS
from .boundary_fibres import require

HERE = Path(__file__).resolve().parent
# This certificate was fitted to the union of the two productive orders.
# Verification uses only integer/rational arithmetic and native records.
PLANAR = {
    1597173410: (124, 171),
    1597173416: (124, -171),
    1597173417: (96, 0),
    1597173418: (222, -75),
    1597173419: (150, -79),
    1597173422: (150, 79),
    1597173423: (222, 75),
    1597173457: (-28, 171),
    1597173460: (-28, -171),
    1597173461: (-126, -75),
    1597173462: (0, 0),
    1597173463: (-54, -79),
    1597173468: (-54, 79),
    1597173471: (-126, 75),
}


def mounted_rows(archive, radius):
    name = f"level202-r{radius}"
    raw = (archive / name / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == MANIFESTS[name], "Run manifest differs")
    manifest = json.loads(raw)
    require(
        manifest["run"] == name and manifest["release"] == "20261203-electric-seams-v1",
        "Wrong electric release or cut",
    )
    n = manifest["owners"]
    layout = {
        "keys.u64": ("<u8", (n,)),
        "rows.u8": ("u1", (n, 48)),
        "neighbors.u32": ("<u4", (n, 3)),
        "core-mask.u8": ("u1", (n,)),
    }
    arrays = {}
    for file, (dtype, shape) in layout.items():
        rel = f"{name}/material/{file}"
        path = archive / rel
        require(
            path.stat().st_size
            == manifest["files"][rel]["bytes"]
            == int(np.prod(shape)) * np.dtype(dtype).itemsize,
            "Different material extent",
        )
        arrays[file] = np.memmap(path, dtype=dtype, mode="r", shape=shape)
    keys = arrays["keys.u64"]

    @cache
    def row(owner):
        i = int(np.searchsorted(keys, np.uint64(owner)))
        require(
            i < n and int(keys[i]) == owner and arrays["core-mask.u8"][i] == 1,
            "Station outside reporting core",
        )
        peers = arrays["neighbors.u32"][i]
        require(all(j < n for j in peers), "Exterior stub")
        return tuple(map(int, keys[peers])), arrays["rows.u8"][i]

    return row


def acquire_order(row, inside, endpoints):
    cones = []
    first_reads = {}
    switched = {}
    neighbors = enrolled_graph(row)
    for owner in inside:
        depths = inventory(owner, neighbors, stop=4)
        arrivals, successors, count, _ = relay(
            owner, depths, row, neighbors, lambda a, b: 0, stop=4
        )
        names, parents = predecessors((owner, 4), successors, count)
        past = {}
        index = {e: i for i, e in enumerate(names)}
        for i, n in enumerate(names):
            mask = 1 << i
            for earlier in parents[n]:
                mask |= past[earlier]
            past[n] = mask
        region = {n for n in names if (past[n] >> index[owner, 0]) & 1}
        require(
            set(endpoints) <= {i for i, v in region},
            "Birth station outside the interval",
        )
        independently_read = roundtrip_reads(row, neighbors, owner)
        first_reads[str(owner)] = {str(i): arrivals[i] for i in endpoints}
        require(
            all(
                arrivals[i] == independently_read[i]
                and arrivals[i][2] == checked_preparation(i, row, neighbors)
                for i in endpoints
            ),
            "Independent source or ingress read differs",
        )
        require(
            max(arrivals[i][0] for i in endpoints) == 2,
            "Changed first common load reading",
        )
        # Initialization draws enrollment independently of the sharp load, and
        # the journal forwards new origin addresses. Retest that mechanism on
        # the four primary preparations certified admissible on this Book.
        arms = {}
        for orientation in product((0, 2), repeat=2):
            loads = dict(
                zip(
                    endpoints,
                    (
                        orientation[0],
                        2 - orientation[0],
                        orientation[1],
                        2 - orientation[1],
                    ),
                    strict=True,
                )
            )

            def prepared(origin):
                peers, native = row(origin)
                if origin in loads:
                    native = native.copy()
                    native[0] = loads[origin]
                return peers, native

            changed, graph, size, _ = relay(
                owner, depths, prepared, neighbors, lambda a, b: 0, stop=4
            )
            require(
                size == count
                and graph == successors
                and set(changed) == set(arrivals)
                and all(changed[i][:2] == arrivals[i][:2] for i in arrivals),
                "Journals distinguish preparations in their productive order",
            )
            require(
                all(changed[i][2] == loads.get(i, arrivals[i][2]) for i in arrivals),
                "Source change failed to reach receiver",
            )
            arms[",".join(map(str, orientation))] = [changed[i][2] for i in endpoints]
        switched[str(owner)] = arms
        cones.append((region, past, index))
    union = sorted(cones[0][0] | cones[1][0])

    def precedes(early, late):
        answers = {
            bool(early in index and (past[late] >> index[early]) & 1)
            for region, past, index in cones
            if late in region
        }
        require(len(answers) == 1, "Receivers disagree on a shared dependence")
        return answers.pop()

    causal = {(a, b) for a in union for b in union if a != b and precedes(a, b)}
    shared = sorted(cones[0][0] & cones[1][0])
    return (
        union,
        causal,
        {
            "receivers": first_reads,
            "sizes": [len(x[0]) for x in cones],
            "prepared_load_reports_with_identical_productive_order": switched,
            "common_events": shared,
            "common_pairs": len(list(combinations(shared, 2))),
            "individual_events": [sorted(x[0]) for x in cones],
        },
    )


def chart_check(events, causal, depth, stretch):
    require(set(PLANAR) == {i for i, v in events}, "Certificate has different stations")
    sites = {
        o: (Q(x) * stretch, Q(y) / stretch, Q(depth if o == 1597173422 else 0))
        for o, (x, y) in PLANAR.items()
    }
    margins = []
    for a, b in combinations(events, 2):
        dt = 100 * (b[1] - a[1])
        interval = dt**2 - sum((x - y) ** 2 for x, y in zip(sites[a[0]], sites[b[0]]))
        require(
            interval != 0
            and ((interval > 0 and dt > 0) == ((a, b) in causal))
            and ((interval > 0 and dt < 0) == ((b, a) in causal)),
            "Chart fails at a recorded pair",
        )
        margins.append(abs(interval))
    return sites, str(min(margins))


def triangle_normal(a, b, c):
    u, v = [x - y for x, y in zip(b, a)], [x - y for x, y in zip(c, a)]
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]


def survey(sites, inside, endpoints):
    a, b = (sites[i] for i in inside)
    c, d = (sites[i] for i in endpoints if i not in inside)
    normal = triangle_normal(a, b, d)
    volume = abs(sum(k * (x - y) for k, x, y in zip(normal, c, a))) / 6
    face = sum(x * x for x in normal) / 4
    face_squares = [
        sum(x * x for x in triangle_normal(*points)) / 4
        for points in combinations((a, b, c, d), 3)
    ]
    return {
        "tetrahedron_volume": str(volume),
        "face_owners": [*inside, endpoints[-1]],
        "face_area_squared": str(face),
        "whole_rim_face_area_squares": list(map(str, face_squares)),
        "whole_rim_area_approximate": sum(sqrt(x) for x in face_squares),
        "inside_baseline_squared": str(sum((x - y) ** 2 for x, y in zip(a, b))),
    }


def count_completions(aperture, reference, inside):
    weights = reference["accepted_primary_orientations_normalized"]
    require([Q(w) for w in weights] == [Q(1, 4)] * 4, "Different native reference")
    fibres, fine = defaultdict(set), defaultdict(set)
    for read in aperture["matchingReads"]:
        require(
            read["weight"] == "1/16 given input word",
            "Different matched branch probability",
        )
        signs, exterior = [], []
        for record in read["localCopies"]:
            i, j = record["owners"]
            require((i in inside) != (j in inside), "Seam does not cross the cut")
            inner = int(j in inside)
            pair = record["bothSignedCollarRecords"]
            signs.append(pair[inner])
            require(
                pair[1 - inner] == -pair[inner] and abs(pair[inner]) == 2,
                "Collar copies disagree",
            )
            exterior.append(
                (record["owners"][1 - inner], pair[1 - inner], record["coin"])
            )
        require(
            signs == read["word"]
            and [v[2] for v in exterior] == read["completionCoins"],
            "Different orientation or coin convention",
        )
        fibres[sum(signs)].add(tuple(exterior))
        fine[tuple(signs)].add(tuple(exterior))
    sizes = [len(fibres[k]) for k in (-4, 0, 4)]
    require(
        sizes == [4, 8, 4]
        and len(set.union(*fibres.values())) == 16
        and sorted(map(len, fine.values())) == [4] * 4
        and len(aperture["matchingReads"]) == 16,
        "Unexpected observable completion multiplicities",
    )
    # dH/dp at p*=1/2 is -sum_i p'_i log2(p*_i).
    # On the fair law all probabilities and completion counts are powers of two.
    weights = [Q(n, 16) for n in sizes]
    direction = [Q(1, 2), Q(-1), Q(1, 2)]

    def bits(n):
        require(n > 0 and n & (n - 1) == 0, "Expected exact power of two")
        return n.bit_length() - 1

    inside_slope = sum(
        v * (bits(w.denominator) - bits(w.numerator))
        for v, w in zip(direction, weights)
    )
    rim_slope = sum(v * bits(n) for v, n in zip(direction, sizes))
    require((inside_slope, rim_slope) == (1, -1), "Failed first-order balance")
    # These symmetric portfolios have the same binary entropy h(p).
    low_p, high_p = Q(1, 4), Q(3, 4)
    require(low_p == 1 - high_p, "Portfolios do not have equal binary entropy")
    change_inside = high_p - low_p  # an additional sign bit when the sum is nonzero
    change_rim = (high_p - low_p) * (bits(sizes[0]) - bits(sizes[1]))
    require(change_inside == -change_rim == Q(1, 2), "Portfolio balance fails")
    return {
        "total_signs": [-4, 0, 4],
        "exterior_completions": sizes,
        "native_probabilities": list(map(str, weights)),
        "resolved_sign_pair_counts": [4] * 4,
        "direction": "increase probability p of equal inside signs, keep each sign fair",
        "slope_in_bits_per_unit_p": {
            "inside": str(inside_slope),
            "exterior": str(rim_slope),
        },
        "matched_portfolios_p": ["1/4", "3/4"],
        "inside_difference_bits": str(change_inside),
        "exterior_difference_bits": str(change_rim),
    }


def measure_return(aperture, trip, hand):
    # Join every actual outcome by signed word and coins, independently of readout.
    def key(row, coins):
        return tuple(row["word"]), tuple(row[coins])

    arms = {key(r, "completionCoins") for r in aperture["matchingReads"]}
    trip_records = {
        key(r, "completionCoins"): r["returnReceiptSha256"] for r in trip["all"]
    }
    banks = {
        key(r, "completion_coins"): r["banks"]
        for r in hand["clock_banks_all_completions"]
    }
    require(
        arms == set(trip_records) == set(banks) and len(arms) == 16,
        "Return register differs",
    )
    require(
        len(set(trip_records.values())) == 1, "Native route depends on a birth reading"
    )
    exposures = {}
    for route in trip["lookedUpReturnReadings"]:
        totals = {}
        for signed in (-4, 0, 4):
            subset = [
                banks[k][route["id"]] for k in sorted(arms) if sum(k[0]) == signed
            ]

            def phasor(stamp):
                xy = [
                    sum(r[stamp][j] for r in subset)
                    / (
                        len(subset)
                        * hand["independent_shots_per_setting_per_quadrature"]
                    )
                    - 1 / 6
                    for j in (0, 1)
                ]
                return complex(*xy)

            angle = phase(phasor("return_clicks") / phasor("launch_clicks"))
            if angle < -0.25:
                angle += 2 * pi
            totals[str(signed)] = angle / hand["measured_rad_per_booked_exposure"]
        exposures[route["id"]] = totals
    limit = hand["simultaneous_99_paired_portfolio_contrast_error_bound_exposures"]
    require(
        all(max(v.values()) - min(v.values()) < limit for v in exposures.values()),
        "New signed bin comparison resolved a differential exposure",
    )
    require(
        all(
            exposures["addedReflectorHold"][k] - exposures["outAndBackForward"][k] > 0.8
            for k in exposures["outAndBackForward"]
        ),
        "Hold sensitivity control failed",
    )
    return {
        "same_native_route_digest_in_all_bins": next(iter(trip_records.values())),
        "booked_exposures_by_total_sign": exposures,
        "simultaneous_99_contrast_bound_booked_exposures": limit,
    }


def measure(archive):
    paths = [
        HERE / (s + ".json")
        for s in ("aperture", "primary-reference", "boundary-fibres")
    ]
    paths += [
        HERE.parent / "held_ruler" / name
        for name in ("round-trip.json", "readouts.json")
    ]
    aperture, primary, boundary, trip, hand = [
        json.loads(p.read_bytes()) for p in paths
    ]
    require(
        trip["completionReceiptSha256"] == sha256(paths[0].read_bytes()).hexdigest()
        and hand["route_receipt_sha256"] == sha256(paths[3].read_bytes()).hexdigest(),
        "Return data source differs",
    )
    inside = boundary["cuts"]["2"]["owners"]
    endpoints = sum(primary["readings"]["ordinary"]["observing_births"], [])
    require(
        inside == [1597173417, 1597173462] and endpoints[-1] == 1597173422,
        "Different surveyed cut",
    )
    require(
        len(primary["readings"]["ordinary"]["fixed_guard_outcomes"]) == 4
        and all(
            v["accepted"]
            for v in primary["readings"]["ordinary"]["fixed_guard_outcomes"].values()
        ),
        "One prepared orientation fails its native primary birth check",
    )
    require(
        primary["run_manifest_sha256"] == MANIFESTS
        and aperture["runManifestSha256"]
        == boundary["manifest_sha256"]
        == MANIFESTS["level202-r3000"],
        "Different source archives",
    )
    banks = []
    for radius in (3000, 7904):
        banks.append(acquire_order(mounted_rows(archive, radius), inside, endpoints))
    require(banks[0] == banks[1], "Cut truncation changes the causal comparison")
    events, causal, records = banks[0]
    checked, surveys = {}, {}
    for name, depth, stretch in (
        ("surface", 0, Q(1)),
        ("bulk", 20, Q(1)),
        ("bulk_shear", 20, Q(101, 100)),
    ):
        points, margin = chart_check(events, causal, depth, stretch)
        checked[name] = {
            "z_at_1597173422": depth,
            "x_stretch_y_inverse": str(stretch),
            "minimum_absolute_squared_interval": margin,
        }
        if depth:
            surveys[name] = survey(points, inside, endpoints)
    a, b = surveys.values()
    require(
        a["tetrahedron_volume"] == b["tetrahedron_volume"] != "0"
        and a["face_area_squared"] != b["face_area_squared"],
        "Equal-volume control fails",
    )
    return {
        "release": primary["release"],
        "manifest_sha256": MANIFESTS,
        "input_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        "inside": inside,
        "birth_endpoints": endpoints,
        "first_load_and_interval_records": records,
        "union_event_count": len(events),
        "union_pairs": len(events) * (len(events) - 1) // 2,
        "timelike": len(causal),
        "station_xy": PLANAR,
        "time_units_per_local_version_in_witness": 100,
        "charts": checked,
        "kinematic_equal_volume_comparison": surveys,
        "measured_boundary_register": count_completions(
            aperture, primary["readings"]["ordinary"], inside
        ),
        "held_return_comparison": measure_return(aperture, trip, hand),
        "scope": "The replayed journal carries first loads. The matched Collider register carries signs and coins. The named cut is shared. Chart lengths and tetrahedron area are comparison predictions. No proper ball, stress or gravitational coupling is calibrated by this test.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(measure(args.archive), indent=2) + "\n"
    if args.verify:
        require(
            output == (HERE / "shared-birth-diamond.json").read_text(),
            "Shared chart receipt differs",
        )
        print(
            "Verified the two shared causal intervals, both equal-volume charts and the nonzero entropy balance."
        )
    else:
        print(output, end="")

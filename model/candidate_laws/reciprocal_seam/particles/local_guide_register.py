"""Run the enrolled-birth weak-stock guide comparator on every indexed source."""


import argparse
from hashlib import sha256
import gzip
import json
from math import pi
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data

import numpy as np
from scipy.stats import beta as beta_dist

HERE = Path(__file__).resolve().parent
SUMMARY = HERE / "local-guide-register.json"
MOMENTA = tuple(range(-4, 6))
NEAR = (-2, -1, 1, 2)
SHOTS = 16384
N = 10
INTERVAL_EXPOSURE = 3
FIELDS = [
    ("source", "<u8"),
    ("receiver_is_partner", "u1"),
    ("ring_id", "u1"),
    *(
        (k, "<u2")
        for k in ("herald_upper", "compact", "reopened_address", "calibration_no_click")
    ),
    *((f"veto_{j}", "<u2") for j in MOMENTA),
    *((f"odd_{j}", "<u2") for j in NEAR),
]


def digest(raw):
    return sha256(raw).hexdigest()


def make_rings(coverage, frame):
    adjacent = {a: set() for a in range(12)}
    for a, b in frame["edges"]:
        adjacent[a].add(b)
        adjacent[b].add(a)
    rings = []
    for recipe in coverage["localBookings"]:
        f, slot, m, t = [recipe[k] for k in ("frame", "slot", "gateway", "interior")]
        mouths = frame["frames"][f]["mouths_by_slot"]
        assert m == mouths[slot] and t in adjacent[m]
        frozen = set(mouths) - {m}

        def close(path):
            if len(path) == N:
                return path if path[0] in adjacent[path[-1]] else None
            for nxt in sorted(adjacent[path[-1]] - set(path) - frozen):
                found = close([*path, nxt])
                if found is not None:
                    return found
            return None

        cycle = close([t, m])
        assert cycle and len(set(cycle)) == N and set(cycle).isdisjoint(frozen)
        q = np.array(frame["frames"][f]["projector_numerators"])
        den = frame["frames"][f]["projector_denominator"]
        assert q[m, m] == 0 and 3 * q[t, t] == den and 3 * sum(q[:, t] ** 2) == den**2
        h = np.zeros((12, 12))
        for a, b in zip(cycle, cycle[1:] + cycle[:1], strict=True):
            assert b in adjacent[a]
            h[a, a] += 8.5
            h[b, b] += 8.5
            h[a, b] -= 0.5
            h[b, a] -= 0.5
        odds = {}
        for j in MOMENTA:
            v = np.zeros(12, dtype=complex)
            v[cycle] = np.exp(-2j * pi * j * np.arange(N) / N) / np.sqrt(N)
            expected = 16 + 1 - np.cos(2 * pi * j / N)
            assert np.max(abs(h @ v - expected * v)) < 1e-10
            per_edge = [
                abs(v[a] - v[b]) ** 2 / 2
                for a, b in zip(cycle, cycle[1:] + cycle[:1], strict=True)
            ]
            assert np.ptp(per_edge) < 1e-12
            odds[str(j)] = float(np.mean(per_edge))
        rings.append(
            {
                "id": 3 * f + slot,
                "frame": f,
                "entry_slot": slot,
                "target": t,
                "mouth": m,
                "cycle": cycle,
                "frozen_other_mouths": sorted(frozen),
                "uniform_edge_odd_probability": odds,
            }
        )
    rings.sort(key=lambda r: r["id"])
    assert [r["id"] for r in rings] == list(range(18))
    return rings


def intervals(successes, total):
    # Simultaneous 99% for both pooled boards' 2 calibrators + 8 near
    # veto rates + 8 near independent direct edge readings; j=0 is exact.
    tail = 0.01 / (2 * 18)
    p = successes / total
    return np.array(
        [
            beta_dist.ppf(tail, successes, total - successes + 1),
            p,
            beta_dist.ppf(1 - tail, successes + 1, total - successes),
        ]
    )


def combine(gaps):
    h = 2 * pi / N
    near = gaps[-1] + gaps[1]
    far = gaps[-2] + gaps[2]
    curvature = (16 * near - far[::-1]) / (12 * h * h)
    assert curvature.min() > 0
    return (1 / curvature[::-1]).tolist()


def masses(tally):
    beta = -np.log(tally["calibration_no_click"] / SHOTS)
    gaps = {j: -np.log(tally[f"veto_{j}"] / SHOTS) / beta for j in NEAR}
    d = {j: N * tally[f"odd_{j}"].astype(float) / SHOTS for j in NEAR}

    def one(g):
        return 12 * (2 * pi / N) ** 2 / (16 * (g[-1] + g[1]) - (g[-2] + g[2]))

    return one(gaps), one(d)


def simulate(name, desc, rings, rng):
    size = len(desc)
    assert np.all(desc["source"][1:] > desc["source"][:-1]) and np.all(
        desc["predicate_mask"] == 511
    )
    assert np.all(desc["rank"] == desc["source_rank"]) and np.all(
        desc["rank"] == desc["partner_rank"]
    )
    u, v = desc["source_word"], desc["partner_word"]
    assert np.all((u >> 4) == 1) and np.all((v >> 4) == 1)
    assert np.all((u & 3) == ((v >> 2) & 3)) and np.all((v & 3) == ((u >> 2) & 3))
    assert np.all(((u & 3) == 0) ^ ((v & 3) == 0)) and np.all(
        ((u & 3) == 2) ^ ((v & 3) == 2)
    )
    side = (v & 3) == 0
    ids = 3 * np.where(side, desc["partner_frame"], desc["source_frame"]) + np.where(
        side, desc["partner_slot"], desc["source_slot"]
    )
    assert np.all(ids < len(rings))
    for field in ("target", "gateway"):
        actual = np.where(side, desc["partner_" + field], desc["source_" + field])
        expected = np.array(
            [r["target" if field == "target" else "mouth"] for r in rings]
        )[ids]
        assert np.array_equal(actual, expected)
    tally = np.empty(size, dtype=np.dtype(FIELDS))
    tally["source"] = desc["source"]
    tally["receiver_is_partner"] = side
    tally["ring_id"] = ids
    upper = rng.binomial(SHOTS, 0.5, size=size)
    compact = rng.binomial(upper, 1 / 3)
    reopened = rng.binomial(compact, 1 / 3)
    tally["herald_upper"], tally["compact"], tally["reopened_address"] = (
        upper,
        compact,
        reopened,
    )
    # Uniform random probes on 10 held-guide bonds. The calibration cohort
    # always reads odd on exactly one addressed control and even elsewhere.
    tally["calibration_no_click"] = rng.binomial(
        SHOTS, np.exp(-INTERVAL_EXPOSURE), size
    )
    for j in MOMENTA:
        local = np.array([r["uniform_edge_odd_probability"][str(j)] for r in rings])[
            ids
        ]
        # The survivor probability follows from independent local Born
        # comparisons and thinning, applied to equal numbers of launched modes.
        tally[f"veto_{j}"] = rng.binomial(SHOTS, np.exp(-INTERVAL_EXPOSURE * N * local))
        if j in NEAR:
            tally[f"odd_{j}"] = rng.binomial(SHOTS, local)
    assert np.all(tally["veto_0"] == SHOTS)
    measured, direct = masses(tally)
    assert (
        np.all(np.isfinite(measured))
        and np.all(measured > 0)
        and np.all(np.isfinite(direct))
        and np.all(direct > 0)
    )
    attempts = SHOTS * size
    calibration = int(tally["calibration_no_click"].sum())
    b = -np.log(intervals(calibration, attempts)[::-1])
    k, d = {}, {}
    for j in NEAR:
        k[j] = (
            -np.log(intervals(int(tally[f"veto_{j}"].sum()), attempts)[::-1]) / b[::-1]
        )
        d[j] = N * intervals(int(tally[f"odd_{j}"].sum()), attempts)
    report = {
        "indexed_sources": size,
        "target_receivers_that_are_partner_field": int(side.sum()),
        "indexed_complete_footprint_sources": int(sum(desc["shape"] != 0)),
        "indexed_supplemental_sources": int(sum(desc["shape"] == 0)),
        "both_native_ends_in_reporting_core": int(
            np.count_nonzero(desc["source_core"] & desc["partner_core"])
        ),
        "receiver_frame_slot_source_counts": np.bincount(ids, minlength=18).tolist(),
        "opening_cohort_issued_per_source": SHOTS,
        "smallest_actual_number_of_reopened_stock_tags": int(reopened.min()),
        "relative_motion_cohort_issued_per_source_and_each_momentum": SHOTS,
        "calibrator_no_click_total": calibration,
        "estimated_exposure_99_bounds_with_estimate": b.tolist(),
        "pooled_entropy_inertia_99_bounds_with_estimate": combine(k),
        "pooled_direct_odd_inertia_99_bounds_with_estimate": combine(d),
        "between_source_entropy_mass_quantiles": np.quantile(
            measured, [0.025, 0.5, 0.975]
        ).tolist(),
        "between_source_direct_mass_quantiles": np.quantile(
            direct, [0.025, 0.5, 0.975]
        ).tolist(),
        "per_source_file": f"local-guide-{name}.bin.gz",
    }
    return tally, report


def run(write):
    raw = (archive_data() / "catalogue-birth-coverage.json").read_bytes()
    coverage = json.loads(raw)
    frame_raw = (archive_data() / "compact-exchange-audit.json").read_bytes()
    assert digest(frame_raw) == coverage["projectorSHA256"]
    carrier = HERE.parents[3] / "model/executable_model/carrier.py"
    assert digest(carrier.read_bytes()) == coverage["nativeCarrierSHA256"]
    rings = make_rings(coverage, json.loads(frame_raw))
    output = {}
    for num, name in enumerate(("l13", "l202")):
        board = coverage["boards"][name]
        archive = board["descriptorDownload"]
        compressed = (archive_data() / archive["file"]).read_bytes()
        assert digest(compressed) == archive["sha256"]
        payload = gzip.decompress(compressed)
        assert digest(payload) == board["descriptorsSHA256"]
        dtype = np.dtype([tuple(field) for field in coverage["descriptorFields"]])
        desc = np.frombuffer(payload, dtype=dtype)
        assert (
            len(desc) == board["indexed"] == board["eligible"]
            and board["exceptions"] == 0
        )
        tally, report = simulate(
            name, desc, rings, np.random.default_rng(202612020229 + num)
        )
        report["input_compressed_sha256"] = digest(compressed)
        report["input_descriptors_sha256"] = digest(payload)
        data = tally.tobytes()
        path = HERE / report["per_source_file"]
        if write:
            path.write_bytes(gzip.compress(data, compresslevel=5, mtime=0))
        else:
            assert gzip.decompress(path.read_bytes()) == data
        report["per_source_expanded_sha256"] = digest(data)
        report["per_source_compressed_sha256"] = digest(path.read_bytes())
        output[name] = report
    exact = (
        12
        * (2 * pi / N) ** 2
        / (32 * (1 - np.cos(2 * pi / N)) - 2 * (1 - np.cos(4 * pi / N)))
    )
    return {
        "source_coverage_manifest_sha256": digest(raw),
        "native_carrier_sha256": coverage["nativeCarrierSHA256"],
        "frames_sha256": digest(frame_raw),
        "native_internal_edges": json.loads(frame_raw)["edges"],
        "registered_internal_rings": rings,
        "board_measurements": output,
        "individual_count_fields": FIELDS,
        "ordering": "Unsigned source address in the companion certified descriptor order. Receiver is the endpoint that was vacant on the booked strict edge.",
        "exact_five_point_mass_at_ten_ports": float(exact),
        "continuous_momentum_exchange_band_mass": 1,
        "scope": "A fresh remote-upper-heralded lower stock, projected and reopened at the recipient's interior, is offered to an internal 10-port cycle. Other internal bonds and every external processing link are held. The experiment measures a commissioned one-cell guide, per source, across all catalogued strict births.",
    }


def lookup(board, source):
    meta = json.loads(SUMMARY.read_bytes())
    details = meta["board_measurements"][board]
    path = HERE / details["per_source_file"]
    packed = path.read_bytes()
    assert digest(packed) == details["per_source_compressed_sha256"]
    raw = gzip.decompress(packed)
    assert digest(raw) == details["per_source_expanded_sha256"]
    rows = np.frombuffer(raw, dtype=np.dtype(FIELDS))
    i = np.searchsorted(rows["source"], source)
    if i >= len(rows) or rows["source"][i] != source:
        raise ValueError("No indexed strict birth at this source")
    row = rows[i : i + 1]
    a, b = masses(row)
    coverage = json.loads((archive_data() / "catalogue-birth-coverage.json").read_bytes())
    d = coverage["boards"][board]["descriptorDownload"]
    packed = (archive_data() / d["file"]).read_bytes()
    assert digest(packed) == d["sha256"]
    desc = np.frombuffer(
        gzip.decompress(packed),
        dtype=np.dtype([tuple(v) for v in coverage["descriptorFields"]]),
    )[i]
    assert desc["source"] == source
    return {
        "board": board,
        "birth": {name: int(desc[name]) for name in desc.dtype.names},
        "ring": meta["registered_internal_rings"][int(row["ring_id"][0])],
        "new_source_comparisons": {name: int(row[name][0]) for name in row.dtype.names},
        "finite_entropy_inertia": float(a[0]),
        "finite_direct_inertia": float(b[0]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--lookup", nargs=2, metavar=("BOARD", "SOURCE"))
    args = parser.parse_args()
    if args.lookup:
        print(json.dumps(lookup(args.lookup[0], int(args.lookup[1])), indent=2))
    else:
        result = json.loads(json.dumps(run(args.write)))
        if args.verify:
            if result != json.loads(SUMMARY.read_bytes()):
                raise ValueError("Local guide register summary differs")
            print(
                "Verified every registered native birth, deterministic source-specific guide counts, and pooled inertia on both boards."
            )
        else:
            SUMMARY.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")

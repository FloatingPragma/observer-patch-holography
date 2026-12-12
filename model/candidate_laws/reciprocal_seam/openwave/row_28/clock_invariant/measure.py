"""Four independent local phase readers and a static optical consistency test."""

import argparse
import hashlib
from itertools import combinations, permutations
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...row_21.optical_distance import boundary, measure as ruler

HERE = Path(__file__).resolve().parent
RELEASE = "20261203-electric-seams-v1"
MANIFEST = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations/level1/manifest.json"
)
WINDOW = 40
DIVISIONS = 10**8
COUNTER = 10**9
THRESHOLD = 1000  # summed oriented impulse, in 1e-9 divisions


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def select(neighbors, chart):
    """Use only the one-tick training matrix and the incidence of the reports."""
    d = shortest_path(np.array(neighbors), directed=False, unweighted=True).astype(int)
    rim = []
    for col in chart.C.toarray().T:
        seams = np.flatnonzero(col)
        rim.append(set(chart.seam_a[seams]) | set(chart.seam_b[seams]))
    ranked = []
    for q in combinations(range(len(rim)), 4):
        if any(rim[a] & rim[b] for a, b in combinations(q, 2)):
            continue
        for a, b, c in permutations(q[1:]):
            if a > c:
                continue
            v = (q[0], a, b, c)
            least = min(
                4
                * (
                    d[i, v[(k + 2) % 4]] ** 2
                    - d[i, v[k - 1]] ** 2
                    - d[i, v[(k + 1) % 4]] ** 2
                )
                for k, i in enumerate(v)
            )
            ranked.append((-int(least), v))
    neg, q = min(ranked)
    assert q == (1, 9, 25, 12)
    return q, {
        "cycles": len(ranked),
        "ties": sum(n == neg for n, _ in ranked),
        "predicted_minimum": -neg,
        "predicted_returns": (2 * d[np.ix_(q, q)]).tolist(),
    }


def prepare_hand(chart, light, stepper, owners):
    """Commission one free line. The receiver uses signed measurements, not its eigenvalue."""
    k, matrix, area = light.operators(chart)
    lam, vectors = np.linalg.eigh(matrix.toarray())
    for j in range(len(lam) - 1, 0, -1):
        if min(abs(lam[j] - np.delete(lam, j))) < 1e-7:
            continue
        # Quantize the face coefficients before applying incidence. This
        # preserves the source-free electric divergence at every owner.
        mode = k @ vectors[:, j]
        potential = vectors[:, j] / np.sqrt(area) / mode[np.argmax(abs(mode))]
        hand = chart.C @ np.rint(2**40 * potential) / 2**40
        for host in range(chart.owners):
            _, seams, signs = chart.outward(host)
            assert signs @ hand[seams] == 0
        labels = []
        for host in owners:
            slots, seams, directions = chart.outward(host)
            at = np.argmax(abs(hand[seams]))
            labels.append((int(slots[at]), int(seams[at]), int(directions[at])))
        if min(abs(hand[s]) for _, s, _ in labels) < 1e-5:
            continue
        e, b = hand.copy(), np.zeros(chart.F)
        tables = {}
        for owner, (slot, seam, direction) in zip(owners, labels, strict=True):
            tables[owner] = {
                "slot": slot,
                "seam": seam,
                "outward_sign": direction,
                "signed_divisions": [],
            }
        for _ in range(WINDOW):
            for p in tables.values():
                p["signed_divisions"].append(
                    round(float(p["outward_sign"] * e[p["seam"]]) * DIVISIONS)
                )
            stepper.step(e, b)
        separations = []
        for p in tables.values():
            x = np.array(p["signed_divisions"])
            pairs = np.column_stack((x[:-1], x[1:]))
            sep = min(int(max(abs(a - b))) for a, b in combinations(pairs, 2))
            p["minimum_pair_separation"] = sep
            separations.append(sep)
        if min(separations) > 10:
            return hand, tables, j
    raise ValueError("No resolved autonomous clock line")


def decode_phase(series, pair):
    hits = [
        i
        for i in range(1, len(series))
        if max(abs(series[i - 1] - pair[0]), abs(series[i] - pair[1])) <= 2
    ]
    if len(hits) != 1:
        raise ValueError("Clock pair missing or aliased")
    return hits[0]


def replay(stepper, chart, hand, clock, panels, a, b, rec):
    """Repeat the actual drives with both signs of a freely oscillating hand."""
    e = np.column_stack((hand, hand, -hand, -hand))
    field = np.zeros((chart.F, 4))
    # Columns in each pair correspond to the reply enabled and silent arms.
    stop = rec["home_host_read"] if rec["home_host_read"] is not None else WINDOW - 1
    home = panels[a]["host"]
    p = clock[home]
    local = []
    for n in range(stop + 1):
        if n == rec["launch"]:
            field[a] += rec["sign"]
        if n == rec["reply_at"]:
            field[b, ::2] += rec["sign"]
        delta = (e[p["seam"], :2] - e[p["seam"], 2:]) * p["outward_sign"] / 2
        assert abs(delta[0] - delta[1]) < 1e-11
        local.append(round(float(delta[0]) * DIVISIONS))
        if n == stop:
            break
        for z, f in enumerate((a, b)):
            row = rec["outward_samples"][2 * n + z]
            assert row["stamp"] == n + 1 and row["face"] == f
            for port, bare in zip(
                panels[f]["ports"], row["outward_active_and_parked"], strict=True
            ):
                v = e[port["seam"]] * port["owner_outward_sign"]
                assert max(abs((v[:2] + v[2:]) / 2 - bare)) < 1e-11
        stepper.step(e, field)

    def stamp(n):
        pair = local[n - 1 : n + 1]
        index = decode_phase(p["signed_divisions"], pair)
        assert index == n
        return {"pair": pair, "index": index}

    start = stamp(rec["launch"])
    end = stamp(stop)
    return {
        "launch": start,
        "return_or_stop": end,
        "echo": rec["home_host_read"] is not None,
    }


def endpoint_gate(panel, f, rec, echo):
    """Area-free decoder on signed outward readings, after report delivery."""
    start = rec["reply_at"] if echo else rec["launch"]
    expected = rec["home_host_read"] if echo else rec["remote_host_read"]
    selected = []
    trigger = None
    ports = panel["ports"]
    for row in rec["outward_samples"]:
        if (
            row["face"] != f
            or row["stamp"] <= start
            or row["stamp"] + panel["latency"] >= WINDOW
        ):
            continue
        counts = []
        for active, parked in row["outward_active_and_parked"]:
            u = round(active * COUNTER)
            counts.append(u - round(parked * COUNTER) if echo else u)
        value = -rec["sign"] * sum(
            p["boundary_orientation"] * v for p, v in zip(ports, counts, strict=True)
        )
        selected.append(counts)
        if value >= THRESHOLD:
            trigger = row["stamp"] + panel["latency"]
            assert value - len(counts) > THRESHOLD
            break
        assert value + len(counts) < THRESHOLD
    assert trigger == expected
    return {
        "first_sample": start + 1,
        "signed_endpoint_rows": selected,
        "host_trigger": trigger,
    }


def controls():
    rates = [0.5, 1, 2, 3]
    out = []
    for r in (0, 1):
        # Radius one. Four radial directions make successive right angles.
        side = (
            math.sqrt(2) if not r else 2 * math.asinh(math.sinh(r) / math.sqrt(2)) / r
        )
        gap = 2**2 - 2 * side**2
        assert abs(gap) < 1e-12 if r == 0 else gap < 0
        out.append(
            {
                "H_times_radius": r,
                "side": round(side, 9),
                "diagonal": 2,
                "local_gaps": [round(x * x * gap, 9) or 0.0 for x in rates],
            }
        )
    assert all((8 * g) ** 2 > 2 * (4 * g) ** 2 for g in rates)
    assert 7**2 < 2 * 5**2
    return {
        "gains": rates,
        "optical_squares": out,
        "adverse_one_tick_gap": 7**2 - 2 * 5**2,
    }


def run(ldc, manifest):
    guide = json.loads((HERE.parent / "optical_area/readings.json").read_text())
    folder = ldc / "science/sphere_light"
    sources = {
        f: sha(folder / f) for f in ("chart.py", "light.py", "export_wiring.mjs")
    }
    assert sources == guide["source_sha256"]
    mounts = ruler.mounts
    archive = mounts.RER / mounts.archives.RUNS / f"level1-seed{mounts.SEED}.npz"
    level_hash = guide["level_release_manifest_sha256"]
    if manifest is not None:
        assert sha(manifest) == level_hash
        m = json.loads(manifest.read_text())
        assert m["release"] == RELEASE and m["files"]["level1/" + archive.name][
            "sha256"
        ] == sha(archive)
    assert sha(archive) == guide["archive_sha256"]
    sys.path.insert(0, str(folder))
    import chart as charts
    import light

    wiring = charts.load_wiring(
        subprocess.check_output(["node", str(folder / "export_wiring.mjs"), "1"])
    )
    for key, data in zip(
        ("peers", "back", "enrolled"), mounts.archives.archive(1), strict=True
    ):
        np.testing.assert_array_equal(wiring[key], data)
    with np.load(archive, allow_pickle=False) as data:
        routes = data["first_receipts"].astype(int)
    chart = charts.build(wiring)
    stepper = light.Stepper(chart)
    source = ruler.HERE / "readings.json"
    cal = json.loads(source.read_text())["face_distance_ruler"]
    q, selection = select(cal["observed_one_step_positive_pairs"], chart)
    panels = {}
    owners = []
    for f in q:
        owner = cal["owner_for_each_face"][f]
        owners.append(owner)
        ports = boundary.reporters(chart, owner, f, routes, False)
        panels[f] = {
            "host": owner,
            "ports": ports,
            "latency": max(len(p["relay_path"]) - 1 for p in ports),
        }
    hand, clocks, mode = prepare_hand(chart, light, stepper, owners)
    trials = []
    times = np.zeros((4, 4), dtype=int)
    for i, j in permutations(range(4), 2):
        a, b = q[i], q[j]
        far = 1 + panels[b]["latency"]
        cases = []
        for sign, wait, reply in (
            (1, 0, True),
            (1, far, True),
            (-1, 0, True),
            (1, 0, False),
        ):
            rec = boundary.trial(
                chart,
                stepper,
                panels,
                a,
                b,
                start=3,
                sign=sign,
                wait=wait,
                reply=reply,
                save=True,
            )
            assert rec["remote_host_read"] is not None
            case = {
                "sign": sign,
                "extra_remote_wait": wait,
                "reply_enabled": reply,
                "phase": replay(stepper, chart, hand, clocks, panels, a, b, rec),
                "far": endpoint_gate(panels[b], b, rec, False),
            }
            if reply:
                assert rec["reply_at"] == rec["remote_host_read"] + wait
                case["home"] = endpoint_gate(panels[a], a, rec, True)
            else:
                assert rec["home_host_read"] is None
                assert all(
                    x == y
                    for row in rec["outward_samples"]
                    for x, y in row["outward_active_and_parked"]
                )
            cases.append(case)

        def elapsed(case):
            p = case["phase"]
            return p["return_or_stop"]["index"] - p["launch"]["index"]

        fast, slow, reverse = map(elapsed, cases[:3])
        assert fast == reverse and slow - fast == far
        times[i, j] = 2 * fast - slow - 1 - panels[a]["latency"]
        trials.append(
            {
                "home": owners[i],
                "reflector": owners[j],
                "trials": cases,
                "raw_durations": [fast, slow, reverse],
                "corrected_echo": int(times[i, j]),
            }
        )
    assert times.tolist() == selection["predicted_returns"]
    margins = [
        int(
            times[k, (k + 2) % 4] ** 2
            - times[k, k - 1] ** 2
            - times[k, (k + 1) % 4] ** 2
        )
        for k in range(4)
    ]
    assert min(margins) == 32
    return {
        "release": RELEASE,
        "level": 1,
        "seed": mounts.SEED,
        "level_manifest_sha256": level_hash,
        "archive_sha256": sha(archive),
        "ldc_sources": sources,
        "neighbor_receipt_sha256": sha(source),
        "boundary_sha256": sha(Path(boundary.__file__)),
        "selection": selection,
        "faces": list(q),
        "home_owners": owners,
        "panels": panels,
        "hand_mode_index_ascending": mode,
        "hand_divisions_per_unit": DIVISIONS,
        "hand_calibrations": clocks,
        "outward_divisions_per_unit": COUNTER,
        "trigger_divisions": THRESHOLD,
        "records": trials,
        "corrected_returns": times.tolist(),
        "squared_margins": margins,
        "controls": controls(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ldc", type=Path, default=ruler.mounts.RER.parent / "large-defect-collider"
    )
    parser.add_argument("--level-manifest", type=Path, default=MANIFEST)
    parser.add_argument(
        "--archive-only",
        action="store_true",
        help="Use the checked-in run and previous manifest authentication",
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Replay requires assertions")
    receipt = run(
        args.ldc.resolve(), None if args.archive_only else args.level_manifest
    )
    out = HERE / "readings.json"
    data = json.dumps(receipt, indent=1) + "\n"
    if args.write:
        out.write_text(data)
    elif out.read_text() != data:
        raise SystemExit("Clock receipt differs")
    print(
        receipt["home_owners"], receipt["corrected_returns"], receipt["squared_margins"]
    )

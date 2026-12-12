"""Compare signed voltages against an independently specified pulse reader."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json

from model.candidate_laws.reciprocal_seam.openwave.row_20 import camera_shells as shell
from model.candidate_laws.reciprocal_seam.openwave.row_29 import camera_pulse as wave

HERE = Path(__file__).resolve().parent
OW = HERE.parents[1]
DIGEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
PINS = {
    "../runs/level202-r7904/manifest.json": DIGEST,
    "row_04/phase-aperture.json": "de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020",
    "row_20/camera-shells.json": "d1813bc680fe7af2ebe81680706ac44c5cc5e4b6301643e587372f210c17eb24",
    "row_29/camera-pulse.json": "b9cc3579ae0483e38aa7a84c6f722806bc5905efceb4c46d73e60a519ba6f25f",
    "row_27/quantum_transfer/spectroscopy.json": "ab3e8615101404e504dd4bd97eff82babc1bce529eecc99ac4756a536f644995",
}
GROUPS = (4, 8, 9, 13, 17)
A, S = 1557806150, 1557806151


def require(ok, message):
    if not ok:
        raise ValueError(message)


def inputs():
    for name, digest in PINS.items():
        data = (OW / name).read_bytes()
        require(sha256(data).hexdigest() == digest, name)
        yield json.loads(data)


def mean(xs):
    return sum(xs, Q(0)) / len(xs)


def bounds(low, high, digits=9):
    scale = 10**digits
    return [low * scale // 1, -(-high * scale // 1)]


def log_series(r):
    # For 1 <= r <= 2 bound the omitted positive tail by a geometric series.
    z = (r - 1) / (r + 1)
    require(0 <= z <= Q(1, 3), "log argument")
    lo = 2 * sum(z**j / j for j in range(1, 49, 2))
    return lo, lo + 2 * z**49 / (49 * (1 - z*z))


@lru_cache(None)
def transform(t, kind):
    require(t > 0, "nonpositive arrival")
    if kind == "inverse":
        return (-Q(1, t),) * 2
    require(kind == "log", "profile")
    power = t.bit_length() - 1
    base = log_series(Q(2))
    part = log_series(Q(t, 2**power))
    lo, hi = bounds(*(p + power*b for p, b in zip(part, base)), digits=20)
    return Q(lo, 10**20), Q(hi, 10**20)


def predict(times, volts, kind):
    if not all(times):
        return None
    xs = [tuple(map(mean, zip(*(transform(t, kind) for t in bank)))) for bank in times]
    a, b = xs[:2]
    den = (b[0] - a[1], b[1] - a[0])
    if den[0] <= 0 <= den[1]:
        return None
    out = []
    for x, y in zip(xs[2:], volts[2:]):
        ratios = [n/d for n in (x[0] - a[1], x[1] - a[0]) for d in den]
        residuals = [y - volts[0] - r*(volts[1] - volts[0]) for r in ratios]
        out.append(bounds(min(residuals), max(residuals)))
    return out


def controls(times):
    ok = True
    for kind, rival in (("inverse", "log"), ("log", "inverse")):
        # Midpoints of the 20-decimal log brackets. The control tolerance is 1 nanounit.
        values = [mean([mean(transform(t, kind)) for t in bank]) for bank in times]
        own, other = predict(times, values, kind), predict(times, values, rival)
        ok &= bool(own and other and all(-1 <= a <= b <= 1 for a, b in own)
                   and any(a > 1 or b < -1 for a, b in other))
    return ok


def inversion(records):
    # Largest two-point obstruction even with one interval of timing error per end.
    pairs = [(v-w, i, j, t, u) for i, t, v in records for j, u, w in records if t+2 < u]
    if not pairs or max(pairs)[0] <= 0:
        return None
    drop, i, j, t, u = max(pairs)
    return {"stations": [i, j], "times": [t, u], "half_drop_nano": bounds(drop/2, drop/2)}


def pulse_check(faces, launch, rows, pulse):
    """Integer scaled recurrence for the data, without any hop or voltage input."""
    gram = [Counter() for _ in faces]
    for pairs in wave.signed_incidence(faces).values():
        for i, a in pairs:
            for j, b in pairs:
                gram[i][j] += a*b
    require(all(gram[j][i] == g for i, row in enumerate(gram) for j, g in row.items()),
            "nonreciprocal response")
    floors = list(map(Q, pulse["absolute_contrast_thresholds"]))
    previous, current = [0]*len(faces), [-row[launch] for row in gram]
    observed = [[i, None, None, None, None, None] for i in range(len(faces))]
    for t in range(1, pulse["last_step"] + 1):
        denominator = 9**(t-1)
        for i, v in enumerate(current):
            if v and observed[i][1] is None:
                observed[i][1:3] = [t, str(Q(v, denominator))]
            for j, floor in enumerate(floors, 3):
                if observed[i][j] is None and abs(v)*floor.denominator >= denominator*floor.numerator:
                    observed[i][j] = t
        previous, current = current, [
            18*current[i] - sum(g*current[j] for j, g in row.items()) - 81*previous[i]
            for i, row in enumerate(gram)
        ]
    require(observed == rows, "signed first arrival mismatch")


def assignments(faces, launch, rows, column):
    points = {}
    for face, row in zip(faces, rows, strict=True):
        i, t = row[0], row[column]
        if i == launch or t is None:
            continue
        for site in face:
            points[site] = min(points.get(site, (t, i)), (t, i))
    # The two ends of the marked source contact constitute the central instrument.
    if points:
        points[A] = points[S] = (0, launch)
    return points


def cut(graph, points, t, refs):
    inside = {p for p, (r, _) in points.items() if r <= t}
    missing = set(graph) - points.keys()

    def size(region):
        return sum((p in region) != (q in region) for p, q in graph.edges)

    # For the one-station witness keep every compensator's side fixed.
    out, within = size(inside), size(inside | missing)
    frontier = {q for p in inside for q in graph[p]} & missing - set(refs)
    example = next(([p, size(inside | {p})] for p in sorted(frontier)
                    if size(inside | {p}) != out), None)
    return {"t": t, "unresolved_out": out, "unresolved_in": within, "one_in": example}


def profiles(graph, groups, points, voltage, refs):
    selected = [[p for p in group if p in points] for group in groups]
    times = [[points[p][0] for p in group] for group in selected]
    records = [(p, points[p][0], voltage[p]-voltage[S]) for group in selected for p in group]
    info = {"covered": len(points), "missing": len(graph) - len(points),
            "arrival_counts": [dict(sorted(Counter(map(str, ts)).items())) for ts in times],
            "strict_order_inversion": inversion(records),
            "cuts": [cut(graph, points, t, refs) for t in (2, 4, 6)],
            "resolved": False}
    if not all(times) or not controls(times):
        return info
    volts = [mean([voltage[p] - voltage[S] for p in group]) for group in selected]
    info.update(resolved=True, mean_nano=[bounds(v, v) for v in volts])
    for kind in ("inverse", "log"):
        result = predict(times, volts, kind)
        require(result == predict([[2*t for t in bank] for bank in times], volts, kind),
                "changing the common clock unit moved a held comparison")
        info[kind + "_residual_nano"] = result
    return info


def result():
    manifest, camera, header, pulse, clocks = inputs()
    require(manifest["release"] == "20261203-electric-seams-v1"
            and manifest["run"] == "level202-r7904"
            and all(doc["manifest_sha256"] == DIGEST for doc in (camera, pulse, clocks)),
            "wrong manifest")
    require(clocks["station_and_hand_contact"]["receiver"] == [A, S], "different hand")
    camera2, edges, faces, launch = wave.load_chart()
    gateway, stocks, source = shell.native_source(camera)
    require(camera == camera2 and gateway == pulse["source"]["gateway"] == header["source_gateway"]
            and source == A and launch == pulse["launch_face"], "source mismatch")
    graph, hops, boundary = shell.source_component(camera, 24, A)
    groups = [sorted(p for p in graph if hops[p] == h) for h in GROUPS]
    refs = sorted(p for p in graph if hops[p] == 18)
    require(boundary > 18 and len(refs) == 52 and refs == header["panels"][0]["reference_sites"]
            and set(refs).isdisjoint(faces[launch]), "reference overlaps launch")
    # For incidence C, K=C^t C is symmetric. Each magnetic response matrix
    # is a polynomial in K. The complete signed response therefore transposes.
    incidence = wave.signed_incidence(faces)
    require(set(incidence) <= set(edges) and all(len(r) <= 2 for r in incidence.values()),
            "wrong incidence")
    rows = pulse["receivers"]
    pulse_check(faces, launch, rows, pulse)
    require([r[0] for r in rows] == list(range(len(faces))), "face index mismatch")
    columns = [1, 3, 4, 5]
    panels = [assignments(faces, launch, rows, col) for col in columns]
    require(not assignments(faces, launch, [[r[0], None] for r in rows], 1), "quiet control")
    require(all(set(points) <= set(graph) for points in panels), "disconnected receiver")
    # The optical settings and all group memberships are now frozen.
    charge, _ = shell.prepare_portfolio(gateway, stocks, source, graph, refs)
    voltage = shell.grounded_potential(graph, A, charge)
    for item in header["panels"][0]["shells"]:
        bank = [voltage[p] for p in graph if hops[p] == item["hop"]]
        require(round(10**6 * mean(bank)) == item["mean"], "prior voltage mismatch")
    return {"release": manifest["release"], "inputs": PINS,
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "origin": [A, S], "hand_nanorad": clocks["hands"]["receiver"]["action_nanorad"],
            "groups": list(GROUPS), "sizes": list(map(len, groups)),
            "station_columns": ["group", "owner", "V_minus_S_nano", "first_time_and_face_per_floor"],
            "stations": [[h, p, bounds(voltage[p]-voltage[S], voltage[p]-voltage[S]),
                          [list(points[p]) if p in points else None for points in panels]]
                         for h, group in zip(GROUPS, groups) for p in group],
            "panels": {pulse["columns"][col]: profiles(graph, groups, points, voltage, refs)
                       for col, points in zip(columns, panels)}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    data = json.dumps(result(), ensure_ascii=False, indent=2) + "\n"
    if parser.parse_args().verify:
        require(data == (HERE / "receipt.json").read_text(), "receipt mismatch")
        print("Verified clock settings, source identity, voltages, held comparisons and cut controls.")
    else:
        print(data, end="")

"""Compare receipt entropy and reversible electric fields on separate readout axes."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import comb, fsum, log2
from pathlib import Path

import numpy as np

from ....electric import ElectricField


RELEASE = "20261203-electric-seams-v1"
PINS = {
    "level8": "9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce",
    "level10": "e2e8e20eb10c2821d274e064b26ed912feccdf463d6b462bfd74596d97568d3b",
    "level13": "33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45",
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}
LAW = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
RADIUS, STEPS, WIDTH = 10, 64, 16


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(raw):
    return sha256(raw).hexdigest()


def verified(path, signed):
    data = path.read_bytes()
    check(digest(data) == signed, f"Hash mismatch: {path}")
    return json.loads(data)


def entropy(hist):
    total = sum(hist)
    return fsum(-(n / total) * log2(n / total) for n in hist if n)


def marginal(N, K, drawn):
    denom = comb(N, drawn)
    parts = [comb(K, k) * comb(N - K, drawn - k) for k in range(drawn + 1)]
    check(sum(parts) == denom, "Ingress-conditioned one-symbol weights are not normalized")
    return parts, denom


def expectation(counts_by_slot, population):
    """Sample labels within each ingress slot, without replacement; average the chosen entropy reader."""
    total = sum(counts_by_slot)
    check(total < 10000, "Restrict the exact null to sparse late records")
    result = []
    for label in range(3):
        weights, denom = [1], 1
        for draws, counts in zip(counts_by_slot, population, strict=True):
            if draws == 0:
                continue
            one_slot, one_denom = marginal(sum(counts), counts[label], draws)
            combined = [0] * (len(weights) + draws)
            for i, w in enumerate(weights):
                for j, p in enumerate(one_slot):
                    combined[i + j] += w * p
            weights, denom = combined, denom * one_denom
        check(sum(weights) == denom, "Joint ingress mixture did not normalize")
        result.append(fsum(-(p / denom) * (m / total) * log2(m / total) for m, p in enumerate(weights) if m and p))
    return fsum(result)


def add_slots(rows):
    return [list(map(sum, zip(*group, strict=True))) for group in zip(*rows, strict=True)]


def entropy_pair(rows):
    pooled = [sum(col) for col in zip(*add_slots(rows), strict=True)]
    mean = fsum(entropy(list(map(sum, zip(*x, strict=True)))) for x in rows) / len(rows)
    return {"origin_receipts": sum(pooled), "load_counts": pooled,
            "pooled_bits_per_origin": round(entropy(pooled), 9), "mean_bits_per_version": round(mean, 9)}


def journal(archive, directory):
    summaries = json.loads((directory / "history.json").read_text())["runs"]
    by_run = {r: [] for r in PINS}
    source = directory / "history-counts.tsv.gz"
    with gzip.open(source, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            name, version, *labels = line.split()
            if name not in by_run:
                continue
            counts = list(map(int, labels))
            target = by_run[name]
            check(int(version) == len(target) and len(counts) == 12 and all(i >= 0 for i in counts)
                  and sum(counts) > 0, "Invalid productive journal row")
            target.append([counts[i:i+3] for i in range(0, 12, 3)])
    out = {}
    for run, rows in by_run.items():
        ref = summaries[run]
        native = verified(archive / run / "manifest.json", PINS[run])
        check(ref["manifest_sha256"] == PINS[run] and native["release"] == RELEASE
              and ref["first_readings"] == native["origin_count"]
              and len(rows) == native["last_exact_version"] + 1, "Wrong journal provenance")
        whole = add_slots(rows)
        check(list(map(sum, whole)) == ref["total_by_ingress"] and
              list(map(sum, zip(*whole, strict=True))) == ref["total_by_sharp_load"], "Histograms fail full-journal marginals")
        start = (len(rows) - WIDTH) // 2
        middle, late = rows[start:start+WIDTH], rows[-WIDTH:]
        result = {"manifest_sha256": PINS[run], "observer": ref["receiver"],
                  "middle": {"versions": [start, start+WIDTH-1], **entropy_pair(middle)},
                  "late": {"versions": [len(rows)-WIDTH, len(rows)-1], **entropy_pair(late)}, "seal": ref["seal"]}
        if ref["seal"] is not None:
            pooled = list(map(sum, add_slots(late)))
            result["late_frozen_label_control"] = {
                "pooled_bits_expectation": round(expectation(pooled, whole), 9),
                "within_version_bits_expectation": round(fsum(expectation(list(map(sum, x)), whole) for x in late) / WIDTH, 9),
            }
        out[run] = result
    return {"count_rows_sha256": digest(source.read_bytes()), "runs": out}


def rims(archive, run):
    folder = archive / run
    manifest = verified(folder / "manifest.json", PINS[run])
    files = manifest["files"]
    check(manifest["release"] == RELEASE and manifest["run"] == run
          and all(manifest[k] == digest((LAW / "coupled" / f).read_bytes()) for k, f in
                  [("electric_kernel_sha256", "electric_run.cpp"), ("native_kernel_sha256", "coupled_run.cpp")]),
          "Different preparation or producer")

    def entry(name):
        return files[f"{run}/material/{name}"]

    def evidence(name):
        return verified(folder / "material" / name, entry(name)["sha256"])

    geo = evidence("geometry.json")
    budget = evidence("electric-summary.json")
    check(budget["seed"] == manifest["seed"] and budget["release"] == RELEASE
          and budget["electric_sha256"] == entry("electric.i8")["sha256"]
          and all(entry(f)["sha256"] == value for f, value in budget["input_sha256"].items()),
          "Flux and material records have different provenance")
    n = manifest["owners"]
    center = geo.get("center_index", 0)

    def mapped(tag, dtype, shape):
        path = folder / "material" / tag
        check(path.stat().st_size == entry(tag)["bytes"] == np.dtype(dtype).itemsize * np.prod(shape), f"Wrong extent at {tag}")
        return np.memmap(path, mode="r", dtype=dtype, shape=shape)

    graph = mapped("neighbors.u32", "<u4", (n, 3))
    reverse = mapped("reverse.u8", "u1", (n, 3))
    rows = mapped("rows.u8", "u1", (n, 48))
    flux = mapped("electric.i8", "i1", (n, 8))
    if manifest["closure_certified"]:
        key = str
        core = None
    else:
        offsets = mapped("keys.u64", "<u8", (n,))
        core = mapped("core-mask.u8", "u1", (n,))
        key = lambda i: str(int(geo["address_base"]) + int(offsets[i]))

    region = {center}
    todo = deque([(center, 0)])
    while todo:
        owner, depth = todo.popleft()
        check(core is None or int(core[owner]) == 1, "Ball reaches the halo")
        if depth == RADIUS:
            continue
        for peer in map(int, graph[owner]):
            check(peer < n, "Unknown gateway")
            if peer not in region:
                region.add(peer)
                todo.append((peer, depth + 1))

    touched = set()

    def read(owner, slot):
        peer, back = int(graph[owner, slot]), int(reverse[owner, slot])
        check(peer < n and back < 3 and int(graph[peer, back]) == owner and int(reverse[peer, back]) == slot,
              "Endpoint labels disagree")
        check(core is None or int(core[peer]) == 1, "Receipt partner lies outside the core")
        touched.update((owner, peer))
        a, b = int(rows[owner, 4 + slot]), int(rows[peer, 4 + back])
        x, y = int(flux[owner, slot]), int(flux[peer, back])
        enrolled = (int(rows[owner, 7]) >> slot) & (int(rows[peer, 7]) >> back) & 1
        check(bool(enrolled) == (a >> 4 < 2) == (b >> 4 < 2), "Archive contradicts mutual enrollment")
        if enrolled:
            check(b == ((a & 240) | ((a & 12) >> 2) | ((a & 3) << 2)) and x != -128 and x == -y,
                  "The two facing readers disagree")
        else:
            check(x == y == -128, "An unenrolled rim carries a signed reading")
        return peer, back, x

    visits, hexagons = set(), []
    for owner in sorted(region):
        for slot in range(3):
            start = dart = (owner, slot)
            cycle, values = [], []
            while dart[0] in region and dart not in visits:
                visits.add(dart)
                cycle.append(dart[0])
                peer, back, value = read(*dart)
                values.append(value)
                dart = peer, (back + 1) % 3
            if cycle and dart == start:
                check(len(cycle) in (5, 6) and len(cycle) == len(set(cycle)), "Native rim is not a simple face")
                if len(cycle) == 6 and -128 not in values:
                    hexagons.append((tuple(cycle), {tuple(sorted((u, v))): value if u < v else -value
                                                      for (u, v), value in zip(sides(cycle), values, strict=True)}, sum(values)))
    pairs = []
    for a, b in combinations(hexagons, 2):
        if len(set(a[1]) & set(b[1])) == 1:
            pairs.append((a, b))
    matched = [tuple(sorted((a, b), key=lambda x: -x[2])) for a, b in pairs if sorted((a[2], b[2])) == [0, 3]]
    archive_rows = b"".join(rows[i].tobytes() + flux[i].tobytes() + graph[i].tobytes() + reverse[i].tobytes() for i in sorted(touched))
    result = {"manifest_sha256": PINS[run], "center": key(center), "owners_in_ball": len(region),
              "sampled_native_rows_sha256": digest(archive_rows), "sampled_native_rows": len(touched),
              "fully_enrolled_hexagons": len(hexagons), "adjacent_pairs": len(pairs),
              "initial_curls_3_and_0_pairs": len(matched)}
    if matched:
        a, b = matched[0]
        initial = a[1] | b[1]
        check(all(a[1][edge] == b[1][edge] for edge in a[1].keys() & b[1].keys()), "Shared rim overrides a different record")
        result["first_matching_pair"] = {"rim_owners": [[key(i) for i in part[0]] for part in (a, b)],
                                         **evolve(initial, (a[0], b[0]), key)}
    return result


def sides(cycle):
    return zip(cycle, cycle[1:] + cycle[:1], strict=True)


def evolve(initial, faces, key):
    edges = sorted(initial)
    h = Q(1, 3)
    matrix = [[int(edge in set(sides(face))) - int(edge[::-1] in set(sides(face))) for edge in edges] for face in faces]

    def curl(E):
        return [sum(x * v for x, v in zip(row, E, strict=True)) for row in matrix]

    def change(B):
        return [sum(x * v for x, v in zip(col, B, strict=True)) for col in zip(*matrix, strict=True)]

    gram = [curl(change(unit)) for unit in ([1, 0], [0, 1])]
    check(gram == [[6, -1], [-1, 6]], "Rims lack reciprocal common-seam orientation")
    E = [Q(initial[edge]) for edge in edges]
    check(curl(E) == [3, 0], "Changed detector preparation")
    B = [Q(0), Q(0)]
    plus = change([1, 1])
    A = [Q(18, 35), Q(3, 35)]
    dc = [e - v for e, v in zip(E, change(A), strict=True)]
    changed = [e + v for e, v in zip(E, plus, strict=True)]
    baseline = ElectricField(edges, dict(zip(edges, E, strict=True)), faces=faces)
    parked = ElectricField(edges, dict(zip(edges, dc, strict=True)), faces=faces)
    enriched = ElectricField(edges, dict(zip(edges, changed, strict=True)), faces=faces)
    divergence = baseline.divergence()
    shared = next(edge for i, edge in enumerate(edges) if matrix[0][i] * matrix[1][i] == -1)
    side = next(edge for i, edge in enumerate(edges) if matrix[0][i] and not matrix[1][i])

    def invariant(E, B):
        return (sum(e * e for e in E) + sum(b * b for b in B)
                - h * sum(b * c for b, c in zip(B, curl(E), strict=True))) / 2

    energy = invariant(E, B)
    check(invariant(changed, B) - energy == 8, "Symmetric exact field invariant shift differs")
    b2 = B.copy()
    face_words, frames, separation = [], [], 0
    for j in range(STEPS + 1):
        observed = [baseline.read(*edge) for edge in edges]
        revised = [enriched.read(*edge) for edge in edges]
        check(E == observed and all(-e == baseline.read(*edge[::-1]) for edge, e in zip(edges, E, strict=True)),
              "Native electric and algebraic replay disagree")
        check(all(f.divergence() == divergence for f in (baseline, parked, enriched)), "Closed circulation changed a charge")
        check([parked.read(*edge) for edge in edges] == dc and enriched.read(*shared) == baseline.read(*shared)
              and invariant(E, B) == energy and invariant(revised, b2) == energy + 8,
              "Control branches do not preserve the intended records")
        separation += int(enriched.read(*side) != baseline.read(*side))
        cov = curl(observed)
        face_words.append(cov)
        frames.append(observed)
        if j == STEPS:
            break
        B = [b - h * c for b, c in zip(B, cov, strict=True)]
        b2 = [b - h * c for b, c in zip(b2, curl(revised), strict=True)]
        E = [e + h * v for e, v in zip(E, change(B), strict=True)]
        for f in (baseline, parked, enriched):
            f.step(h)
    check(face_words[1] == [1, Q(1, 3)], "Predicted first induced rim sum differs")
    for sign, rate in ((1, Q(13, 9)), (-1, Q(11, 9))):
        mode = [a + sign * b for a,b in face_words]
        check(all(mode[j+2] == rate * mode[j+1] - mode[j] for j in range(STEPS-1)), "Held face recurrence differs")
    for observed in reversed(frames[:-1]):
        baseline.step(h, inverse=True)
        check(observed == [baseline.read(*edge) for edge in edges], "Inverse trace fails")
    return {"common_seam": [key(i) for i in shared], "side_control_seam": [key(i) for i in side],
            "same_common_seam_frames_with_shifted_symmetric_mode": STEPS+1,
            "side_seam_frames_resolving_symmetric_mode": separation,
            "quadratic_invariant_shift_not_a_work_calibration": "8", "archive_initialized_quadratic_invariant": str(energy),
            "curl_channel_share_of_archive_initialized_quadratic_invariant": str(Q(27, 35) / energy),
            "rim_readings_first_four_pairs": [[str(v) for v in row] for row in face_words[:4]],
            "rim_readings_all_frames_sha256": digest(json.dumps([[str(v) for v in row] for row in face_words]).encode()),
            "independent_native_field_steps_and_reverse_checks": STEPS}


def audit(archive, history):
    receiver = journal(archive, history)
    native = {run: rims(archive, run) for run in PINS if run != "level202-r7904"}
    a, b = (native[run]["first_matching_pair"] for run in ("level13", "level202-r3000"))
    check(a["rim_readings_all_frames_sha256"] == b["rim_readings_all_frames_sha256"],
          "Equal two-rim preparations do not have equal recorded dynamics")
    return {"release": RELEASE, "reported_label_entropy": receiver, "bounded_electric_rim_panels": native,
            "scope": "Observer journals and added reversible instruments on archived terminal preparations. No proper time, heat, physical temperature or plasma inference."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("history", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(audit(args.archive, args.history), indent=2, sort_keys=True) + "\n"
    if args.verify:
        check(output == (HERE / "receipt.json").read_text(), "Thermal transfer receipt differs")
        print("Verified complete-receiver entropy windows and bounded exact two-rim comparisons")
    else:
        print(output, end="")

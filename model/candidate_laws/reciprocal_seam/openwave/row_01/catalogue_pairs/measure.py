"""Reconstruct a signed difference from the published Level 202 seam openings."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import struct

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RUN = "level202-r7904"
SEED = 2026120202
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
PAIRS = "125d56dee6c3216d0021f3caac308724f509a2ec427c44f0d078a1df7d0c994b"
MASK = 2**64 - 1


def check(ok, label):
    if not ok:
        raise ValueError(label)


def inputs():
    def read(path, digest):
        raw = (LAW / path).read_bytes()
        check(sha256(raw).hexdigest() == digest, path)
        return json.loads(raw) if path.endswith(".json") else None

    registry = read(
        "runs/manifest.json", "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    run = read(f"runs/{RUN}/manifest.json", MANIFEST)
    read("coupled/coupled_run.cpp", run["native_kernel_sha256"])
    read("coupled/electric_run.cpp", run["electric_kernel_sha256"])
    summary = RUN + "/material/electric-summary.json"
    sharp = read("runs/" + summary, run["files"][summary]["sha256"])
    folder = "particles/observer_census/free_field/"
    spectrum = read(
        folder + "spectrum.json", "d8097759aa1bf483fa4456f5a8fd7c0c9b46be77003e043309cfbe10d97dc6e4"
    )
    check(all(m["release"] == RELEASE for m in (registry, run, sharp, spectrum)), "release")
    check(run["run"] == spectrum["run"] == RUN and spectrum["manifest_sha256"] == MANIFEST, "run")
    check(run["seed"] == sharp["seed"] == SEED and sharp["shot"] == 0, "draw")
    check(spectrum["pairs_sha256"] == PAIRS, "pair register")
    return read(folder + "pairs.json", PAIRS)


def mix(x):
    x &= MASK
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
    return x ^ (x >> 31)


def load(owner):
    """coupled_run.cpp choice(seed, owner, 1, 7), before the electrical draw."""
    stream = 1
    while True:
        word = mix(SEED ^ mix(owner + 0x9E3779B97F4A7C15) ^ mix(stream + 0xD1B54A32D192ED03))
        if word >= 2**64 % 7:
            return (0, 1, 1, 1, 1, 1, 2)[word % 7]
        stream += 4096


def select(rows):
    """Return the two strict seam indices in vacancy coefficient order (+1, -1)."""
    chosen = {}
    owners = set()
    for row in sorted(rows, key=lambda r: r[:2]):
        terms = []
        for i, edge in enumerate(row[8]):
            if edge[8]:
                left, right = load(edge[0]), load(edge[3])
                check(sorted((left, right)) == [0, 2], "strict loads")
                terms.append((edge[7] * (1 - left), i))
        if not terms or sum(k for k, i in terms):
            continue
        terms.sort(reverse=True)
        check([k for k, i in terms] == [1, -1], "balanced shape")
        for _, i in terms:
            edge = row[8][i]
            ends = {edge[0], edge[3]}
            check(len(ends) == 2 and owners.isdisjoint(ends), "repeated strict endpoint")
            owners.update(ends)
        chosen[tuple(row[:2])] = tuple(i for k, i in terms)
    return chosen


def orient(edge):
    a, b = edge[0], edge[3]
    return (a, b) if load(a) == 0 else (b, a)


def ticket(vacancy, double, shot=0):
    """Reproduce electric_run.cpp's product label without a charge lookup."""
    pair = sorted((vacancy, double))
    raw = b"reciprocal-seam-electric\0" + struct.pack("<4Q", SEED, shot, *pair)
    return 4 if (sha256(raw).digest()[0] & 1) ^ (vacancy > double) else 5


def opening(row, indices):
    edges = row[8]
    check(all(e[8] or not e[6] for e in edges), "quiet write")
    score = sum(e[6] * e[7] for e in edges)
    readings = tuple(edges[i][6] * (1 - load(edges[i][0])) for i in indices)
    check(score == row[6] == readings[0] - readings[1], "projection")
    return score, readings


def controls(assignments, gap, anchor):
    upper, lower = anchor[4], anchor[5]
    mean, half = Fraction(upper + lower, 2), Fraction(abs(gap), 2)
    alternatives = {
        "equal": (mean, mean),
        "half_gap": (mean - Fraction(gap, 4), mean + Fraction(gap, 4)),
        "reverse": (lower, upper),
        "common_shift": (upper + half, lower + half),
    }
    result = {}
    for name, shares in alternatives.items():
        misses = [0, 0, 0]
        for a, b in assignments:
            x, y = shares[a - 4], shares[b - 4]
            p, q = anchor[a], anchor[b]
            misses[0] += x - y != p - q
            misses[1] += (x != p) + (y != q)
            misses[2] += x + y != p + q
        result[name] = dict(
            shares=list(map(str, shares)), scores=misses[0], individual=misses[1], sums=misses[2]
        )
    return result


def measure(rows):
    chosen = select(rows)
    table = {tuple(row[:2]): row for row in rows}
    check(len(table) == len(rows), "duplicate face pair")
    ends = {k: [orient(table[k][8][i]) for i in ids] for k, ids in chosen.items()}
    draws = {k: tuple(ticket(*edge) for edge in pair) for k, pair in ends.items()}
    ref = next(k for k, (a, b) in draws.items() if a != b)
    a, b = draws[ref]
    score, (plus, _) = opening(table[ref], chosen[ref])
    gap = score * (a - b)
    # Only the separate absolute test uses this single + side opening.
    anchor = {a: plus, b: plus - score}
    records = []
    counts = Counter()
    for k, (a, b) in draws.items():
        expected = gap * (a - b)
        score, readings = opening(table[k], chosen[k])
        check(expected == score, "gap prediction")
        check(readings == (anchor[a], anchor[b]), "individual prediction")
        if k != ref:
            counts[score] += 1
        # The replay column lists one local witness per score, not extra archive data.
        witnesses = dict(table[k][7])
        check(set(witnesses) == {gap * (x - y) for x, y in product((4, 5), repeat=2)}, "support")
        for value, shot in witnesses.items():
            x, y = (ticket(*edge, shot=shot) for edge in ends[k])
            check(value == gap * (x - y), "replay witness")
        records.append([*k, *ends[k][0], *ends[k][1], a, b, *readings, expected, score])
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=MANIFEST,
        pairs_sha256=PAIRS,
        seed=SEED,
        shot=0,
        scanned=len(rows),
        selected=len(records),
        unit="e/3",
        calibration=list(ref),
        gap=gap,
        anchored=[anchor[4], anchor[5]],
        held_scores={str(key): counts[key] for key in sorted(counts)},
        held_individual=2 * sum(counts.values()),
        control_mismatches_all=controls(draws.values(), gap, anchor),
        columns=[
            "face_a",
            "face_b",
            "vacancy_plus",
            "double_plus",
            "vacancy_minus",
            "double_minus",
            "product_plus",
            "product_minus",
            "opening_plus",
            "opening_minus",
            "predicted_difference",
            "computed_difference",
        ],
        records=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate receipt.json")
    args = parser.parse_args()
    result = measure(inputs())
    path = HERE / "receipt.json"
    if args.write:
        lines = ",\n    ".join(json.dumps(record) for record in result.pop("records"))
        body = json.dumps(result, indent=2)[:-2]
        path.write_text(body + ',\n  "records": [\n    ' + lines + "\n  ]\n}\n")
    else:
        check(result == json.loads(path.read_text()), "receipt")
    print("Balanced pairs", result["selected"], "held differences", result["held_scores"])

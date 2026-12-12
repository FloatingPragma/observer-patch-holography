"""Offline replay of the exchange bound and the disclosed-charge path counts.

The inputs are receipts. This check uses their residual norms, certified path
prices and placement minima. See README.md for the underlying numerical tests.
"""
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
EPS = F(1, 1_000_000)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load(name):
    return json.loads((DATA / (name + ".json")).read_bytes())


def assignments(charge):
    # Three weak positions and the group with the minority weak charge.
    for a, b, c, minority in product(range(3), repeat=4):
        q = [1] * 9 + [-3 * charge]
        for group, slot in enumerate((a, b, c)):
            q[3 * group + slot] = -3 * (charge if group == minority else 1 - charge)
        yield tuple(q)


def gap(words, sites, norms, floor, released, record):
    loss = F(0)
    for q in words:
        degree = 0
        for a, b in combinations(range(9), 2):
            if q[a] == q[b]:
                continue
            swapped = list(q)
            swapped[a], swapped[b] = q[b], q[a]
            if tuple(swapped) in words:
                degree += 1
                loss += norms[frozenset((sites[a], sites[b]))] * (q[a] - q[b]) ** 2
        require(degree == 8, "Unexpected exchange degree")
    deficit = loss / (18 * 81)
    require(0 < deficit < EPS, "Insufficient exchange score")
    # Match the outward rounding of the two square roots in the receipt.
    scale = 10**12
    lo = F(isqrt((floor * (1 - EPS / 3) * scale**2) // 1), scale)
    hi = F(isqrt((4 * EPS * scale**2) // 1) + 1, scale)
    require(lo > hi, "Lower bound needs a positive root difference")
    bound = (lo - hi) ** 2
    require(bound > released, "No separation margin")
    for key, value in (("deficit_upper", deficit),
                       ("original_work", released),
                       ("uniform_disconnected_floor", floor),
                       ("disconnected_at_common_threshold", bound),
                       ("margin", bound - released)):
        require(F(record[key]["value"]) == value, f"Changed {key}")
    rival = record["rival"]
    require(F(rival["work"]["value"]) < released and
            F(rival["score_upper"]["value"]) < 8 - EPS, "Rival no longer separated")
    return 8 - deficit, bound - released


def connected(nodes, edges):
    nodes = set(nodes)
    seen = {min(nodes)}
    while True:
        more = {y for x, y in edges if x in seen and y in nodes} - seen
        if not more:
            return seen == nodes
        seen.update(more)


def check_exit(row, mode, sites, edges):
    arm = row[mode]
    slots = sites.copy()
    steps = arm["steps"]
    require(steps and arm["fate"] in {"zero", "no_overdraft", "wait_four"},
            "Missing disconnection route")
    if arm["fate"] != "zero":
        require(len(arm["upper"]) == len(steps) and all(F(u) <= 0 for u in arm["upper"]),
                "Positive or unpriced peak")
    if arm["fate"] == "wait_four":
        require(arm["waits"] == [0, 4], "Wrong wait on delayed path")
    for x, y in steps:
        require((x, y) in edges, "Unenrolled exchange")
        if mode == "pinned":
            require(sites[-1] not in (x, y), "Probe moved")
        if arm["fate"] == "zero":
            charges = dict(zip(slots, row["q"]))
            require(charges.get(x, 0) == charges.get(y, 0), "Unequal charge swap")
        slots = [y if i == x else x if i == y else i for i in slots]
    require(slots == arm["final"] and not connected(slots[:9], edges),
            "Recorded path fails to disconnect the nine")


def blocked(data, mode, edges):
    counts = Counter()
    for i, row in enumerate(data["rows"]):
        arm = row[mode]
        fate = arm["fate"]
        counts[fate] += 1
        if fate == "barrier":
            require(F(arm["low"]) > EPS, "First move under budget")
        elif fate == "reversal_only":
            cycle = data["closed_pair"]
            require(i == 47 and arm["first"] == cycle["first"] == [9, 37],
                    "Reversal exception changed")
            budget = F(cycle["residual_radius"]) ** 2 / 18
            require(budget > EPS + F(data["residual_radius"]) ** 2 / 18 and
                    F(cycle["entry_lower"]) + F(cycle["other_first_lower"]) > budget and
                    min(F(x[key]) for x in cycle["nonreturn_exits"]
                        for key in ("increment_lower", "total_lower")) > budget,
                    "Reversal bound insufficient")
        else:
            check_exit(row, mode, data["sites"], edges)
    tally = counts["barrier"] + counts["reversal_only"]
    require(data["summary"][mode] == {"counts": counts, "blocked": tally},
            "Path counts disagree")
    return tally


def main():
    base = load("release")
    score = load("contrast")
    sharp = load("breakup")
    for path, local in (("uniform_release/readings.json", "release"),
                        ("uniform_release/feedback.json", "feedback"),
                        ("contrast_floor/readings.json", "contrast")):
        require(sha256((DATA / (local + ".json")).read_bytes()).hexdigest()
                == sharp["inputs"][path], f"Wrong input for {path}")
    require(F(sharp["allowance"]) == EPS and F(score["common_score_threshold"]) == 8 - EPS,
            "Threshold changed")
    edges = {(a, b) for x, y in sharp["edges"] for a, b in ((x, y), (y, x))}
    norms = {frozenset(map(int, pair.split(","))): F(d["unit_squared_norm"])
             for pair, d in score["comparisons"].items()}
    require(len(edges) == 210 and len(norms) == 45, "Incomplete wiring or detector")
    for charge, name in enumerate(("neutral", "positive")):
        floor = load(name)
        for key in ("release", "level1_manifest_sha256"):
            require(base[key] == score[key] == sharp[key] == floor[key], "Different runs")
        minimum = F((floor if charge else floor["equal"])["minimum_work"])
        release = base["outcomes"][3 * charge]
        data = sharp[name]
        sites = data["sites"]
        words = set(assignments(charge))
        require(release["layout"] == sites and connected(sites[:9], edges) and
                release["released_work"] == data["release"] and
                len(data["rows"]) == 81 and {tuple(r["q"]) for r in data["rows"]} == words,
                "Mismatched preparation or missing charge record")
        score_min, margin = gap(words, sites, norms, minimum, F(data["release"]), score[name])
        counts = [blocked(data, m, edges) for m in ("pinned", "mobile")]
        require(counts == ([0, 0] if charge else [11, 6]), "Unexpected protection counts")
        print(f"{name}: S >= {(score_min * 10**10 // 1) / 10**10:.10f}, gap > "
              f"{(margin * 10**8 // 1) / 10**8:.8f}, blocked (fixed/mobile) "
              f"{counts[0]}/81 and {counts[1]}/81")


if __name__ == "__main__":
    main()

"""Small read-only author replay of the two-visit common meter. Python standard library."""

import argparse
import gzip
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
CODES = range(8)
LOADS = ("00", "10", "01", "11")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def star(matrix):
    return [[v.conjugate() for v in row] for row in zip(*matrix, strict=True)]


def mul(a, b):
    return [[dot(row, col) for col in zip(*b, strict=True)] for row in a]


def scaled_sum(*terms):
    return [[sum(c * m[i][j] for c, m in terms) for j in range(3)] for i in range(3)]


def trace(m):
    return sum(m[i][i] for i in range(3)).real


def projector(v):
    return [[x * y.conjugate() for y in v] for x in v]


def rotation(v, w, theta):
    cross = [
        v[(i + 1) % 3] * w[(i + 2) % 3] - v[(i + 2) % 3] * w[(i + 1) % 3]
        for i in range(3)
    ]
    axis = [
        -theta * (math.sqrt(2) * (a + b) / 4 + c / 4)
        for a, b, c in zip(v, w, cross, strict=True)
    ]
    angle = math.sqrt(dot(axis, axis))
    x, y, z = [a / angle for a in axis]
    hat = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
    eye = [[int(i == j) for j in range(3)] for i in range(3)]
    return scaled_sum(
        (1, eye), (math.sin(angle), hat), (1 - math.cos(angle), mul(hat, hat))
    )


def deliveries(d, c, spin, arm):
    aa, bb = [(1 + trace(mul(a, a))) / 2 for a in (d, c)]
    cross_terms = scaled_sum((1, mul(d, c)), (1, mul(c, d)))
    for code in CODES:
        a, b, s = (code >> 2) & 1, (code >> 1) & 1, code & 1
        p = (aa if a else 1 - aa) * (bb if b else 1 - bb)
        out = scaled_sum((0.25, d), (0.25, c), ((2 * s - 1) / 4, cross_terms))
        if arm == "fresh_delivery":
            out = scaled_sum((trace(out), c))
        if a + b > 2 * s and arm != "parked_turn":
            out = mul(mul(spin, out), star(spin))
        yield scaled_sum((p, out))


def terminal(donors, cold, spins, effects, arm):
    laws = [0.0, 0.0, 0.0]
    for first in deliveries(donors[0], cold, spins[0], arm):
        p = trace(first)
        if p <= 1e-13:
            continue
        for last in deliveries(donors[1], scaled_sum((1 / p, first)), spins[1], arm):
            for i, effect in enumerate(effects):
                laws[i] += p * trace(mul(effect, last))
    if abs(sum(laws) - 1) > 1e-10 or min(laws) < -1e-11:
        raise ValueError("terminal law lost probability")
    return dot(laws, [0, 1, 2])


def read_table(table, shots):
    if len(table) != 8 or any(
        len(row) != 8 or any(len(b) != 3 for b in row) for row in table
    ):
        raise ValueError("incomplete booked words")
    levels = [sum(table[i][j][k] for i in CODES for j in CODES) for k in range(3)]
    if (
        any(type(n) is not int or n < 0 for row in table for cell in row for n in cell)
        or sum(levels) != shots
    ):
        raise ValueError("lost or invalid original launches")
    return dot(levels, [0, 1, 2]) / shots


def check(payload, raw):
    n, sources = payload["shots"], payload["ports"]
    delta = 2 * math.sqrt(math.log(2 * (192 + 24) / 0.01) / (2 * n))
    counts = json.loads(gzip.decompress(raw))
    if counts["seeds"] != [725201, 725202] or len(counts["labs"]) != 2:
        raise ValueError("wrong laboratory banks")
    rows = []
    for lab in counts["labs"]:
        resolved = 0
        for k, s in sources.items():
            axes = [
                [complex(*z) for z in v] for v in s["level_vectors_cold_axial_upper"]
            ]
            live = projector([complex(*z) for z in s["raw"]])
            effects = [projector(v) for v in axes]
            cold = effects[0]
            for order in ("forward", "reverse"):
                path = s["path"] if order == "forward" else s["path"][::-1]
                xyz = payload["coordinates"][s["sector"]]
                spins = [
                    rotation(xyz[a], xyz[path[1]], payload["theta"])
                    for a in (path[0], path[2])
                ]
                for arm in ("native", "fresh_delivery", "parked_turn"):
                    values, exact = {}, {}
                    for load in LOADS:
                        bits = load if order == "forward" else load[::-1]
                        donors = [live if bit == "1" else cold for bit in bits]
                        exact[load] = terminal(donors, cold, spins, effects, arm)
                        values[load] = read_table(lab[k][order][arm][load], n)
                        if abs(values[load] - exact[load]) > delta:
                            raise ValueError(
                                "terminal mean contradicts the booked service"
                            )

                    def connected(d):
                        return d["11"] - d["10"] - d["01"] + d["00"]

                    if arm == "parked_turn" and abs(connected(exact)) > 1e-10:
                        raise ValueError(
                            "parked fair swaps violate the additive control"
                        )
                    if arm == "native":
                        signal = connected(values)
                        resolved += abs(signal) > 4 * delta
                        if k == "4" and order == "reverse":
                            rows.append(round(signal, 8))
        if resolved != 6:
            raise ValueError("native connected-response census differs")
    return {
        "native_resolved_per_lab": [6, 6],
        "port_4_reverse_rungs": rows,
        "simultaneous_connected_halfwidth": round(4 * delta, 9),
    }


def balance(bank_bytes):
    data = json.loads(gzip.decompress(bank_bytes))
    n = 2**20
    loads = {str(a) + str(b) for a in range(3) for b in range(3)} | {"0L", "L0", "LL"}
    if (
        data["shape"] != [8, 8, 3, 3, 3]
        or data["seeds"] != [725211, 725212]
        or len(data["labs"]) != 2
    ):
        raise ValueError("wrong residual-stock register")
    factor = math.sqrt(math.log(2 * (2 * 4 * 2 * 2 * len(loads) * 2) / 0.01) / (2 * n))
    port4 = []
    sharp_histories = 0
    for lab in data["labs"]:
        if set(lab) != {"1", "2", "4", "10"}:
            raise ValueError("source coverage")
        both = {}
        for port, routes in lab.items():
            for direction in ("forward", "reverse"):
                for arm in ("native", "parked_turn"):
                    records = routes[direction + "/" + arm]
                    if set(records) != loads:
                        raise ValueError("missing capacity standard")
                    for load, bins in records.items():
                        count = receiving = total = 0
                        seen = set()
                        nominal = sum(1 if k == "L" else int(k) for k in load)
                        for index, frequency in bins:
                            if (
                                type(index) is not int
                                or index in seen
                                or not 0 <= index < 8 * 8 * 27
                                or type(frequency) is not int
                                or frequency <= 0
                            ):
                                raise ValueError("invalid sparse original-start count")
                            seen.add(index)
                            c = index // 3 % 3
                            triple = index // 9 % 3 + c + index % 3
                            if arm == "parked_turn" and "L" not in load:
                                if triple != nominal:
                                    raise ValueError(
                                        "sharp known load lost total energy"
                                    )
                                sharp_histories += frequency
                            count += frequency
                            receiving += c * frequency
                            total += triple * frequency
                        if count != n:
                            raise ValueError("missing residual read")
                        if arm == "parked_turn":
                            a, b = [
                                1 if k == "L" else int(k)
                                for k in (
                                    load if direction == "forward" else load[::-1]
                                )
                            ]
                            if (
                                abs(receiving / n - a / 4 - b / 2) > 2 * factor
                                or abs(total / n - nominal) > 6 * factor
                            ):
                                raise ValueError(
                                    "capacity by order or three-dial balance changed"
                                )
                        if port == "4" and arm == "native" and load == "LL":
                            excess = total / n - nominal
                            if excess <= 6 * factor:
                                raise ValueError("native total excess unresolved")
                            both[direction] = excess
        port4.append({k: round(v, 8) for k, v in both.items()})
    return {
        "parked_two_rung_standards_chronological": [0.5, 0.75, 1.0],
        "exactly_balanced_sharp_parked_starts": sharp_histories,
        "native_port4_total_excess": port4,
        "two_stage_total_99_halfwidth": round(6 * factor, 9),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", type=Path, default=HERE / "COUNTS.json.gz")
    p.add_argument(
        "--balance-counts", type=Path, default=HERE / "BALANCE_COUNTS.json.gz"
    )
    args = p.parse_args()
    result = check(
        json.loads((HERE / "INPUTS.json").read_bytes()), args.counts.read_bytes()
    )
    result.update(balance(args.balance_counts.read_bytes()))
    print(json.dumps(result, indent=2))

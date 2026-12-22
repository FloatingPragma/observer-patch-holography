"""Independent six-bin angular and signed loop checks on original observer tables."""

import copy
from fractions import Fraction
import gzip
from itertools import product
import json
from math import cos, dist, log, pi, sin, sqrt
from pathlib import Path


OW = Path(__file__).resolve().parents[2]
ANG = OW / "row_06/transverse_doublet"
LOOP = OW / "row_07/native_loop"


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def quaternion_product(a, b):
    x, y = a[1:], b[1:]
    return (
        a[0] * b[0] - dot(x, y),
        *(a[0] * s + b[0] * r + t for r, s, t in zip(x, y, cross(x, y), strict=True)),
    )


def geometry(meta, stock):
    h = stock["axis"]
    physical = meta["coordinates"]
    center = stock["site"]
    order = sorted(range(12), key=lambda j: dist(physical[center], physical[j]))
    nbr = order[1:6]
    assert dist(physical[center], physical[nbr[-1]]) < dist(
        physical[center], physical[order[6]]
    )
    edges = [e for j in nbr for e in ((center, j), (j, center))]
    assert set(edges) == set(
        map(
            tuple,
            meta["analytic"][next(k for k, v in meta["stocks"].items() if v == stock)][
                "edge_order"
            ],
        )
    )
    coords = (
        physical
        if stock["sector"] == 0
        else [
            [x if abs(x) < 1.5 else x / abs(x) * (1 - sqrt(5)) / 2 for x in row]
            for row in physical
        ]
    )
    v = []
    for i, j in edges:
        a, b = coords[i], coords[j]
        # Inverse of the occupied turn sends the fixed zero-axis to its incident effect.
        vector = [
            pi / 20 * (sqrt(2) * (x + y) + z)
            for x, y, z in zip(a, b, cross(a, b), strict=True)
        ]
        angle = sqrt(dot(vector, vector))
        q = (cos(angle / 2), *(sin(angle / 2) * x / angle for x in vector))
        transformed = quaternion_product(
            quaternion_product(q, (0, *h)), (q[0], *(-x for x in q[1:]))
        )[1:]
        v.append(
            [x - dot(transformed, h) * s for x, s in zip(transformed, h, strict=True)]
        )
    trace = sum(dot(x, x) for x in v) / 10
    trace_sq = sum(dot(x, y) ** 2 for x in v for y in v) / 100
    return (trace - sqrt(2 * trace_sq - trace**2)) / 2


def angular(meta, raw):
    starts = meta["starts_per_setting"]
    ls = {}
    for name, stock in meta["stocks"].items():
        exact = geometry(meta, stock)
        assert abs(exact - meta["analytic"][name]["eigenvalues"][0]) < 1.0e-12
        for seed, lab in raw.items():
            body = lab[name]
            panels = {}
            for instrument in ("material", "pauli"):
                bank = body["angular"]["sixty/" + instrument]
                counts = [0, 0, 0]
                observed = 0
                for label, x in bank.items():
                    if isinstance(x, int):
                        observed += x
                        continue
                    for j, k in product(range(3), repeat=2):
                        n = sum(x[j][k])
                        observed += n
                        assert j == k or n == 0
                        if stock["outcomes"][label][0] == 0:
                            counts[j] += n
                assert observed == starts
                expected = (
                    [9 / 16, 3 / 8, 1 / 16]
                    if instrument == "material"
                    else [3 / 4, 0, 1 / 4]
                )
                n = sum(counts)
                assert all(
                    abs(c / n - p) < sqrt(log(10000) / (2 * n))
                    for c, p in zip(counts, expected, strict=True)
                )
                if instrument == "pauli":
                    assert counts[1] == 0
                panels[instrument] = counts
            plane = body["calibrators"]
            rates = {}
            smallest = starts
            for label, offered in plane.items():
                off = sum(sum(idle) for idle, active in offered)
                on = sum(sum(active) for idle, active in offered)
                assert on + off == starts
                rates[label] = sum(active[1] for idle, active in offered) / on
                smallest = min(smallest, on)
            delta = sqrt(log(2 * 24 / 0.01) / (2 * smallest))
            # Trace half plus/minus the Euclidean length of the Bloch coefficients.
            a = (rates["x"] + rates["y"]) / 2
            vec = [
                (rates["x"] - rates["y"]) / 2,
                (rates["dplus"] - rates["dminus"]) / 2,
                (rates["cplus"] - rates["cminus"]) / 2,
            ]
            est = a - sqrt(dot(vec, vec))
            lower = est - (1 + sqrt(2)) * delta
            assert lower <= exact <= est + (1 + sqrt(2)) * delta and lower > (
                0.03 if stock["site"] == 4 else 0.15
            )
            count = panels["material"]
            total = sum(count)
            ls[name, seed] = (
                exact,
                lower,
                (count[0] - count[2]) / total,
                count[1] / total,
                count,
            )
    return ls


def locations(arm, signs):
    edges = ((0, 1), (1, 2), (0, 1)) if arm == "fold" else ((0, 1), (1, 2), (2, 0))
    if arm == "reverse":
        edges = ((0, 2), (2, 1), (1, 0))
    out = []
    for picks in product(range(2), repeat=3):
        pos = tuple(e[p] for e, p in zip(edges, picks, strict=True))
        amp = 1
        for i, b in enumerate(picks):
            amp *= signs[i] ** b
        if pos[2] == 0 and arm in ("half_plate", "quarter_plate"):
            amp *= -1 if arm == "half_plate" else 1j
        out.append((pos, amp))
    return out


def exact_moments(arm, signs):
    # Sum each bra-ket overlap with the global cyclic permutation, and independently
    # with the tensor product of the three local Jordan products of the two swaps.
    # All weights are integer multiples of 1/64 including the three possible phases.
    whole = 0j
    local = 0j
    for ket, kv in locations(arm, signs):
        for bra, bv in locations(arm, signs):
            if arm == "locations" and bra != ket:
                continue
            weight = bv.conjugate() * kv
            if bra == (ket[1], ket[2], ket[0]):
                whole += weight / 8
            multiplicity = 1
            for site in range(3):
                b = tuple(x == site for x in bra)
                k = tuple(x == site for x in ket)
                multiplicity *= int(b == k[1:] + k[:1]) + int(b == k[-1:] + k[:-1])
            local += weight * multiplicity / 64
    assert local.imag == 0
    return whole, local.real


def loop_banks(records, metadata, local):
    report = {}
    for seed, lab in records.items():
        cases = lab if local else lab["cycle"]
        by_case = {}
        for arm, bank in cases.items():
            starts = metadata["cycle_shots"]
            assert len(bank["enrollment"]) == 512 and sum(bank["enrollment"]) == starts
            cohorts = bank[
                "sign_then_location_then_six"
                if local
                else "sign_then_location_then_cyclic"
            ]
            assert (
                sum(sum(sum(x) for x in group) for group in cohorts)
                == bank["enrollment"][-1]
            )
            for b, group in enumerate(cohorts):
                signs = tuple(1 if (b >> i) & 1 == 0 else -1 for i in (2, 1, 0))
                target = exact_moments(arm, signs)
                for counts in group:
                    n = sum(counts)
                    if local:
                        z = (
                            sum((-1) ** k.bit_count() * v for k, v in enumerate(counts))
                            / n
                        )
                        expected = target[1]
                    else:
                        z = complex(
                            (3 * counts[0] / n - 1) / 2,
                            sqrt(3) / 2 * (counts[1] - counts[2]) / n,
                        )
                        expected = target[0]
                    radius = sqrt(2 * log(2 * 4096 / 0.01) / n)
                    assert (
                        abs((z - expected).real) < radius
                        and abs((z - expected).imag) < radius
                    ), (seed, arm, b, z, expected)
                if b == 7:
                    ns = sum(sum(x) for x in group)
                    coeff = tuple(
                        sum(x[i] for x in group) for i in range(len(group[0]))
                    )
                    re = (
                        sum((-1) ** i.bit_count() * v for i, v in enumerate(coeff)) / ns
                        if local
                        else (3 * coeff[0] / ns - 1) / 2
                    )
                    by_case[arm] = (re, ns, 1e6 * re * ns / starts)
        if not local:
            for word, arm in lab["rotation"].items():
                assert (
                    metadata["rotation_address_paths"][word][0]
                    == metadata["rotation_address_paths"][word][-1]
                )
                for device, measure in arm.items():
                    for quad, bank in measure.items():
                        assert sum(bank["enrollment"]) == metadata["turn_shots"]
                        bins = bank["sign_then_fringe"]
                        assert sum(map(sum, bins)) == bank["enrollment"][-1]
                        if quad != "real":
                            continue
                        target = {
                            "canonical_vector": 1,
                            "geometric_spinor": 1 if word == "turn_4pi" else -1,
                            "scalar_phase": -1 if word == "turn_2pi" else 1,
                            "which_path": 0,
                        }[device]
                        for plus, minus in bins:
                            if target == 0:
                                assert abs(plus - minus) / (plus + minus) < 0.025
                            else:
                                assert (plus - minus) == target * (plus + minus)
                        if word == "turn_2pi" and device == "canonical_vector":
                            by_case["rotation"] = bins[-1]
        report[seed] = by_case
    return report


def reject(check, *args):
    try:
        check(*args)
    except (AssertionError, ValueError):
        return
    raise AssertionError("Mutated record escaped scientific check")


def main():
    meta = read(ANG / "results.json")
    raw = read(ANG / "counts.json.gz")
    print("Angular", angular(meta, raw))
    bad = copy.deepcopy(raw)
    bank = next(iter(bad.values()))["charged_exterior"]["angular"]["sixty/material"][
        "hub_minus_axial"
    ]
    bank[1][1][0] -= 1
    bank[1][0][0] += 1
    reject(angular, meta, bad)
    meta = read(LOOP / "results.json")
    raw = read(LOOP / "counts.json.gz")
    direct = loop_banks(raw, meta, False)
    raw = read(LOOP / "local_counts.json.gz")
    local = loop_banks(raw, meta, True)
    for s, d in direct.items():
        print("Cycle", s, d["triangle"], "turn", d["rotation"])
    for s, d in local.items():
        print(
            "Local",
            s,
            d["triangle"],
            "fold",
            d["fold"],
            "phase",
            d["half_plate"],
            "location",
            d["locations"],
        )
    bad = copy.deepcopy(raw)
    c = next(iter(bad.values()))["triangle"]["sign_then_location_then_six"][-1][0]
    move = min(c[0], 15000)
    c[0] -= move
    c[1] += move
    reject(loop_banks, bad, meta, True)
    for arm in ("triangle", "fold", "half_plate", "quarter_plate", "locations"):
        a, b = exact_moments(arm, (-1, -1, -1))
        print(arm, Fraction(a.real), Fraction(a.imag), Fraction(b))
    print(
        "Both scientific corruptions preserved original count totals and were detected."
    )


if __name__ == "__main__":
    main()

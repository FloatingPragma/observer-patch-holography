"""Decode all unsigned and parity-corrected readings with standard-library arithmetic."""

import argparse
import cmath
import gzip
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
N = 2**20
BUDGET = 8192
EPS = math.sqrt(2 * math.log(2 * BUDGET / 0.01) / N)
HIST = {
    "canonical": (0, 0, 0),
    "left": (0.375, 0, 0),
    "right": (0, 0.375, 0),
    "uniform": (0.375, 0.375, 0),
    "left_rephased_pointer": (0.375, 0, 0.375),
}
WAITS = (0, 16, 32, 64)
SEEDS = ((267911, 267919), (267913, 267923))


def reading(path):
    data = gzip.decompress(path.read_bytes())
    return json.loads(data), sha256(data).hexdigest()


def close(a, b, tol=1e-10):
    if abs(a - b) > tol:
        raise ValueError(f"{a} differs from {b} beyond {tol}")


def overlap(matrix, v, k):
    # Independent Rodrigues identity for a vector and its repeated real rotation.
    c = (sum(matrix[i][i] for i in range(3)) - 1) / 2
    ray = sum(v[i] * matrix[i][j] * v[j] for i, j in product(range(3), repeat=2))
    if abs(1 - c) < 1e-13:
        return 1.0
    w = (ray - c) / (1 - c)
    if not -1e-8 <= w <= 1 + 1e-8:
        raise ValueError("invalid measured geometry")
    return w + (1 - w) * math.cos(k * math.acos(min(1, max(-1, c))))


def signed(two):
    if len(two) != 2 or min(two) < 0 or sum(two) != N:
        raise ValueError("invalid original-start bin")
    return (two[0] - two[1]) / N


def read_panel(table, system, pointers):
    z = []
    raw = []
    accept = []
    gates = {
        "sharp": ((1, 0), (-1, 0)),
        "mixed": tuple(product((1, -1), repeat=2)),
        "erased": ((0, 1), (0, -1)),
    }[pointers]
    expected = {
        (s, a, b) for s in ((1, -1) if system == "pair" else (1,)) for a, b in gates
    }
    for block in table:
        if len(block) != len(expected) or {tuple(r[:3]) for r in block} != expected:
            raise ValueError("invalid source/pointer rows")
        if (
            min(n for r in block for n in r[3:]) < 0
            or sum(sum(r[3:]) for r in block) != N
        ):
            raise ValueError("incomplete original starts")
        z.append(sum(s * (p or 1) * (a - b) for s, _, p, a, b, _ in block) / N)
        raw.append(sum(s * (a - b) for s, _, _, a, b, _ in block) / N)
        accept.append(sum(r[3] + r[4] for r in block) / N)
    return complex(*z), complex(*raw), accept


def arguments(z):
    radius = math.sqrt(2) * EPS
    if abs(z) <= radius:
        raise ValueError("unresolved phase")
    return cmath.phase(z), math.asin(radius / abs(z))


def turn(x):
    return math.atan2(math.sin(x), math.cos(x))


def phase_advance(z0, z1):
    a, e = arguments(z0)
    b, f = arguments(z1)
    return turn(b - a), e + f


def contains(interval, value):
    return interval[0] <= value <= interval[1]


def decode():
    data, h = reading(HERE / "counts.json.gz")
    orb, oh = reading(HERE / "orbit.json.gz")
    assert data["sphere_excerpt"] == orb["sphere_excerpt"]
    assert (
        data["mesh"] == 64
        and data["shots"] == orb["shot_count"] == N
        and orb["stride"] == 8
    )
    assert (
        data["word_waits"] == list(WAITS)
        and data["oscillator_rate"] == 0.5
        and data["eraser_bias"] == 0.375
    )
    used = 0
    labs = []
    orbit_starts = 0
    all_starts = 0
    for lab, cycle, seeds in zip(data["labs"], orb["labs"], SEEDS, strict=True):
        assert (lab["seed"], cycle["seed"]) == seeds
        actual = {}
        phase_sign = {}
        osc = {}
        rows = []
        nulls = []
        for kw, table in lab["oscillator"].items():
            k = int(kw)
            z = complex(*map(signed, table))
            osc[k] = z
            exp = cmath.exp(-0.5j * k)
            close(z.real, exp.real, EPS)
            close(z.imag, exp.imag, EPS)
            used += 2
            all_starts += 2 * N
        angle, err = phase_advance(osc[0], osc[1])
        osc_rate = -angle
        for ps, s in lab["sources"].items():
            p = int(ps)
            assert (
                s["blank"] == {1: 0, 2: 3, 4: 3, 10: 0}[p]
                and s["incident_pointer_copies_per_word"] > 0
            )
            pair, on = s["moved_native_and_converter_control"]
            assert len(pair) == len(on) == 4 and sum(pair) == sum(on) == N
            assert pair[0] == pair[3] == 0 and on[2] == on[3] == 0
            close(pair[2] / N, 0.5, EPS / 2)
            close(on[0] / N, 0.5, EPS / 2)
            used += 2
            all_starts += 2 * N
            for k in WAITS:
                returns = []
                for label, v, m in (
                    ("occupied", "occupied", "left_turn_on_occupied"),
                    ("blank", "blank_vector", "left_turn_on_blank"),
                ):
                    o = overlap(s[m], s[v], k)
                    returns.append(o)
                    short = overlap(s[m], s[v], 8)
                    assert short > 0 and s[v] and k % 8 == 0
                    count = cycle["panels"][f"{p}/{label}/{k}"]
                    meas, imag = map(signed, count)
                    close(meas, short ** (k // 8) * o, EPS)
                    close(imag, 0, EPS)
                    if abs(meas) <= EPS:
                        raise ValueError("orbital sign unresolved")
                    phase_sign[p, k] = phase_sign.get((p, k), 1) * (
                        1 if meas > 0 else -1
                    )
                    orbit_starts += 2 * N
                    used += 2
                a, b = returns
                for system, basis, hist in product(
                    ("pair", "single"), ("sharp", "mixed", "erased"), HIST
                ):
                    block = lab["panels"][f"{p}/{system}/{basis}/{hist}/{k}"]
                    z, raw, accepted = read_panel(block, system, basis)
                    dl, dr, pointer = HIST[hist]
                    freq = dl - (dr if system == "pair" else 0.5) - pointer
                    predicted = (
                        a * b * cmath.exp(-1j * freq * k / 64)
                        if basis == "erased"
                        else 0j
                    )
                    close(z.real, predicted.real, EPS)
                    close(z.imag, predicted.imag, EPS)
                    close(raw.real, 0, EPS)
                    close(raw.imag, 0, EPS)
                    prob = 1.0 if system == "pair" else (a * a + b * b) / 2
                    for x in accepted:
                        close(x, prob, EPS / 2)
                    if basis != "erased":
                        nulls.extend([abs(z.real), abs(z.imag)])
                    if basis == "erased":
                        actual[p, system, hist, k] = z
                    used += 6
                    all_starts += 2 * N
            row = {
                "port": p,
                "blank": s["blank"],
                "prior_optical_transition": s["independent_transition"],
                "orbital_sign_at_one": phase_sign[p, 64],
                "estimates": {},
            }
            for system, hist in product(("pair", "single"), HIST):
                z0 = actual[p, system, hist, 0]
                z1 = actual[p, system, hist, 64]
                ph, e = phase_advance(z0 * phase_sign[p, 0], z1 * phase_sign[p, 64])
                rate = -ph + (osc_rate if system == "single" else 0.0)
                uncertainty = e + (err if system == "single" else 0.0)
                interval = [rate - uncertainty, rate + uncertainty]
                dl, dr, pointer = HIST[hist]
                target = dl - (dr if system == "pair" else 0) - pointer
                assert contains(interval, target)
                if hist == "canonical":
                    # Test the positive transition interval independently in each reader.
                    assert interval[1] < s["independent_transition"][0]
                row["estimates"][f"{system}/{hist}"] = {
                    "net_measured_rate": rate,
                    "interval": interval,
                    "signed_fringe_at_one": [z1.real, z1.imag],
                }
            rows.append(row)
        assert len(lab["panels"]) == 4 * 2 * 3 * len(HIST) * len(WAITS)
        labs.append(
            {
                "seed": lab["seed"],
                "oscillator_rate_interval": [osc_rate - err, osc_rate + err],
                "maximum_sharp_or_mixed_signed_mean": max(nulls),
                "sources": sorted(rows, key=lambda r: r["port"]),
            }
        )
    assert (
        used <= BUDGET
        and all_starts == data["original_starts"]
        and orbit_starts == orb["original_starts"]
    )
    return {
        "sphere_excerpt_sha256": data["sphere_excerpt"],
        "clock_standard_file_sha256": data["reference_sha256"],
        "uncertainty_family": 0.99,
        "means_used": used,
        "means_reserved": BUDGET,
        "each_signed_radius": EPS,
        "original_starts": all_starts,
        "orbital_original_starts": orbit_starts,
        "combined_starts": all_starts + orbit_starts,
        "source_ledger_uncompressed_sha256": h,
        "orbital_ledger_uncompressed_sha256": oh,
        "labs": labs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    summary = decode()
    if opt.write:
        with (HERE / "results.json").open("x") as dest:
            json.dump(summary, dest, sort_keys=True, indent=2)
            dest.write("\n")
    elif json.loads((HERE / "results.json").read_text()) != summary:
        raise ValueError("independent numerical receipt differs")
    print(
        f"{summary['combined_starts']:,} synthetic starts, recovered two-rail and optical phase records on four sources at two stations."
    )

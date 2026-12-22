"""Reconstruct relay and electric contrasts from a copy of this directory (stdlib)."""

import argparse
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
SIGNS = (-1, 1)
HANDS = ("++", "+-", "-+", "--")
ARMS = ("native", "marginal_release", "parked", "scramble_right")
CODES = tuple(product(SIGNS, repeat=7))
IDENTITY = [[int(i == j) for j in range(3)] for i in range(3)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def radius(n):
    return math.sqrt(2 * math.log(2 * 1024 / 0.01) / n)


def rotate(mat, ray):
    return [sum(a * b for a, b in zip(row, ray, strict=True)) for row in mat]


def relay(source, herald, active):
    x, y = source["sphere_rays"]
    overlap = sum(a * b for a, b in zip(x, y, strict=True))
    p = (1 + herald * overlap**2) / 2
    if herald < 0 and active:
        x, y = [rotate(source["negative_turn"], v) for v in (x, y)]
    wave = [
        [(a * b + herald * y[i] * x[j]) / (2 * math.sqrt(p)) for j, b in enumerate(y)]
        for i, a in enumerate(x)
    ]
    require(
        abs(sum(w * w for row in wave for w in row) - 1) < 1e-11, "relay normalization"
    )
    return p, wave


def expectation(wave, left, right):
    result = sum(
        wave[i][j] * wave[k][m] * left[i][k] * right[j][m]
        for i, j, k, m in product(range(3), repeat=4)
    )
    require(abs(result.imag) < 1e-11, "non-real measured moment")
    return result.real


def predicted(source, lab, arm, hand):
    probes = []
    for index, h in enumerate(hand):
        re, im = lab["positive_probe_real"][index], lab["positive_probe_imag"][index]
        sign = 0 if index == 1 and arm == "scramble_right" else (1 if h == "+" else -1)
        probes.append(
            [[complex(re[i][j], sign * im[i][j]) for j in range(3)] for i in range(3)]
        )
    left, right = probes
    out = {}
    weights = {}
    for herald in SIGNS:
        p, wave = relay(source, herald, arm != "parked")
        left_mean, right_mean = (
            expectation(wave, left, IDENTITY),
            expectation(wave, IDENTITY, right),
        )
        c = (
            left_mean * right_mean
            if arm == "marginal_release"
            else expectation(wave, left, right)
        )
        weights[herald] = p
        out[herald] = (left_mean, right_mean, c)
    out[0] = tuple(sum(weights[h] * out[h][i] for h in SIGNS) for i in range(3))
    return out, weights


def moments(bank, herald):
    selected = [
        (n, c[3], c[6])
        for n, c in zip(bank, CODES, strict=True)
        if not herald or c[0] == herald
    ]
    n = sum(x[0] for x in selected)
    require(n > 0, "missing input class")
    return n, (
        sum(v * a for v, a, b in selected) / n,
        sum(v * b for v, a, b in selected) / n,
        sum(v * a * b for v, a, b in selected) / n,
    )


def contrast(values):
    return (values["++"] + values["--"] - values["+-"] - values["-+"]) / 2


def rounded(v):
    return round(v, 10)


def examine(source, lab, raw, extension):
    total = source["starts_per_setting"]
    trial = raw[str(lab["seed"])]
    charges = trial["rotors"]
    for key, bins in {
        "texture": (0, 0),
        "marker_left": (2, 0),
        "two_half_kicks": (1, 1),
    }.items():
        require(charges[key] == [[*bins, total]], "uncalibrated regional momentum read")
    result = {}
    native = {}
    for arm in ARMS:
        observations = {h: {} for h in (*SIGNS, 0)}
        predictions = {h: {} for h in (*SIGNS, 0)}
        for hand in HANDS:
            bank = trial["counts"][arm + "/" + hand]
            require(
                len(bank) == len(CODES)
                and all(type(n) is int and n >= 0 for n in bank)
                and sum(bank) == total,
                "original starts changed",
            )
            expected, weights = predicted(source, lab, arm, hand)
            for h in (*SIGNS, 0):
                n, values = moments(bank, h)
                predictions[h][hand] = expected[h]
                observations[h][hand] = (n, values)
                if h:
                    require(
                        abs(n / total - weights[h]) < radius(total) / 2,
                        "wrong relay frequency",
                    )
                require(
                    all(
                        abs(a - b) < radius(n) + 1e-11
                        for a, b in zip(values, expected[h], strict=True)
                    ),
                    "two-station moment exceeds its source prediction",
                )
        report = {}
        for h in (*SIGNS, 0):
            width = sum(radius(n) for n, _ in observations[h].values()) / 2
            measured = [
                contrast({k: v[1][i] for k, v in observations[h].items()})
                for i in range(3)
            ]
            target = [
                contrast({k: v[i] for k, v in predictions[h].items()}) for i in range(3)
            ]
            require(
                max(abs(target[i]) for i in (0, 1)) < 1e-10,
                "single observer gained a signed reading",
            )
            require(
                all(abs(a - b) < width for a, b in zip(measured, target, strict=True)),
                "contrast mismatch",
            )
            if arm == "native":
                require(abs(measured[2]) > width, "native sign response unresolved")
            elif arm in ("marginal_release", "scramble_right") or h == 0:
                require(
                    abs(target[2]) < 1e-10 and abs(measured[2]) < width,
                    "null contrast changed",
                )
            report[{0: "all", 1: "plus", -1: "minus"}[h]] = {
                "left": rounded(measured[0]),
                "right": rounded(measured[1]),
                "joint": rounded(measured[2]),
                "expected_joint": rounded(target[2]),
                "simultaneous_radius": rounded(width),
            }
        result[arm] = report
        if arm == "native":
            native = {k: v[2] for k, v in predictions[0].items()}

    w = {}
    for wiring in ("forward", "inverted", "fixed"):
        measured, expected = {}, {}
        for hand in HANDS:
            starts = trial["counts"]["native/" + hand]
            banks = extension["counts"][wiring + "/" + hand]
            occupied = 0
            total_bins = [0] * 4
            for prev, code, row in zip(starts, CODES, banks, strict=True):
                require(
                    len(row) == 7
                    and all(type(n) is int and n >= 0 for n in row)
                    and sum(row[1:]) == prev,
                    "reporter prefix count changed",
                )
                (
                    address,
                    stay_m,
                    target_m,
                    alternate_m,
                    stay_p,
                    target_p,
                    alternate_p,
                ) = row
                parity = code[3] * code[6]
                opens = wiring == "fixed" or (parity > 0) == (wiring == "forward")
                require(
                    address == (3 if opens else 6),
                    "recorded booking conflicts with feedback",
                )
                require(
                    (alternate_m + alternate_p if opens else target_m + target_p) == 0,
                    "an unaddressed neighbor acquired a charged deposit",
                )
                occupied += target_m + target_p
                bins = [stay_m, target_m + alternate_m, stay_p, target_p + alternate_p]
                total_bins = [v + n for v, n in zip(total_bins, bins, strict=True)]
            require(
                all(abs(n / total - 0.25) < radius(total) / 2 for n in total_bins),
                "native sign or routing reference changed",
            )
            measured[hand] = occupied / total
            expected[hand] = (
                0.5
                if wiring == "fixed"
                else (1 + (1 if wiring == "forward" else -1) * native[hand]) / 4
            )
            require(
                abs(measured[hand] - expected[hand]) < radius(total) / 2,
                "electric occupancy disagrees with gates",
            )
        delta, target = contrast(measured), contrast(expected)
        require(
            abs(delta - target) < radius(total),
            "regional force contrast differs from predicted value",
        )
        w[wiring] = {
            "recorded_units": rounded(delta),
            "expected_units": rounded(target),
            "simultaneous_radius": rounded(radius(total)),
        }
    result["charged_reporter"] = w
    return result


def reconstruct():
    source = json.loads((HERE / "results.json").read_bytes())
    data = (HERE / "counts.json").read_bytes()
    extension = json.loads((HERE / "reporter_counts.json").read_bytes())
    require(
        sha256(data).hexdigest()
        == source["raw_sha256"]
        == extension["prefix_counts_sha256"],
        "original count digest changed",
    )
    raw = json.loads(data)
    require(
        source["seam"] == [0, 5]
        and source["probe_ports"] == [1, 4]
        and extension["hub_target_alternate"] == [2, 3, 6],
        "carrier addresses differ",
    )
    out = {}
    for lab in source["experiments"]:
        require(lab["closed_windings"] == [1, -1], "unsigned stocks")
        ext = next(
            v for v in extension["banks"].values() if v["prefix_seed"] == lab["seed"]
        )
        out[str(lab["seed"])] = examine(source, lab, raw, ext)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-summary", action="store_true")
    args = parser.parse_args()
    summary = reconstruct()
    content = json.dumps(summary, indent=2, allow_nan=False) + "\n"
    out = HERE / "summary.json"
    if args.write_summary:
        out.write_text(content)
    elif content != out.read_text():
        raise ValueError("Supplemental summary differs from fresh count reconstruction")
    for seed, lab in summary.items():
        print(
            seed,
            "all-start relative SWAP contrast",
            lab["native"]["all"]["joint"],
            "forward / inverted / fixed reporter units",
            [
                lab["charged_reporter"][k]["recorded_units"]
                for k in ("forward", "inverted", "fixed")
            ],
        )

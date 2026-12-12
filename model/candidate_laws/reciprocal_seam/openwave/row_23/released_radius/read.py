"""Infer the two radii, sharp gain, retained strengths and a joint witness."""

from cmath import exp, phase
from hashlib import sha256
from itertools import product
import json
from math import cos, pi, sqrt
from pathlib import Path

HERE = Path(__file__).parent
EPS = 1e-8


def require(ok, why):
    if not ok:
        raise ValueError(why)


def measure(data, run, t):
    bank = dict(
        zip(data["settings"], run["counts"][data["times"].index(t)], strict=True)
    )
    bits = list(product((0, 1), repeat=3))
    unit = data["unit"]
    for key, values in bank.items():
        require(
            len(values) == 8 and min(values) >= 0 and abs(sum(values) - unit) <= 4,
            "probabilities",
        )
        if key == "ZZZ":
            require(all(8 * v == unit for v in values), "balanced populations")

    def mean(key, *, fixed=None, product_z=False):
        total = signed = 0
        for w, p in zip(bits, bank[key], strict=True):
            if fixed and any(w[i] != z for i, z in fixed.items()):
                continue
            sign = (-1) ** sum(
                b
                for i, (b, m) in enumerate(zip(w, key, strict=True))
                if m != "Z" or (product_z and i not in fixed)
            )
            total += p
            signed += sign * p
        require(abs(total * 2 ** len(fixed or {}) - unit) < 20, "conditional mass")
        return signed / total

    def one(key, i, rest, target=None):
        fix = {1 - i: rest}
        if target is not None:
            fix[2] = target
        return complex(*(mean(m, fixed=fix) for m in key))

    def two(target=None):
        fix = {} if target is None else {2: target}
        xx, xy, yx, yy = [mean(m, fixed=fix) for m in ("XXZ", "XYZ", "YXZ", "YYZ")]
        return complex(xx - yy, xy + yx), complex(xx + yy, yx - xy)

    powers = []
    steps = []
    witnesses = []
    for i, key in enumerate((("XZZ", "YZZ"), ("ZXZ", "ZYZ"))):
        for rest in (0, 1):
            sharp = [one(key, i, rest, b) for b in (0, 1)]
            require(max(abs(abs(z) - 1) for z in sharp) < EPS, "sharp visitor")
            steps.append(sharp[1] / sharp[0])
            powers.append(abs(one(key, i, rest)) ** 2)

            def cross(keys):
                return abs(
                    complex(
                        *(mean(k, fixed={1 - i: rest}, product_z=True) for k in keys)
                    )
                )

            witnesses.append(cross(key) + cross(("ZZX", "ZZY")))
    require(
        max(powers) - min(powers) < EPS and max(witnesses) - min(witnesses) < EPS,
        "second visitor",
    )
    require(all(abs(z - steps[0]) < EPS for z in steps), "signed gradients")
    for b in (0, 1):
        require(all(abs(abs(z) - 1) < EPS for z in two(b)), "joint sharp visitor")
    same, opposite = two()
    return (
        steps[0],
        [sum(powers) / 4, abs(same) ** 2, abs(opposite) ** 2],
        sum(witnesses) / 4,
    )


def radius(data, run):
    raw = run["staging"]
    current = raw["currents"]
    # Count the bridges on which the source location changes the recorded flux.
    changed = []
    for a, b in zip(current[::2], current[1::2], strict=True):
        delta = [x - y for x, y in zip(a, b, strict=True)]
        require(all(abs(z) in (0, 3) for z in delta), "charge")
        changed.append(delta)
    require(len(set(map(tuple, changed))) == 1, "common displacement")
    distance = sum(bool(x) for x in changed[0])
    # Independently compare cross-work on the four pairs of sharp copies.
    work = [sum(v * v for v in values) for values in current]
    for bit in (2, 4):
        for base in (0, 6 - bit):
            delta = (
                work[base + bit + 1] - work[base + bit] - work[base + 1] + work[base]
            )
            require(delta == 18 * distance, "cross-work")
    counts = run["counts"][0][data["settings"].index("ZZZ")]
    right = sum(counts[1::2]) / sum(counts)
    return distance * sqrt(right * (1 - right))


def analyze(d):
    require(
        d["manifest_sha256"]
        == "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
        "release",
    )
    require(d["outcomes"] == list(map(list, product((0, 1), repeat=3))), "basis")
    require(
        d["times"] == [0, 1, 2, 3, 4, 5, 6, 9, 10, 19] and d["rank23"][-1] == 23,
        "counts",
    )
    require(
        sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == d["design_sha256"],
        "design",
    )
    runs = {(tuple(r["target"]), r["control"], r["kind"]): r for r in d["runs"]}
    targets = ((290, 481), (481, 483), (290, 483))
    require(len(runs) == 18, "runs")

    def calibrate(kind):
        s = runs[targets[0], False, kind]
        require(radius(d, s) == 0.5, "ruler")
        return -phase(measure(d, s, 1)[0])

    k = calibrate("marked")
    kc = calibrate("changed")
    require(0 < kc < k < 0.5, "calibration")
    # A subsequent cross-check transfers the previously measured action
    # from another level. It does not set the prediction above.
    prior = (HERE.parent / "pulse_scale/comparison.json").read_bytes()
    calibration = json.loads(prior)["banks"]["registered"]
    require(
        abs(9 * calibration["scale"] - k) < 9 * calibration["error"] + EPS,
        "prior calibration",
    )
    results = []
    worst = 0
    worst_mark = 0
    for key in product(targets, (False, True), ("released", "marked", "changed")):
        r = runs[key]
        width = radius(d, r)
        require(width == (0.5 if key[0] != targets[-1] else 1), "spacing")
        rate = kc if key[-1] == "changed" else k
        rows = []
        for t in d["times"]:
            turn, values, witness = measure(d, r, t)
            expected = [cos(mult * rate * t * width) ** 2 for mult in (1, 2, 0)]
            expected_w = (1 if key[-1] == "marked" else 2) * sqrt(
                max(0, 1 - expected[0])
            )
            err = max(
                abs(witness - expected_w),
                *(abs(x - y) for x, y in zip(values, expected, strict=True)),
            )
            require(
                err < EPS and abs(turn - exp(-2j * width * rate * t)) < EPS, "profile"
            )
            worst = max(worst, err)
            if key[-1] == "marked":
                require(witness <= 1 + EPS, "marked witness")
                worst_mark = max(worst_mark, witness)
            rows.append([round(v, 10) for v in values + [witness]])
        if not key[1] and key[0] != targets[1]:
            results.append(
                dict(
                    target=key[0],
                    kind=key[-1],
                    radius=width,
                    first_half_power_wave_number=round(pi / (4 * width), 9),
                    single_half_wait=round(pi / (4 * width * rate), 7),
                    rows=rows,
                )
            )
    require(results[0]["rows"][4][1] > 0.5 > results[3]["rows"][4][1], "four records")
    require(
        results[3]["rows"][5][0] < 0.5 and results[3]["rows"][9][0] > 0.99, "revival"
    )
    return dict(
        manifest_sha256=d["manifest_sha256"],
        radians_per_cut_per_record=[round(k, 11), round(kc, 11)],
        prior_scale_sha256=sha256(prior).hexdigest(),
        prior_step_prediction=round(9 * calibration["scale"], 12),
        raw_cross_work_per_cut=18,
        comparisons=len(runs) * len(d["times"]) * len(d["settings"]),
        times=d["times"],
        max_error=float(f"{worst:.2g}"),
        max_marked_witness=round(worst_mark, 9),
        columns=[
            "single_power",
            "joint_sum_power",
            "joint_difference_power",
            "witness",
        ],
        examples=results,
    )


if __name__ == "__main__":
    payload = (HERE / "records.json").read_bytes()
    print(
        json.dumps(
            dict(
                records_sha256=sha256(payload).hexdigest(),
                **analyze(json.loads(payload)),
            ),
            indent=2,
        )
    )

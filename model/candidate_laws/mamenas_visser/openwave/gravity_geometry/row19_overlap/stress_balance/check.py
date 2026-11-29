"""Read-only independent replay. Python standard library, no simulation dependencies."""

import argparse
from copy import deepcopy
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "Lean/lean-toolchain").exists())
sys.path.insert(0, str(HERE))
import law  # noqa: E402
import certify  # noqa: E402


def read(path):
    return json.loads(path.read_bytes())


def require(test, name):
    if not test:
        raise ValueError(name)


RANGES = dict(left=4, right=4, incidence=1, absolute=2, squared=4, pair_work=8)


def standards(lab, cfg):
    std = lab["standard"]
    n = std["n"]
    tests = 0
    h = law.halfwidth(1, n)
    for name, bank in std["contacts"].items():
        a, b = map(int, name)
        obs = {(s, c, d): k for s, c, d, k in bank}
        require(sum(obs.values()) == n, "ordinary launch accounting")
        t = [[int((i, j) == (a, b)) for j in range(3)] for i in range(3)]
        expect = law.all_events(t)
        for (i, j, s, c, d), p in expect.items():
            if (i, j) == (a, b):
                require(
                    abs(obs.get((s, c, d), 0) / n - p) <= h,
                    "ordinary six-slot collision",
                )
                tests += 1
        require(all(c + d == a + b for _, c, d in obs), "ordinary angular closure")
    for sm, pair in std["signed_ramsey"].items():
        phase = -int(sm) * cfg["source_angle"]
        for bank, aim in zip(pair, (math.cos(phase), math.sin(phase))):
            require(
                sum(bank) == n and abs(2 * bank[0] / n - 1 - aim) <= 2 * h,
                "signed native clock",
            )
            tests += 1
    for key, bins in std["ring_and_clock"].items():
        k, clock = map(int, key.split("/"))
        require(
            bins == [[k * k if clock else k, n]],
            "ordinary signed ring/energy standards",
        )
        tests += 1
    crossings = {}
    for name, bins in std["physical_crossings"].items():
        starts = n * (2 if name == "opposed" else 1)
        require(sum(c for _, _, _, _, c in bins) == starts, "address original counts")
        for direction, sign, t, x, c in bins:
            require(t + x == 0 and t in (0, direction), "two-end address conservation")
            if name != "hold":
                require(
                    sign in (-1, 1) and abs(c / n - 0.25) <= h, "unlike native contact"
                )
                tests += 1
        crossings[name] = sum(abs(t) * c for _, _, t, _, c in bins) / n
    return tests, crossings


def terminal(raw, arm, tag, cfg):
    n = raw["n"]
    returned = tag != "local"
    length = 2 * (len(cfg["route"]) - 2) if returned else 0
    survival = (1 - 2**-law.TIMEOUT) ** length
    erased = tag == "erased"
    gain = -1 if tag == "reversed" else 0 if tag == "uncoupled" else 1
    table = law.source_table(cfg, arm, returned, erased)
    events = law.all_events(table, tag != "hold")
    target = law.expectations(events, survival)
    expected = dict(target)
    expected["pointer_left"] = gain * target["left"]
    expected["pointer_absolute"] = abs(gain) * target["absolute"]
    expected["clock_work"] = gain * gain * target["pair_work"]
    widths = dict(RANGES, pointer_left=4, pointer_absolute=2, clock_work=8)
    sums = dict.fromkeys(widths, 0)
    tests = 0
    for is_clock, kind, tkey in (
        (False, "impulse", "timeout"),
        (True, "independent_clock", "independent_clock_timeout"),
    ):
        counts = raw[kind]
        failures = raw[tkey]
        timeout = sum(failures)
        require(
            len(failures) == length
            and all(isinstance(k, int) and k >= 0 for k in failures),
            "route exits",
        )
        require(
            sum(row[-1] for row in counts) + timeout == n,
            "original starts, including every timeout",
        )
        require(
            abs(timeout / n - (1 - survival)) <= law.halfwidth(1, n), "arrival domain"
        )
        tests += 1
        incoming = [[0] * 3 for _ in range(3)]
        first_negative = 0
        for first, a, b, sign, c, d, left_mark, r, k in counts:
            require(
                k > 0 and (first in (-1, 1) if not erased else first == 0),
                "original source sign",
            )
            ev = (a, b, sign, c, d)
            require(
                events.get(ev, 0) > 1e-14 and a + b == c + d,
                "closed native signed impulse",
            )
            mark = law.marks(ev)
            kick1, kick2 = gain * (c - a), gain * (d - b)
            incoming[a][b] += k
            first_negative += k * int(first == -1)
            if is_clock:
                require(
                    (left_mark, r) == (kick1 * kick1, kick2 * kick2),
                    "independently measured kinetic phases",
                )
                sums["clock_work"] += (left_mark + r) * k
            else:
                require(
                    (left_mark, r) == (kick1, kick2) and left_mark + r == 0,
                    "both physical rotor windings",
                )
                for key, v in mark.items():
                    sums[key] += v * k
                sums["pointer_left"] += left_mark * k
                sums["pointer_absolute"] += abs(left_mark) * k
        if not erased:
            p = (1 - law.WEIGHTS[arm][2] / 72) / 2
            require(
                abs(first_negative / n - p * survival) <= law.halfwidth(1, n),
                "source-sign reconstruction",
            )
            tests += 1
        for i in range(3):
            for j in range(3):
                require(
                    abs(incoming[i][j] / n - table[i][j] * survival)
                    <= law.halfwidth(1, n),
                    "independent spin-one path kernel",
                )
                tests += 1
    for key in sums:
        sums[key] /= n
        require(
            abs(sums[key] - expected[key]) <= law.halfwidth(widths[key], n),
            f"{tag} {arm} {key}",
        )
        tests += 1
    return sums, expected, widths, tests


def evaluate(cfg, labs):
    campaigns = {}
    count = {"design": 0, "precision": 0}
    for lab in labs:
        seed = lab["seed"]
        campaign = "design" if seed in law.SEEDS else "precision"
        need_seeds = law.SEEDS if campaign == "design" else (19764103, 19764137)
        require(seed in need_seeds, "lab seed")
        nt, moves = standards(lab, cfg)
        count[campaign] += nt
        outputs = {}
        for tag, arms in lab["banks"].items():
            observed = {}
            predicted = {}
            n = 2**38 if campaign == "precision" else law.N
            for arm in ("low", "high"):
                require(arms[arm]["n"] == n, "registered exposure")
                observed[arm], predicted[arm], widths, checks = terminal(
                    arms[arm], arm, tag, cfg
                )
                count[campaign] += checks
            row = {}
            for name, width in widths.items():
                d = observed["high"][name] - observed["low"][name]
                aim = predicted["high"][name] - predicted["low"][name]
                h = 2 * law.halfwidth(width, n)
                row[name] = {"observed": d, "interval": [d - h, d + h], "expected": aim}
            outputs[tag] = row
        if campaign == "precision":
            require(
                outputs["return"]["pointer_absolute"]["interval"][0] > 0,
                "resolved return momentum magnitude",
            )
            require(
                outputs["return"]["clock_work"]["interval"][0] > 0,
                "resolved return kinetic work",
            )
            require(
                outputs["return"]["incidence"]["interval"][0] > 0,
                "resolved hit incidence",
            )
        campaigns[str(seed)] = dict(
            n=n, high_minus_low=outputs, address_transfers_per_incident_bank=moves
        )
    require(
        set(campaigns) == {str(k) for k in (*law.SEEDS, 19764103, 19764137)},
        "four stations",
    )
    require(
        max(count.values()) <= law.FAMILY, "registered simultaneous error allocation"
    )
    prior = read(HERE.parent / "tagged_volume/results.json")["stations"][-1][
        "heat_contrast"
    ]["source"][-1]
    lo, hi = prior["simultaneous_interval"]
    threshold = dict(
        host_integrated_pressure_to_offset=[-hi, -lo],
        host_isotropic_one_direction=[-hi / 3, -lo / 3],
        actual_cold_sink_integrated_pressure_to_offset=[-hi / 2, -lo / 2],
    )
    wlo, whi = campaigns["19764137"]["high_minus_low"]["return"]["clock_work"][
        "interval"
    ]
    threshold["if_clock_work_alone_prices_pressure_conversion_at_zero_active_mass"] = [
        -hi / whi,
        -lo / wlo,
    ]
    return dict(
        family=law.FAMILY,
        confidence_per_campaign=0.99,
        checks_used=count,
        certified_returned_absolute_and_work_bounds=certify.check(cfg),
        earlier_held_energy_threshold_in_host_rungs=threshold,
        labs=campaigns,
    )


def main(write, mutations):
    if not write:
        for name, digest in read(HERE / "verification.json")["contents_sha256"].items():
            require(sha256((HERE / name).read_bytes()).hexdigest() == digest, name)
    cfg = read(HERE / "instrument.json")
    for name, digest in cfg["source_sha256"].items():
        require(sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)
    labs = read(HERE / "records.json")
    result = evaluate(cfg, labs)
    if write:
        (HERE / "results.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
    else:
        require(result == read(HERE / "results.json"), "published numbers")
    if mutations:

        def rejected(fun, label):
            try:
                fun()
            except ValueError:
                return
            raise AssertionError(f"accepted deliberate alteration: {label}")

        raw = labs[-1]["banks"]["return"]["high"]
        for col in (6, 8):
            bad = deepcopy(raw)
            bad["impulse"][0][col] += 1
            rejected(
                lambda: terminal(bad, "high", "return", cfg),
                f"joint impulse column {col}",
            )
        bad = deepcopy(raw)
        bad["independent_clock"][0][6] += 1
        rejected(lambda: terminal(bad, "high", "return", cfg), "clock")
        rejected(lambda: terminal(raw, "low", "return", cfg), "source swapped")
        bad = deepcopy(cfg)
        bad["theta"] = 0.5 * cfg["theta"]
        rejected(lambda: terminal(raw, "high", "return", bad), "route turns halved")
    held = result["labs"]["19764137"]["high_minus_low"]["return"]
    print(
        f"Four stations; checks {result['checks_used']}. Held returned absolute kick {held['pointer_absolute']}."
    )
    print(f"Independent ordinary-pair work {held['clock_work']}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--mutations", action="store_true")
    opts = parser.parse_args()
    main(opts.write, opts.mutations)

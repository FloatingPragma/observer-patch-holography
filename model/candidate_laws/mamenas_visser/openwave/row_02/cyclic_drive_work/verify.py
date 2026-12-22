"""Decode the explicit cyclic recoil work-store and frame records."""

import gzip
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
import json
from math import log, pi, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROW = HERE.parent
PRIOR = ROW / "extended_cyclic_recoil"
spec = spec_from_file_location(
    "cyclic_optical_counts", ROW / "cyclic_optical_recoil/verify.py"
)
optics = module_from_spec(spec)
spec.loader.exec_module(optics)
INITIAL = 4096
TOP = 8191
DURATION = 1024
PERIOD_BOOKINGS = 40
MODES = ("bare", "echoed", "running")
CLOCKS = {"incoming", "outgoing", "standing", "moving", "battery", "echoed_battery"}
FRAMES = ("input", "native", "corrected")
BANK_LOG = log(2 * optics.FAMILY / 0.01)


def sha(raw):
    return sha256(raw).hexdigest()


def load(path):
    raw = gzip.decompress(path.read_bytes())
    return raw, json.loads(raw)


def worst_abs(bounds):
    return max(map(abs, bounds))


def binomial(count, n):
    """A two-sided Bernstein confidence interval for a possibly tiny count."""
    assert 0 <= count <= n and n > 0
    p = count / n
    a = 2 * BANK_LOG / n
    b = a / 3
    # The Bernoulli variance is bounded by min(p, 1-p) on either side.
    width = b + a / 2 + sqrt(a * (min(p, 1 - p) + b + a / 4))
    return max(0.0, p - width), min(1.0, p + width)


def agreement(left, right):
    """Largest original-start cell change across two independent banks."""
    observed = max(
        abs(a - b) / optics.SHOTS
        for earlier, later in zip(left, right, strict=True)
        for a, b in zip(earlier, later, strict=True)
    )
    error = 2 * optics.coverage(optics.SHOTS)
    assert observed <= error
    return observed, observed + error


def tag_work(arm):
    a, b, direction = (arm[key] for key in ("a", "b", "orientation"))
    delta = a - b
    m = arm["magnitude"]
    assert direction in (-1, 1) and a > 0 and b > 0 and m in (0, 1, 2)
    assert (m == 0 and a == b) or a + b == m * optics.K
    assert len(arm["tags"]) == 12
    shifts = []
    for i, tag in enumerate(arm["tags"]):
        path, inner = divmod(i, 6)
        rung, line = divmod(inner, 2)
        photon = direction * (a if path == 0 else (b if m == 0 else -b))
        assert tag["photon"] == photon
        assert tag["rung_in"] == tag["rung_out"] == rung - 1
        assert tag["line"] == 2 * line - 1
        exact = tag["store_after"] - tag["store_before"]
        assert tag["store_before"] == INITIAL and 0 <= tag["store_after"] <= TOP
        assert exact == a - abs(photon) == (delta if path else 0)
        shifts.append(exact)
    return delta, shifts


def read_branch_banks(arm, history):
    by_mode = arm["readout"]
    assert set(by_mode) == set(MODES)
    totals, bright = {}, {}
    completions = {}
    for mode, rows in by_mode.items():
        bins, permitted = optics.history_counts(rows, history, PERIOD_BOOKINGS)
        totals[mode] = bins
        completions[mode] = permitted
        bright[mode] = binomial(optics.reflected_high(bins), permitted)
    bare_echo = agreement(by_mode["bare"], by_mode["echoed"])
    if arm["name"] != "moving":
        for left, right in combinations(MODES, 2):
            agreement(by_mode[left], by_mode[right])
    return totals, bright, completions, bare_echo


def frame_table(rows, history):
    assert len(rows) == len(history)
    for row, event in zip(rows, history, strict=True):
        optics.checked_sum(row, 5)
        if event[-1] == "arrival":
            assert row[0] == 0
        else:
            assert not any(row[1:])
    totals = tuple(map(sum, zip(*rows, strict=True)))
    assert sum(totals) == optics.SHOTS
    return totals


def frame_probabilities(row):
    n = sum(row[2:])
    return [binomial(value, n) for value in row[2:]]


def frame_mean(row):
    n = sum(row[2:])
    return optics.interval((row[4] - row[2]) / n, optics.coverage(n, 2))


def frame_reversal(frame, history):
    assert set(frame) == set(FRAMES)
    tables = {name: frame_table(frame[name], history) for name in FRAMES}
    raw = agreement(frame["input"], frame["corrected"])
    completed = min(sum(value[2:]) for value in tables.values())
    result = {
        "complete_forward_counts": completed,
        "corrected_max_abs_original": raw,
    }
    if completed == 0:
        return result
    distribution = {key: frame_probabilities(tally) for key, tally in tables.items()}
    native = [
        optics.difference(after, before)
        for after, before in zip(
            distribution["native"], distribution["input"], strict=True
        )
    ]
    corrected = [
        optics.difference(after, before)
        for after, before in zip(
            distribution["corrected"], distribution["input"], strict=True
        )
    ]
    for bounds in corrected:
        optics.contains(bounds, 0.0)
    numerator = sum(max(0.0, bounds[0], -bounds[1]) for bounds in native)
    first_mean = frame_mean(tables["input"])
    native_mean = optics.difference(frame_mean(tables["native"]), first_mean)
    corrected_mean = optics.difference(frame_mean(tables["corrected"]), first_mean)
    optics.contains(corrected_mean, 0.0)
    return {
        **result,
        "native_probability_tv_lower": numerator / 2,
        "native_axial_probability_change": native[1],
        "corrected_axial_probability_change": corrected[1],
        "native_rung_mean_change": native_mean,
        "corrected_rung_mean_change": corrected_mean,
        "corrected_probability_max_upper": max(map(worst_abs, corrected)),
    }


def coin_read(coin, history, bright):
    assert set(coin) == {"input", "output"}
    before, after = (frame_table(coin[name], history) for name in ("input", "output"))
    for row in (before, after):
        optics.intersects(
            binomial(sum(row[2:]), optics.SHOTS), binomial(bright, optics.SHOTS)
        )
    differences = [
        optics.difference(right, left)
        for left, right in zip(
            frame_probabilities(before), frame_probabilities(after), strict=True
        )
    ]
    for bounds in differences:
        optics.contains(bounds, 0.0)
    mean = optics.difference(frame_mean(after), frame_mean(before))
    optics.contains(mean, 0.0)
    raw = agreement(coin["input"], coin["output"])
    return {
        "rung_mean_change": mean,
        "max_rung_probability_difference_upper": max(map(worst_abs, differences)),
        "max_original_start_probability_difference_upper": raw[1],
    }


def read_work_clocks(entry, a, b):
    assert set(entry) == CLOCKS
    measured = {name: optics.clock(record) for name, record in entry.items()}
    loss = optics.difference(measured["incoming"], measured["outgoing"])
    expected = (a - b) * optics.WAVELENGTH_UNIT
    optics.contains(measured["incoming"], a * optics.WAVELENGTH_UNIT)
    optics.contains(measured["outgoing"], b * optics.WAVELENGTH_UNIT)
    optics.contains(loss, expected)
    optics.contains(measured["battery"], expected)
    optics.contains(measured["echoed_battery"], 0.0)
    material = optics.difference(measured["moving"], measured["standing"])
    balance = optics.difference(measured["battery"], loss)
    optics.contains(balance, 0.0)
    if a != b:
        assert measured["battery"][0] > 0
        assert abs(sum(measured["battery"])) > abs(sum(measured["echoed_battery"]))
        assert material[0] > 0
        combined = optics.add(balance, material)
        assert combined[0] > 0
    else:
        optics.contains(loss, 0.0)
        optics.contains(material, 0.0)
        combined = optics.add(balance, material)
        optics.contains(combined, 0.0)
    clocks = {
        "photon_loss": loss,
        "store_gain": measured["battery"],
        "echoed_store_advance": measured["echoed_battery"],
        "photon_plus_store_change": balance,
        "scheduled_material_increment": material,
        "residual_if_scheduled_increment_added": combined,
    }
    return clocks, measured


def read_arm(arm, history, held):
    name = arm["name"]
    a, b = arm["a"], arm["b"]
    m, direction = arm["magnitude"], arm["orientation"]
    assert name in ("moving", "zero", "park", "cut")
    if name in ("moving", "cut"):
        earlier = held[m, direction]
        assert (a, b) == (earlier["a"], earlier["b"])
    else:
        assert (m, a, b, direction) == (
            (0, 512, 512, 1) if name == "zero" else (2, 1024, 1024, 1)
        )
    delta, shifts = tag_work(arm)
    bank, bright, complete, same = read_branch_banks(arm, history)
    expected_eta = 0.0 if name == "cut" else pi / (2 * DURATION)
    assert abs(arm["eta"] - expected_eta) <= optics.ROUNDING
    active_shifts = {
        work
        for mode in ("echoed", "running")
        for amount, work in zip(bank[mode][2:], shifts, strict=True)
        if amount
    }
    result = {
        "leg": (name, m, direction),
        "store_deposit_steps": delta if delta in active_shifts else 0,
        "observed_store_shift_support": sorted(active_shifts),
        "min_completed": min(complete.values()),
        "echoed_bare_probability_upper": same[1],
        "echoed_joint_bright": bright["echoed"],
        "running_joint_bright": bright["running"],
    }
    count = len(history) * optics.WIDTH * len(MODES)
    if name == "cut":
        assert all(not any(row[8:]) for row in bank.values())
        assert all(
            not amount or work == 0
            for amount, work in zip(bank["echoed"][2:], shifts, strict=True)
        )
    else:
        result["clocks"], measured = read_work_clocks(arm["clocks"], a, b)
        if name == "moving":
            for setting in ("incoming", "outgoing", "standing", "moving"):
                optics.intersects(
                    measured[setting], optics.clock(earlier["clocks"][setting])
                )
            prior_bins, n = optics.history_counts(
                earlier["history_counts"], history, PERIOD_BOOKINGS
            )
            optics.intersects(
                bright["echoed"], binomial(optics.reflected_high(prior_bins), n)
            )
            count += 17
            assert bright["running"][1] < bright["echoed"][0]
            result["resolved_bright_reduction"] = (
                bright["echoed"][0] - bright["running"][1]
            )
            result["min_suppression_factor"] = (
                bright["echoed"][0] / bright["running"][1]
            )
        else:
            optics.intersects(bright["echoed"], bright["running"])
        result["frame"] = frame_reversal(arm["frame"], history)
        result["coin"] = coin_read(
            arm["coin"], history, optics.reflected_high(bank["echoed"])
        )
        count += (len(FRAMES) + 2) * 5 * len(history) + 4 * len(CLOCKS) + 26
    return result, count


def required_arms():
    return {
        *(("moving", m, sign) for m in (1, 2) for sign in (-1, 1)),
        ("zero", 0, 1),
        ("park", 2, 1),
        ("cut", 2, 1),
    }


def verify_launch(launch, history, prior):
    previous = {
        (row["magnitude"], row["orientation"]): row["winner"]
        for row in prior["extended"]
    }
    assert len(launch["arms"]) == 7
    actual = {
        (row["name"], row["magnitude"], row["orientation"]) for row in launch["arms"]
    }
    assert actual == required_arms()
    arms, budget = [], 0
    for arm in launch["arms"]:
        observed, coordinates = read_arm(arm, history, previous)
        arms.append(observed)
        budget += coordinates
    return arms, budget


def inputs():
    _, data = load(HERE / "records.json.gz")
    earlier, prior = load(PRIOR / "records.json.gz")
    routes_raw, routes = load(PRIOR / "routes.json.gz")
    assert data["prior_sha256"] == sha(earlier)
    assert data["route_sha256"] == sha(routes_raw) == prior["route_sha256"]
    assert data["design_sha256"] == sha((HERE / "DESIGN.md").read_bytes())
    for key in (
        "formation_excerpt_sha256",
        "gateway_sources_sha256",
        "earlier_exit_sha256",
    ):
        assert data[key] == prior[key]
    assert (data["K"], data["length"]) == (optics.K, optics.LENGTH)
    assert tuple(data[key] for key in ("shots", "clock_shots", "family")) == (
        optics.SHOTS,
        optics.CLOCK_SHOTS,
        optics.FAMILY,
    )
    assert tuple(data[key] for key in ("initial_store", "top", "duration")) == (
        INITIAL,
        TOP,
        DURATION,
    )
    assert data["seeds"] == [227039, 227041]
    routes = routes if isinstance(routes, list) else routes["routes"]
    resolved = {tuple(row["source"]): row for row in routes}
    older = {tuple(row["source"]): row for row in prior["donors"]}
    assert len(data["donors"]) == len(resolved) == len(older) == 2
    assert (
        resolved.keys()
        == older.keys()
        == {tuple(row["source"]) for row in data["donors"]}
    )
    return data, older, resolved


def summarize(group):
    word = {
        "store_deposit_steps": sorted({row["store_deposit_steps"] for row in group}),
        "observed_store_shift_support": sorted(
            {item for row in group for item in row["observed_store_shift_support"]}
        ),
        "echoed_upper_circular_bright": optics.span(
            row["echoed_joint_bright"] for row in group
        ),
        "running_upper_circular_bright": optics.span(
            row["running_joint_bright"] for row in group
        ),
        "echoed_bare_max_probability_difference_upper": max(
            row["echoed_bare_probability_upper"] for row in group
        ),
        "minimum_completed": min(row["min_completed"] for row in group),
    }
    if "clocks" in group[0]:
        word["clocks"] = {
            name: optics.span(row["clocks"][name] for row in group)
            for name in group[0]["clocks"]
        }
        word["frame"] = {}
        for orientation in sorted({row["leg"][2] for row in group}):
            all_frames = [row["frame"] for row in group if row["leg"][2] == orientation]
            received = [
                frame for frame in all_frames if frame["complete_forward_counts"]
            ]
            frame_summary = {
                "min_frame_received": min(
                    frame["complete_forward_counts"] for frame in all_frames
                ),
                "empty_conditional_cohorts": len(all_frames) - len(received),
                "max_corrected_original_start_probability_difference_upper": max(
                    frame["corrected_max_abs_original"][1] for frame in all_frames
                ),
            }
            if received:
                frame_summary.update(
                    {
                        name: optics.span(row[name] for row in received)
                        for name in (
                            "native_rung_mean_change",
                            "corrected_rung_mean_change",
                            "native_axial_probability_change",
                            "corrected_axial_probability_change",
                        )
                    }
                )
                frame_summary["min_native_probability_tv_lower"] = min(
                    row["native_probability_tv_lower"] for row in received
                )
                frame_summary["max_corrected_probability_difference_upper"] = max(
                    row["corrected_probability_max_upper"] for row in received
                )
            word["frame"][orientation] = frame_summary
        word["coin"] = {
            "rung_mean_change": optics.span(
                row["coin"]["rung_mean_change"] for row in group
            ),
            "max_rung_probability_difference_upper": max(
                row["coin"]["max_rung_probability_difference_upper"] for row in group
            ),
        }
    if "resolved_bright_reduction" in group[0]:
        word["min_resolved_bright_reduction"] = min(
            row["resolved_bright_reduction"] for row in group
        )
        word["min_suppression_factor"] = min(
            row["min_suppression_factor"] for row in group
        )
    return word


def read():
    data, earlier, routes = inputs()
    results, budget = [], 0
    for donor in data["donors"]:
        tag = tuple(donor["source"])
        prior, route = earlier[tag], routes[tag]
        assert donor["cycle"] == prior["cycle"] == route["cycle"]
        assert donor["history"] == prior["history"]
        assert donor["frame_link"] in route["links"]
        assert donor["frame_link"]["kind"] == "gateway"
        assert len(donor["stations"]) == len(prior["stations"]) == 2
        arms = []
        for station, hold in zip(donor["stations"], prior["stations"], strict=True):
            optics.ruler(station["ruler"])
            assert len(station["launches"]) == len(hold["launches"]) == 2
            for launch, previous in zip(
                station["launches"], hold["launches"], strict=True
            ):
                add, cost = verify_launch(launch, donor["history"], previous)
                arms.extend(add)
                budget += cost
        results.append(
            {
                "source": donor["source"],
                "frame_link": donor["frame_link"],
                "moving": {
                    m: summarize(
                        [row for row in arms if row["leg"][:2] == ("moving", m)]
                    )
                    for m in (1, 2)
                },
                **{
                    name: summarize([row for row in arms if row["leg"][0] == name])
                    for name in ("zero", "park", "cut")
                },
            }
        )
    assert budget <= optics.FAMILY
    return {"donors": results, "checked_scalar_budget": budget, "family": optics.FAMILY}


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))

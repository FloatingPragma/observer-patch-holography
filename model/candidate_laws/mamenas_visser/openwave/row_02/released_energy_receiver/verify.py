"""Verify the cold-receiver and switching-store records on complete starts."""

from fractions import Fraction
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from math import asin, pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROW = HERE.parent
DRIVE = ROW / "cyclic_drive_work"
spec = spec_from_file_location("cyclic_drive_counts", DRIVE / "verify.py")
work = module_from_spec(spec)
spec.loader.exec_module(work)
optical = work.optics
STAGES = ((32, 32), (128, 4), (1024, 1))
MODES = ("bare", "refocused", "running", "idle")
WIDTH = 16
INITIAL_SWITCH = 4096
RECEIVER_MAX = 2048
BOOKINGS = 40
KICKS = (-2, -1, 1, 2)
CLOCKS = {"receiver", "switch_loss", "support", "initial", "settled"}


def level_weight(counts):
    return counts[11] + counts[15]


def prepared_count(row):
    present = sum(row[3:])
    assert present > 0
    return present


def receiver_completed(row, duration, *, idle=False):
    available = prepared_count(row)
    completed = available - row[3]
    assert completed > 0
    if idle:
        assert row[3] == 0
        return completed
    expected = (1 - 2.0**-optical.CAP) ** (BOOKINGS * duration)
    optical.contains(work.binomial(completed, available), expected)
    return completed


def acquisition_grid(scans):
    assert len(scans) == len(STAGES)
    chosen = None
    budget = 0
    for index, (rows, (duration, stride)) in enumerate(zip(scans, STAGES, strict=True)):
        if index:
            span = 2 * STAGES[index - 1][1]
            low, high = max(0, chosen - span), min(RECEIVER_MAX, chosen + span)
        else:
            low, high = 0, RECEIVER_MAX
        assert [slot[0] for slot in rows] == list(range(low, high + 1, stride))
        panels = []
        for d, *counts in rows:
            assert optical.checked_sum(counts, WIDTH) == optical.SHOTS
            completed = receiver_completed(counts, duration)
            panels.append((Fraction(level_weight(counts), completed), -d))
            budget += 2
        chosen = -max(panels)[1]
    return chosen, budget


def history_bank(rows, history, *, idle=False):
    assert len(rows) == len(history)
    for row, event in zip(rows, history, strict=True):
        optical.checked_sum(row, WIDTH)
        if event[-1] == "arrival":
            assert row[0] == 0
        else:
            assert not any(row[1:])
    totals = tuple(map(sum, zip(*rows, strict=True)))
    assert sum(totals) == optical.SHOTS
    completed = receiver_completed(totals, STAGES[-1][0], idle=idle)
    return totals, completed


def tags_match(arm):
    tabs = arm["tags"]
    assert len(tabs) == 12
    m, d = arm["m"], arm["d"]
    assert m in (-2, -1, 0, 1, 2) and type(d) is int and 0 <= d <= RECEIVER_MAX
    for index, row in enumerate(tabs):
        hot, inner = divmod(index, 6)
        rung, line = divmod(inner, 2)
        assert row["rung"] == rung - 1 and row["line"] == 2 * line - 1
        assert row["charge_in"] == row["charge_out"] == 1
        assert (row["material_in"], row["support_in"]) == (m, 0)
        after = (0, m) if hot else (m, 0)
        assert (row["material_out"], row["support_out"]) == after
        assert sum(after) == m
        assert (row["receiver_before"], row["switch_before"]) == (0, INITIAL_SWITCH)
        assert (row["receiver_after"], row["switch_after"]) == (
            d * hot,
            INITIAL_SWITCH - d * hot,
        )
        assert row["receiver_after"] + row["switch_after"] == INITIAL_SWITCH
    return [(r["receiver_after"], r["support_out"]) for r in tabs]


def branch_counts(arm, history):
    records = arm["readout"]
    assert set(records) == set(MODES)
    raw = {}
    for mode, rows in records.items():
        bins, complete = history_bank(rows, history, idle=mode == "idle")
        raw[mode] = (bins, complete, work.binomial(level_weight(bins), complete))
    agreement = work.agreement(records["bare"], records["refocused"])
    optical.intersects(raw["bare"][2], raw["refocused"][2])
    return raw, agreement[1]


def verify_selection(current, prior, original_history):
    """Check that the enrolled preparation rates agree with the earlier branch."""
    prior_rows = prior["readout"]["echoed"]
    assert len(current) == len(prior_rows) == len(original_history)

    def agree(new, old):
        bright = optical.reflected_high(old)
        for seen, expected in zip(
            (*new[:3], sum(new[3:])),
            (old[0], old[1], sum(old[2:]) - bright, bright),
            strict=True,
        ):
            optical.intersects(
                work.binomial(seen, optical.SHOTS),
                work.binomial(expected, optical.SHOTS),
            )

    for new, old in zip(current, prior_rows, strict=True):
        agree(new, old)
    agree(tuple(map(sum, zip(*current))), tuple(map(sum, zip(*prior_rows))))
    return 8 * (len(current) + 1)


def winding_records(reads, m, bins):
    expected = {
        "before_material": (m, prepared_count(bins)),
        "before_support": (0, prepared_count(bins)),
        "cold_material": (m, sum(bins[4:10])),
        "cold_support": (0, sum(bins[4:10])),
        "hot_material": (0, sum(bins[10:])),
        "hot_support": (m, sum(bins[10:])),
    }
    assert set(reads) == set(expected)
    result = {}
    for name, (winding, selected) in expected.items():
        raw = reads[name]
        if raw is None:
            assert selected == 0
            result[name] = None
            continue
        n = [row[1] + row[2] for row in raw["quadratures"]]
        if not any(n):
            for row in raw["quadratures"]:
                assert optical.checked_sum(row, 3) == optical.SHOTS
            assert selected == 0
            result[name] = None
            continue
        seen, _ = optical.material_wavelength(raw, 10)
        assert seen == winding
        for count in n:
            optical.intersects(
                work.binomial(count, optical.SHOTS),
                work.binomial(selected, optical.SHOTS),
            )
        result[name] = seen
    return result


def quote_clocks(entries, gap, bright, eta, m, bins):
    assert set(entries) == CLOCKS
    clocks = {name: optical.clock(record) for name, record in entries.items()}
    for name, count in (
        ("initial", prepared_count(bins)),
        ("settled", level_weight(bins)),
    ):
        optical.common(
            [
                optical.admission_interval(count, optical.SHOTS),
                *optical.enrollment_rates(
                    (row for bank in entries[name]["reads"].values() for row in bank),
                    optical.CLOCK_SHOTS,
                ),
            ]
        )
    for name in ("receiver", "switch_loss", "support"):
        assert all(
            rows[0][0] == rows[1][0] == 0 for rows in entries[name]["reads"].values()
        )
    freq = gap * optical.WAVELENGTH_UNIT
    for name in ("receiver", "switch_loss"):
        optical.contains(clocks[name], freq)
    optical.contains(clocks["support"], 0.0)
    assert bright[0] > 0
    phase_tolerance = 2 * asin(2 * sin(eta / 2) / sqrt(bright[0]))
    detected = optical.add(clocks["receiver"], clocks["support"])
    scheduled = optical.difference(clocks["initial"], clocks["settled"])
    optical.intersects(
        scheduled, optical.add(detected, (-phase_tolerance, phase_tolerance))
    )
    ledger = optical.difference(detected, clocks["switch_loss"])
    optical.contains(ledger, 0.0)
    residual = optical.difference(scheduled, ledger)
    if m:
        assert min(clocks["receiver"][0], scheduled[0], residual[0]) > 0
    else:
        optical.contains(clocks["receiver"], 0.0)
        optical.contains(scheduled, 0.0)
    return {
        "receiver_gain": clocks["receiver"],
        "switch_loss": clocks["switch_loss"],
        "support_gain": clocks["support"],
        "scheduled_drop": scheduled,
        "receiver_and_support_minus_switch_loss": ledger,
        "unaccounted_if_scheduled_drop_also_assigned": residual,
        "detuning_radius": phase_tolerance,
        "raw_clocks": clocks,
    }


def work_arm(arm, history, precedent):
    leg = (arm["name"], arm["m"])
    name, m = leg
    assert name in ("moving", "standing", "cut")
    cost = len(history) * len(MODES) * WIDTH
    if name == "cut":
        assert m == 2 and not arm["scan"]
        assert arm["eta"] == 0.0
    else:
        if name == "standing":
            assert m == 0
        else:
            assert m in KICKS
        assert abs(arm["eta"] - pi / (2 * STAGES[-1][0])) < optical.ROUNDING
        selected, scan_cost = acquisition_grid(arm["scan"])
        assert selected == arm["d"]
        if m == 0:
            assert arm["d"] == 0
        cost += scan_cost

    tagged = tags_match(arm)
    data, agreement = branch_counts(arm, history)
    for mode in MODES:
        cost += verify_selection(arm["readout"][mode], precedent, history)
    observed = {
        terminal
        for mode in ("refocused", "running")
        for terminal, counts in zip(tagged, data[mode][0][4:], strict=True)
        if counts
    }
    assert observed
    if name == "cut":
        assert all(not any(value[0][10:]) for value in data.values())
        assert observed == {(0, 0)}
    else:
        assert (arm["d"], m) in observed
    widest = max(data[mode][2][1] for mode in ("running", "idle"))
    result = {
        "leg": leg,
        "chosen_receiver_steps": arm["d"],
        "observed_receiver_steps_and_support": sorted(observed),
        "min_completed": min(row[1] for row in data.values()),
        "raw_probability_bare_vs_refocused_upper": agreement,
        "bright": {mode: row[2] for mode, row in data.items()},
        "raw_counts": {mode: level_weight(row[0]) for mode, row in data.items()},
    }
    if name != "cut":
        result["windings"] = winding_records(arm["windings"], m, data["refocused"][0])
        cost += 24
        result["clocks"] = quote_clocks(
            arm["clocks"],
            arm["d"],
            data["refocused"][2],
            arm["eta"],
            m,
            data["refocused"][0],
        )
        if name == "moving":
            assert widest < data["refocused"][2][0]
            result["min_reduction_vs_shut_schedules"] = data["refocused"][2][0] / widest
            prior = {
                key: optical.clock(precedent["clocks"][key])
                for key in ("standing", "moving")
            }
            clocks = result["clocks"]["raw_clocks"]
            optical.intersects(clocks["initial"], prior["moving"])
            optical.intersects(clocks["settled"], prior["standing"])
        else:
            for mode in ("running", "idle"):
                optical.intersects(data[mode][2], data["refocused"][2])
        cost += 4 * len(CLOCKS) + 20
    return result, cost


def read_launch(launch, original, history):
    assert len(launch["arms"]) == 6
    keys = {(r["name"], r["m"]) for r in launch["arms"]}
    assert keys == {("standing", 0), ("cut", 2), *(("moving", m) for m in KICKS)}
    old = {(r["name"], r["magnitude"] * r["orientation"]): r for r in original["arms"]}
    results, budget = [], 0
    recorded = {(r["name"], r["m"]): r for r in launch["arms"]}
    assert recorded["cut", 2]["d"] == recorded["moving", 2]["d"]
    for arm in launch["arms"]:
        older = old["moving", arm["m"]] if arm["m"] else old["zero", 0]
        checked, cost = work_arm(arm, history, older)
        results.append(checked)
        budget += cost
    return results, budget


def inputs():
    _, data = work.load(HERE / "records.json.gz")
    older, previous = work.load(DRIVE / "records.json.gz")
    assert data["prior_sha256"] == sha256(older).hexdigest()
    assert (
        data["design_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    assert data["seeds"] == [227183, 227197]
    assert tuple(
        data[key] for key in ("K", "length", "cap", "family", "shots", "clock_shots")
    ) == (
        optical.K,
        optical.LENGTH,
        optical.CAP,
        optical.FAMILY,
        optical.SHOTS,
        optical.CLOCK_SHOTS,
    )
    assert tuple(map(tuple, data["stages"])) == STAGES
    for key in (
        "formation_excerpt_sha256",
        "gateway_sources_sha256",
        "earlier_exit_sha256",
    ):
        assert data[key] == previous[key]
    donors = {tuple(row["source"]): row for row in previous["donors"]}
    assert len(donors) == len(data["donors"]) == 2
    assert set(donors) == {tuple(new["source"]) for new in data["donors"]}
    return data, donors


def summarize(rows):
    summary = {
        "winner_steps": sorted({row["chosen_receiver_steps"] for row in rows}),
        "observed_receiver_steps_and_support": sorted(
            {
                tuple(result)
                for row in rows
                for result in row["observed_receiver_steps_and_support"]
            }
        ),
        "bright_conditional": {
            mode: optical.span(row["bright"][mode] for row in rows) for mode in MODES
        },
        "total_joint_hot_upper_counts": {
            mode: sum(row["raw_counts"][mode] for row in rows) for mode in MODES
        },
        "minimum_completed": min(row["min_completed"] for row in rows),
        "raw_probability_bare_vs_refocused_upper": max(
            row["raw_probability_bare_vs_refocused_upper"] for row in rows
        ),
    }
    if "clocks" in rows[0]:
        summary["independent_windings"] = {
            name: sorted(
                {row["windings"][name] for row in rows}, key=lambda x: (x is None, x)
            )
            for name in rows[0]["windings"]
        }
        summary["maximum_detuning_radius"] = max(
            row["clocks"]["detuning_radius"] for row in rows
        )
        summary["energy_records"] = {
            name: optical.span(row["clocks"][name] for row in rows)
            for name in rows[0]["clocks"]
            if name not in ("detuning_radius", "raw_clocks")
        }
    if "min_reduction_vs_shut_schedules" in rows[0]:
        summary["min_bright_reduction_vs_running_or_idle"] = min(
            row["min_reduction_vs_shut_schedules"] for row in rows
        )
    return summary


def read():
    data, past = inputs()
    budget = 0
    results = []
    for donor in data["donors"]:
        prior = past[tuple(donor["source"])]
        assert donor["cycle"] == prior["cycle"] and donor["history"] == prior["history"]
        assert len(donor["stations"]) == len(prior["stations"]) == 2
        reports = []
        for station, previous in zip(donor["stations"], prior["stations"], strict=True):
            optical.ruler(station["ruler"])
            assert len(station["launches"]) == len(previous["launches"]) == 2
            for launch, last in zip(
                station["launches"], previous["launches"], strict=True
            ):
                arms, cost = read_launch(launch, last, donor["history"])
                reports.extend(arms)
                budget += cost
        results.append(
            {
                "source": donor["source"],
                "moving": {
                    m: summarize(
                        [
                            row
                            for row in reports
                            if row["leg"][0] == "moving" and abs(row["leg"][1]) == m
                        ]
                    )
                    for m in (1, 2)
                },
                **{
                    label: summarize([row for row in reports if row["leg"][0] == label])
                    for label in ("standing", "cut")
                },
            }
        )
    assert budget <= optical.FAMILY
    return {
        "donors": results,
        "checked_scalar_budget": budget,
        "family": optical.FAMILY,
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))

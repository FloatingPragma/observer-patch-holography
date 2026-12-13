"""Look up a v4 energy comparison by LDC group and one-based entry or native issuer."""

import argparse
from hashlib import sha256
import json
from math import cos, floor, hypot, sqrt

import numpy as np

from ...dynamics import RATE
from . import contact_coverage as contacts
from .arrivals import unpack
from .eligible import HERE, PIN, require
from .formation_cost import summary


def total(s, m, f):
    """Sum over s separate sharp tests. Incoming f is oriented double to vacancy."""
    return (s - m) * summary(f, False)["excess"] + m * summary(f, True)["excess"]


def profile(s, m):
    if not 0 <= m <= s or not 1 <= s <= 7:
        raise ValueError("Not a published footprint size or outcome")
    fixed = {str(f): total(s, m, f) for f in (0, -1)}
    best = 0.0
    fields = []
    if 0 < m < s:
        d = RATE * (s - 2 * m) / (2 * sqrt(m * (s - m)))
        k = floor(36 * d - 1.5)
        best = min(total(s, m, k), total(s, m, k + 1))
        fields = [f for f in (k, k + 1) if abs(total(s, m, f) - best) < 1e-13]
    w_min = hypot(RATE, 1 / 72)
    return dict(
        separate_sharp_means_sum=fixed,
        same_integer_field_infimum=best,
        minimizing_fields=fields,
        arbitrary_independent_fields_infimum=0,
        finite_upper=None,
        independent_sharp_sum_sd=sqrt(s) * RATE,
        fresh_coherent_sum_lower=s * (RATE + w_min),
        fresh_marked_unselected_sum_lower=s * w_min,
    )


def statistics(groups):
    shapes = seams = moved = mixed = balanced = releases = incomplete = 0
    loose = exact = 0.0
    p = summary(0, True)["excess"] - summary(0, False)["excess"]
    for name, g in groups.items():
        if name.startswith("shape/"):
            s = g["size"]
            for m, n in enumerate(g["by_moved"]):
                shapes += n
                seams += s * n
                moved += m * n
                if 0 < m < s:
                    mixed += n
                if 2 * m == s:
                    balanced += n
                loose += s * n * p
                exact += n * abs(total(s, m, 0) - total(s, m, -1))
        else:
            releases += g["count"]
            incomplete += g["without_complete_shape"]
    return dict(
        footprints=shapes,
        strict_members=seams,
        nonzero=moved,
        mixed=mixed,
        balanced=balanced,
        releases=releases,
        without_complete_shape=incomplete,
        mean_width_size_only=loose / shapes,
        mean_width_with_records=exact / shapes,
        fraction_removed=1 - exact / loose,
    )


def decode(blob, group, ordinal):
    s = group["size"]
    pos = s * (ordinal - 1)
    start = group["byte_offset"] + pos // 8
    word = int.from_bytes(blob[start : start + 2], "little")
    return (word >> (pos % 8)) & ((1 << s) - 1)


def release_rows(blob, group):
    return np.frombuffer(
        blob, "<u4", count=8 * group["count"], offset=group["byte_offset"]
    ).reshape(-1, 8)


def address(code):
    return (
        None if code == 0 else dict(group=f"shape/{code >> 24}", entry=code % (1 << 24))
    )


def single(moved):
    return dict(
        launch="UL" if moved else "LU",
        sharp_infimum=0,
        finite_upper=None,
        incoming_field={str(f): summary(f, moved) for f in (0, -1)},
        sharp_sd=RATE,
        native_gap_lower=2 * hypot(RATE, 1 / 72),
        fresh_coherent_lower=RATE + hypot(RATE, 1 / 72),
    )


def booked(delta):
    if delta:
        examples = {}
        for f in (0, -1):
            cost = contacts.cost(delta, f)
            examples[str(f)] = {k: cost[k] for k in ("gap", "excess", "p1", "p2")}
        return dict(
            reader="charge",
            delta=delta,
            release_field=examples,
            native_gap_lower=2 * hypot(RATE, (abs(delta) % 2) * abs(delta) / 216),
            sharp_sd=RATE,
            sharp_infimum=0,
            finite_upper=None,
        )
    return dict(
        reader="load",
        delta=0,
        gap=2 * RATE,
        excess=RATE,
        sharp_sd=RATE,
        any_fixed_field=True,
        p1=0.5,
        p2=1.0,
    )


def by_labels(labels):
    from .contact_refine import status

    mode = status(labels)
    if mode == "double":
        return dict(reason="A double is outside the release domain.")
    if mode == "same_readings":
        if labels == "CC":
            return dict(
                reason="The two colours cannot be distinguished here.",
                sharp_product_alternatives=[0.0, RATE],
            )
        return dict(
            reason="One accessible word. No transition on this pair.",
            one_word_excess=0.0,
        )
    a, b = labels
    return dict(pair=booked(contacts.Q[b] - contacts.Q[a]))


def contact(group, entry, source=None):
    from . import contact_refine as refine
    from . import energy_contacts as cache

    if group.startswith("strict/"):
        return dict(pair=single(group != "strict/0"))
    if group in {"boundary", "abstained"}:
        return dict(reason=contacts.route(group, 0)["reason"])
    if source:
        x = refine.lookup(group, entry - 1, *source)
        x.pop("ordinal")
        return dict(records=x, **by_labels(x["labels"]))
    if cache.PATH.exists():
        labels = cache.pair(group, entry)
        return dict(labels=labels, **by_labels(labels))
    if group == "quiet":
        return dict(
            reason="Need both settled load and charge records. Build the optional contact cache or supply --quiet-data."
        )
    selectors = {
        "formed_to_third/-3": refine.third_eligible,
        "formed_to_third/0": refine.neutral_eligible,
        "held_to_nonsingle/0": refine.held_eligible,
    }
    if group == "held_to_held/0":
        return dict(
            reason="Equal charges, unresolved labels.",
            sharp_product_alternatives=[0.0, RATE],
        )
    if group in selectors:
        if not selectors[group](entry - 1):
            return dict(
                reason="Outside isolated comparison. Double or no label contrast on this reader."
            )
    elif not contacts.route(group, 1)["eligible_lower"]:
        return dict(reason=contacts.route(group, 1)["reason"])
    return dict(pair=booked(int(group.split("/")[1])))


def duration_panels(index, groups, study):
    """Join the two field settings without pooling preparations or units."""
    require(
        study["level_202_manifest"] == PIN
        and study["inputs"]["energy_index.json"] == sha256(index).hexdigest(),
        "duration source",
    )
    require(
        study["groups"]
        == {
            k: dict(count=g["count"], panels=list(g["panels"]))
            for k, g in groups.items()
            if k.startswith("release/")
        },
        "duration coverage",
    )
    result = {}
    for name, data in study["groups"].items():
        result[name] = {}
        for key in data["panels"]:
            panel = groups[name]["panels"][key]
            r = study["panels"][key]
            require(r["lift_minimum"] == panel["minimum_mean_interval"], "launch bound")
            c = r["closure"]
            result[name][key] = dict(
                **panel,
                conserved_duration_excess_interval=r["excess_per_sweep"],
                sweep_generator_distance_lower=r["any_log_distance_lower"],
                return_probability=dict(
                    lower_home_count_2=c["home"],
                    lower_home_radius=c["home_radius"],
                    full_arrangement_count_18=c["sharp_9"],
                    full_arrangement_radius=c["sharp_9_radius"],
                ),
            )
    return result


def add_sweep_comparison(panels, action, timing):
    """Attach follow-ups only where the same setting and calibrated clock apply."""
    require(
        action["manifest_sha256"] == PIN
        and action["inputs"]["lapse.json"] == sha256(timing).hexdigest()
        and action["matched_counts_per_sweep"] == 2
        and action["absolute_rest_energy"] is None
        and {key for group in panels.values() for key in group}
        == set(action["panels"]),
        "sweep source",
    )
    for group in panels.values():
        for key, data in group.items():
            setting = action["panels"][key]
            data["bounded_sweep"] = {
                label: dict(
                    excess_interval=setting[label]["sweep_excess"],
                    lower_at_A_count_10=setting[label]["lower_A_10"],
                    observed_fraction=setting[label]["yes_A_10"] / action["trials"],
                    frequency_radius=action["frequency_radius"],
                )
                for label in ("sharp", "plus", "minus")
            }


def add_neutral_comparison(panels, study, meta):
    """Attach a separate charge test without changing the release or energy labels."""
    roster = (HERE / "eligible.json").read_bytes()
    require(
        study["manifest_sha256"] == PIN
        and study["eligible_sha256"]
        == meta["files"]["eligible.json"]
        == sha256(roster).hexdigest()
        and study["long_sha256"] == json.loads(roster)["source_sha256"]
        and study["issuers"] == meta["statistics"]["releases"]
        and set(study["panels"]) == {key for group in panels.values() for key in group},
        "neutral source",
    )
    for name, group in panels.items():
        for key, data in group.items():
            trial = study["panels"][key]
            require(
                trial["issuers"] == meta["groups"][name]["count"]
                and trial["gate_reference"] == data["gate_reference"]
                and trial["count"] in (3, 4)
                and abs(2 * trial["sharp"] - trial["even"] - trial["odd"]) < 1e-12,
                "neutral setting",
            )
            data["neutral_order"] = {
                k: trial[k]
                for k in (
                    "count",
                    "sharp",
                    "even",
                    "odd",
                    "sharp_minus_even",
                    "inferred_odd_weight",
                )
            }


def add_duration_calibration(panels, duration, order, timing):
    require(
        duration["manifest_sha256"] == PIN
        and duration["neutral_order_sha256"] == sha256(order).hexdigest()
        and duration["lapse_sha256"] == sha256(timing).hexdigest()
        and duration["absolute_rest_energy"] is None
        and duration["units"] == "radians per continuing count of A"
        and set(duration["panels"])
        == {key for group in panels.values() for key in group},
        "order calibration",
    )
    for group in panels.values():
        for key, data in group.items():
            p = duration["panels"][key]
            require(
                p["gate_reference"] == data["gate_reference"]
                and abs(p["even"] + p["odd"] - 2 * p["sharp"]) < 1e-12,
                "order duration",
            )
            data["order_duration"] = {
                k: p[k]
                for k in (
                    "sharp",
                    "even",
                    "odd",
                    "radius",
                    "contrast_lower",
                    "phase_pi_over_three",
                    "charge_to_duration_radius",
                )
            } | {
                "units": duration["units"],
                "charge_frequency_error": duration["charge_frequency_error"],
            }


def add_charge_energy(panels, study, timing, meta):
    """Join the stationary reference and the two-question charge follow-up."""
    source = (HERE.parent / "slice202/long_13952.json").read_bytes()
    configurations = json.loads(source)["panels"]
    require(
        study["manifest_sha256"] == PIN
        and study["release"] == meta["release"]
        and study["run"] == meta["run"]
        and study["inputs"]
        == {
            "consensus/lapse.json": sha256(timing).hexdigest(),
            "rest_reference/beat.json": meta["files"]["beat.json"],
            "slice202/long_13952.json": sha256(source).hexdigest(),
        }
        and study["absolute_rest_energy"] is None
        and study["duration_units"] == "radians per continuing count of A"
        and study["rates"] == ["yes", "yes_yes_7", "no_yes_7", "no_yes_8", "no_yes_9"]
        and set(study["panels"])
        == set(configurations)
        == {key for group in panels.values() for key in group},
        "charge energy source",
    )
    for name, group in panels.items():
        for key, data in group.items():
            comparison = study["panels"][key]
            setting = comparison["setting"]
            trial = comparison["trials"]["sharp"]
            require(
                setting
                == {
                    k: configurations[key][k]
                    for k in ("charge_A", "write_AH", "birth_first", "gate_reference")
                }
                and setting["gate_reference"] == data["gate_reference"]
                and setting["write_AH"] == meta["groups"][name]["write_AH"]
                and comparison["phase_gap_per_sweep"] == data["stationary_gap"]
                and len(trial["rates"]) == len(study["rates"])
                and abs(trial["predicted_at_5"] - trial["read_at_5"])
                <= comparison["held_radius"],
                "charge energy setting",
            )
            data["charge_energy"] = dict(
                units=study["duration_units"],
                sharp_excess=trial["excess"],
                excess_radius=comparison["excess_radius"],
                low_duration_gap=comparison["low_duration_gap"],
                gap_radius=2 * comparison["duration_radius"],
                rates=dict(zip(study["rates"], trial["rates"], strict=True)),
                per_rate_error=study["per_rate_error"],
                held_no_yes_5=trial["predicted_at_5"],
                simulated_no_yes_5=trial["read_at_5"],
                held_radius=comparison["held_radius"],
            )


def add_transition(panels, clock, charge, meta):
    """Use the same panel with a separate stationary, coherently timed probe."""
    require(
        clock["manifest_sha256"] == PIN
        and clock["run"] == meta["run"]
        and clock["release"] == meta["release"]
        and clock["charge_energy_sha256"] == sha256(charge).hexdigest()
        and set(clock["panels"]) == {k for group in panels.values() for k in group},
        "transition source",
    )
    for group in panels.values():
        for key, data in group.items():
            study = clock["panels"][key]
            m = study["initial"]["read"]
            duration = data["charge_energy"]["low_duration_gap"]
            rows = []
            for trial in study["comparisons"]:
                n = trial["sweeps"]
                plus, minus = trial["plus"]["read"], trial["minus"]["read"]
                require(
                    abs(plus + minus - m) < 1e-8
                    and abs(plus - minus - m * cos(n * data["stationary_gap"])) < 1e-8
                    and abs(trial["duration_prediction"] - m * cos(2 * n * duration))
                    < 1e-10,
                    "transition setting",
                )
                rows.append(
                    dict(
                        sweeps=n,
                        plus=plus,
                        minus=minus,
                        phase_contrast=m * cos(n * data["stationary_gap"]),
                        duration_contrast=trial["duration_prediction"],
                    )
                )
            data["transition_control"] = dict(
                preparation="Lowest even mode, coherently timed upper test at B",
                units="Lowest odd weight per simulated attempt, two counts per sweep",
                port_radius=0.000783,
                comparisons=rows,
            )


def add_switch(panels, study, charge, clock, meta):
    """Separate timing controls on supplied stationary preparations."""
    settings = json.loads(charge)["panels"]
    require(
        study["manifest_sha256"] == PIN
        and study["release"] == meta["release"]
        and study["run"] == meta["run"]
        and study["inputs"]
        == {
            "charge_energy.json": sha256(charge).hexdigest(),
            "transition_clock.json": sha256(clock).hexdigest(),
        }
        and study["sweeps"] == [1, 22, 23]
        and set(study["panels"]) == {key for group in panels.values() for key in group},
        "switch source",
    )
    for group in panels.values():
        for key, data in group.items():
            panel = study["panels"][key]
            ref = data["charge_energy"]
            rows = data["transition_control"]["comparisons"]
            require(
                panel["setting"] == settings[key]["setting"]
                and all(
                    abs(panel["odd"][name] - panel["even"][name] - panel[name + "_gap"])
                    < 1e-10
                    for name in ("phase", "duration")
                )
                and abs(panel["phase_gap"] - data["stationary_gap"]) < 1e-10
                and abs(panel["duration_gap"] - 2 * ref["low_duration_gap"])
                <= 2 * ref["gap_radius"]
                and abs(
                    panel["phase_gap"] - panel["duration_gap"] - panel["correction"]
                )
                < 1e-10
                and [row["sweeps"] for row in rows] == study["sweeps"]
                and all(
                    abs(pred - row["phase_contrast"]) < 1e-8
                    for pred, row in zip(panel["predictions"], rows, strict=True)
                ),
                "switch setting",
            )
            for parity in ("even", "odd"):
                line = panel[parity]
                a, b = line["visits"]
                require(
                    abs(line["work"] - (b["mean"] - a["mean"])) < 1e-10
                    and abs(line["duration"] - a["mean"] - b["mean"]) < 1e-10
                    and abs(line["phase"] - a["angle"] - b["angle"]) < 1e-10
                    and all(
                        abs(visit["mean"] - visit["direct"]) < 1e-10 for visit in (a, b)
                    ),
                    "switch work",
                )
            data["stationary_switch"] = dict(
                preparation="Fresh lowest phase mode in each upper/vacancy parity",
                units="Radians at first switch, gaps in radians per two-count sweep",
                first_switch_even=panel["even"]["work"],
                first_switch_odd=panel["odd"]["work"],
                phase_gap_per_sweep=panel["phase_gap"],
                duration_gap_per_sweep=panel["duration_gap"],
                phase_minus_duration_per_sweep=panel["correction"],
                position_error=1e-6,
                first_switch_radius=0.000184,
                phase_gap_radius=0.000491,
                duration_gap_radius=0.000368,
                phase_minus_duration_radius=0.000859,
                assumptions="Exact calibrated contacts and specified stationary preparations",
                reference="rest_reference/switch_action.md",
            )


def add_lift(panels, study, charge, switch, meta):
    """Attach the charge-only estimate of the bounded sweep excess."""
    require(
        study["manifest_sha256"] == PIN
        and study["release"] == meta["release"]
        and study["run"] == meta["run"]
        and study["absolute_rest_energy"] is None
        and study["inputs"]
        == {
            "charge_energy.json": sha256(charge).hexdigest(),
            "switch_action.json": sha256(switch).hexdigest(),
        }
        and set(study["panels"]) == {k for group in panels.values() for k in group},
        "charge lift source",
    )
    calibration = json.loads(charge)
    source = calibration["panels"]
    budget = 2 * calibration["per_rate_error"] + 2 * (0.17**10 + 1e-10)
    for group in panels.values():
        for key, data in group.items():
            panel = study["panels"][key]
            q = np.array(panel["phase_per_sweep"])
            sharp = panel["trials"]["sharp"]
            a, b = data["bounded_sweep"]["sharp"]["excess_interval"]
            expected = (q - q[0]) @ source[key]["trials"]["sharp"]["populations"]
            require(
                panel["setting"] == source[key]["setting"]
                and q.shape == (6,)
                and 0 <= q.min()
                and q.max() < 3.5
                and q[0] == q.min()
                and 0 < panel["phase_radius"] < 0.0003
                and abs(q[3] - q[0] - data["stationary_gap"]) < 1e-10
                and abs(expected - sharp["excess"]) < 1e-10
                and 0 < panel["excess_radius"] < 0.01
                and abs(sharp["excess"] - sharp["direct"]) <= panel["excess_radius"]
                and a <= sharp["direct"] <= b,
                "charge lift setting",
            )
            # The very same five frequencies enter both estimates. Subtract
            # their coefficients before propagating their common uncertainty.
            ref = source[key]
            response = np.vstack([np.ones(6), ref["response"][:5]])
            price = q - 2 * np.array(ref["duration_per_count"])
            weights = np.linalg.solve(response.T, price - price[0])
            contrast = float(weights @ np.r_[1, ref["trials"]["sharp"]["rates"]])
            radius = (
                2 * panel["phase_radius"]
                + 4 * ref["duration_radius"]
                + float(np.linalg.norm(weights[1:], 1)) * budget
                + 1e-9
            )
            require(
                abs(contrast - sharp["excess"] + 2 * ref["trials"]["sharp"]["excess"])
                < 1e-10
                and np.linalg.norm(response.T @ weights - (price - price[0]), np.inf)
                < 1e-12,
                "paired charge excess",
            )
            data["charge_lift"] = dict(
                units="radians per two continuing counts",
                preparation="Sharp release above its lowest bounded sweep line",
                sharp_excess=sharp["excess"],
                excess_radius=panel["excess_radius"],
                line_excesses=(q - q[0]).tolist(),
                sweep_minus_duration_excess=contrast,
                paired_radius=radius,
                paired_reference="rest_reference/paired_excess.md",
                line_order="Even then odd under upper and vacancy exchange, increasing within each",
                line_excess_radius=2 * panel["phase_radius"],
                assumptions="Calibrated contacts, charge histories and stationary controls",
                absolute_rest_energy=None,
                reference="rest_reference/charge_lift.md",
            )


class Catalogue:
    def __init__(self):
        index = (HERE / "energy_index.json").read_bytes()
        self.meta = json.loads(index)
        self.blob = (HERE / "energy_index.bin").read_bytes()
        require(
            self.meta["manifest_sha256"] == PIN
            and self.meta["directory_sha256"] == contacts.DIGEST,
            "release",
        )
        require(sha256(self.blob).hexdigest() == self.meta["sha256"], "overlay digest")
        self.groups = self.meta["groups"]
        timing = (HERE.parent / "consensus/lapse.json").read_bytes()
        self.two_link = duration_panels(index, self.groups, json.loads(timing))
        action = json.loads((HERE.parent / "consensus/three_way.json").read_bytes())
        add_sweep_comparison(self.two_link, action, timing)
        order = (HERE / "neutral_order.json").read_bytes()
        add_neutral_comparison(self.two_link, json.loads(order), self.meta)
        duration = json.loads((HERE / "order_duration.json").read_bytes())
        add_duration_calibration(self.two_link, duration, order, timing)
        charge = (HERE / "charge_energy.json").read_bytes()
        add_charge_energy(self.two_link, json.loads(charge), timing, self.meta)
        clock = (HERE / "transition_clock.json").read_bytes()
        add_transition(self.two_link, json.loads(clock), charge, self.meta)
        switch = (HERE / "switch_action.json").read_bytes()
        add_switch(self.two_link, json.loads(switch), charge, clock, self.meta)
        lift = json.loads((HERE / "charge_lift.json").read_bytes())
        add_lift(self.two_link, lift, charge, switch, self.meta)
        self.releases = {
            k: release_rows(self.blob, v)
            for k, v in self.groups.items()
            if k.startswith("release/")
        }

    def issuer(self, native):
        for k, rows in self.releases.items():
            i = int(np.searchsorted(rows[:, 0], native))
            if i < len(rows) and rows[i, 0] == native:
                return self.lookup(k, i + 1)
        raise ValueError("Issuer outside eligible set")

    def lookup(self, group, entry, source=None):
        g = self.groups.get(group)
        n = g["count"] if g else contacts.COUNTS.get(group, 0)
        if type(entry) is not int or not 1 <= entry <= n:
            raise ValueError("Unknown group or entry outside catalogue")
        ans = dict(
            group=group,
            entry=entry,
            scope=self.meta["scope"],
            units=self.meta["units"],
            absolute_rest_energy=None,
            species=None,
        )
        if group in self.releases:
            a, link, rank, h, b, *tags = map(int, self.releases[group][entry - 1])
            arrival = [unpack(t) if t < 2**31 else None for t in tags]
            ans.update(
                owners_A_H_B=[a, h, b],
                observer_0_initial_reports=arrival,
                shape=address(link),
                member=rank or None,
                isolated_AH=single(g["write_AH"] != 0),
                two_link=self.two_link[group],
                two_link_scope=(
                    "Separate gate settings. Duration excess and the minimum over "
                    "sweep generators measure different quantities. Return probabilities "
                    "use calibrated visit phases. Radii cover sampling and filtering "
                    "under that calibration. Neutral order uses lower-at-A probabilities on fresh copies. "
                    "Order duration is a calibrated mean per count, with no rest reference. "
                    "Charge energy is relative to the lowest duration line per count. "
                    "Stationary switch uses separate simulated controls. See rest_reference/energy_index.md."
                ),
            )
        elif g:
            mask = decode(self.blob, g, entry)
            s = g["size"]
            m = mask.bit_count()
            linked = []
            for k, rows in self.releases.items():
                code = (int(group.split("/")[1]) << 24) + entry
                for i in np.flatnonzero(rows[:, 1] == code):
                    linked.append(
                        dict(
                            group=k,
                            entry=int(i + 1),
                            issuer=int(rows[i, 0]),
                            member=int(rows[i, 2]),
                        )
                    )
            ans.update(
                shape=g["shape"],
                nonzero=m,
                size=s,
                outcomes=["UL" if mask & (1 << i) else "LU" for i in range(s)],
                separate_tests=self.meta["profiles"][f"{s}/{m}"],
                per_outcome={
                    x["launch"]: x
                    for x in (
                        single(j) for j in sorted({(mask >> i) & 1 for i in range(s)})
                    )
                },
                releases=linked,
            )
        else:
            ans.update(contact(group, entry, source))
        return ans


def main():
    from pathlib import Path

    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--group")
    mode.add_argument("--issuer", type=int)
    p.add_argument("--entry", type=int)
    p.add_argument(
        "--quiet-data",
        nargs=4,
        type=Path,
        metavar=("DIRECTORY", "CONTACTS", "LINKS", "HOMES"),
    )
    args = p.parse_args()
    if (args.group is None) != (args.entry is None):
        p.error("Give --group and --entry together")
    c = Catalogue()
    try:
        if args.issuer is not None:
            result = c.issuer(args.issuer)
        elif args.group is not None:
            result = c.lookup(args.group, args.entry, args.quiet_data)
        else:
            result = c.meta["statistics"]
    except ValueError as err:
        p.error(str(err))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

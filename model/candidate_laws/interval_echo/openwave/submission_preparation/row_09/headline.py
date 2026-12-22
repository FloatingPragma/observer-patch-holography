"""Replay the signed-probe and pre-opening light comparisons using live packet inputs."""

from fractions import Fraction
from hashlib import sha256
import json
from math import cos, isclose, pi, sin, sqrt
from pathlib import Path
import runpy


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read_json(base, name):
    return json.loads((base / name / "results.json").read_bytes())


def check(base):
    prior = read_json(base, "link_aperture")["panels"]
    observations = read_json(base, "charge_current")["settings"]
    require(
        [s["dwell_in_pi_units"] for s in observations] == ["8/31", "16/31"],
        "Lost probe exposure",
    )
    for run in observations:
        t = pi * float(Fraction(run["dwell_in_pi_units"]))
        require(
            [(x["dimers"], x["aperture_dimers"]) for x in run["panels"]]
            == [(23, 2), (23, 3), (45, 2), (45, 3)],
            "Incomplete source panels",
        )
        for q, words in run["native_standards"].items():
            angle = 32.5 * t * int(q)
            for axis, contrast in (("X", cos(angle)), ("Y", sin(angle))):
                require(
                    abs(words[axis][0] - words[axis][1] - contrast) < 1e-12,
                    "A probe fringe misses the independently fixed signed calibration",
                )
        for row in run["panels"]:
            n, width = str(row["dimers"]), row["aperture_dimers"]
            panel = prior[n]
            orig = next(
                x
                for x in panel["first_link_and_aperture_arms"]
                if x["dimers_in_aperture"] == width
                and x["decay"]["first_link_fraction"] == 1
                and x["decay"]["common_drive"] == "native"
            )
            lo, hi = panel["ordinary_full_link_energy"]["cycle_average_contact_energy"][
                "simultaneous_99pct_interval"
            ]
            require(
                0 < lo < hi < panel["target_and_cutoff"][1],
                "Ordinary energy exceeds the light gate",
            )
            bounds = []
            for arm in ("decay", "cold", "cut_parent"):
                material = orig[arm]["record_banks"]
                joined = row["joined_probabilities"][arm]
                require(
                    [m["parent_exchange"] for m in joined] == [1, -1, None],
                    "Lost parent outcome",
                )
                for old, new in zip(material, joined, strict=True):
                    for axis in ("X", "Y"):
                        for q, weights, banks in zip(
                            (-2, 0, 2),
                            old["charge_then_clock_per_original_launch"],
                            new["banks"][axis],
                            strict=True,
                        ):
                            for weight, exits in zip(weights, banks, strict=True):
                                require(
                                    len(exits) == 2
                                    and min(exits) >= 0
                                    and isclose(
                                        sum(exits), weight, abs_tol=1e-15, rel_tol=3e-13
                                    ),
                                    "Probe lost or created charge-clock records",
                                )
                                expected = (
                                    run["native_standards"][str(q)][axis][0] * weight
                                )
                                require(
                                    abs(expected - exits[0]) < 1e-14,
                                    "Probe failed on a joined charge branch",
                                )
                law = joined[0]["banks"]["X"]
                prob = law[1][0][0]
                pad = sqrt(material[0]["no_preopening_light_tag_upper"])
                bounds.append((max(0, sqrt(prob) - pad) ** 2, (sqrt(prob) + pad) ** 2))
                if arm == "decay":
                    require(
                        all(sum(sum(line) for line in law[j]) > 0 for j in (0, 2)),
                        "One charge sign is dark",
                    )
            excess = bounds[0][0] - max(bounds[1][1], bounds[2][1])
            require(
                excess > 0
                and abs(excess - row["light_excess_with_probe_return"]) < 1e-14,
                "A cold or cut control accounts for the positive tag",
            )
            print(
                f"{n} dimers, aperture {width} dimers, exposure {run['dwell_in_pi_units']}π: "
                f"light excess ≥ {excess:.8g} per start on the zero-current return"
            )


def one_product(source):
    data = json.loads(
        (source / "row_20_electric/guard_echo/short/results.json").read_bytes()
    )
    for n, panel in data["panels"]["1"]["finite_guide_records"].items():
        energy = panel["ordinary_energy"]
        require(
            0
            < energy["ordinary_one_mode_minus_vacuum"]
            < 0.1 * energy["isolated_parent_mean_energy"],
            "The selected single excitation misses the calibrated light cutoff",
        )
        arms = panel["arms"]
        require(
            [
                arms[k][
                    "complete_guide_orientation_parity_at_launch_and_before_aperture"
                ]
                for k in ("parent", "cold", "source_cut", "injected")
            ]
            == [-1, 1, -1, -1],
            "The attributed parity is absent from the prepared source",
        )
        oracle = panel["physical_terminal_vacuum_analyzer"]
        require(
            oracle["terminal_complete_vacuum_parity"] == 1
            and oracle["forward_operator_rounding_allowance"] < 1e-9,
            "Vacuum analyzer unresolved",
        )
        excess = []
        for index in (0, 2):
            limits = []
            for key in ("parent", "cold", "source_cut", "injected"):
                record = arms[key]["parent_and_aperture_rows"][index][
                    "complete_postclock_vacuum_record"
                ]
                amplitude = sqrt(
                    record["untouched_one_excitation_clock_then_vacuum_weight"]
                )
                pad = sqrt(record["no_light_single_mode_physical_vacuum_tag_upper"])
                interval = max(0, amplitude - pad) ** 2, (amplitude + pad) ** 2
                require(
                    all(
                        isclose(a, b, abs_tol=1e-14)
                        for a, b in zip(
                            interval,
                            record["isolated_single_light_mode_tag_interval"],
                            strict=True,
                        )
                    ),
                    "A single-mode exclusion bound changed",
                )
                limits.append(interval)
                if key == "cold":
                    require(
                        record["even_input_parity_injection_vacuum_tag_upper"] < 1e-12,
                        "Even-source control failed",
                    )
                if key == "injected" and index == 0:
                    require(
                        interval[0] > 0,
                        "The clock lost its independent injected standard",
                    )
            excess.append(limits[0][0] - max(limits[1][1], limits[2][1]))
        require(
            excess[0] > 0 and excess[1] <= 0,
            "Same-detector parent and omitted-parent controls disagree",
        )
        print(
            f"{n} dimers: lower single-mode excess {excess[0]:.9g}, ordinary energy {energy['ordinary_one_mode_minus_vacuum']:.7f}."
        )


def far_end(source):
    directory = source / "row_20_electric/guard_echo/short"
    record = json.loads((directory / "far.json").read_bytes())
    original = (directory / "results.json").read_bytes()
    require(
        record["preexisting_release_sha256"] == sha256(original).hexdigest(),
        "The late record uses a different source",
    )
    guides = json.loads(original)["panels"]["1"]["finite_guide_records"]
    for n, panel in record["panels"].items():
        require(
            panel["physical_periods_before_aperture"] == 9 * int(n),
            "Far appointment changed",
        )
        joint = {
            k: arm["all_parent_and_far_records"]["1"]
            for k, arm in panel["arms"].items()
        }
        key = "isolated_single_light_mode_tag_interval"

        def tag(arm, sign):
            return joint[arm][sign]["vacuum_after_clock"][key]

        minus, plus, unread = (tag("parent", sign) for sign in ("-1", "1", "None"))
        excess = minus[0] - max(tag(arm, "-1")[1] for arm in ("cold", "cut"))
        counts = panel["single_light_mode_calibration_far_high_and_low_counts"]
        center = counts[0] / sum(counts)
        w_range = panel["single_light_mode_calibrated_far_high_probability_interval"]
        require(
            w_range[0] < center < w_range[1], "Far-mode calibration is inconsistent"
        )
        # Subtract the coherent contribution the far measurement can make by itself.
        # Preparing the single-mode word uses the inverse of the full-guide analyzer.
        inverse = guides[n]["physical_terminal_vacuum_analyzer"][
            "inverse_operator_rounding_allowance"
        ]
        margin = 2 * inverse + panel["exchange_meter"]["largest_projector_difference"]
        control = max(
            (1 - w) * minus[1] + w * plus[1] - w * (1 - w) * unread[0]
            for w in (max(0, w_range[0] - margin), min(1, w_range[1] + margin))
        )
        require(
            excess > 0 and plus[0] + minus[0] > 2 * control,
            "The distal or pre-read mode requirement fails",
        )
        require(
            (minus[0] > control) == (n == "23"),
            "Far-excited sign changed its mode attribution",
        )
        print(
            f"{n} dimers at 9n periods: far-excited excess {excess:.8g}, pre-read mode margin on this sign {minus[0] - control:+.8g}."
        )


def passive(source):
    data = json.loads(
        (source / "row_09_neutral/passive_signed_release/results.json").read_bytes()
    )
    for panel in data["panels"]:
        native = panel["cases"]["native"]
        reads = native["banks"]
        hot = reads["32"]["upper_inspected"]
        cut = panel["cases"]["source_cut"]["banks"]["32"]["upper_inspected"]
        rate = sum(row[1] for row in hot["charge_clock_and_parent_centers"]["0"][1:3])
        lower = sum(
            row[1][0] for row in hot["charge_clock_and_parent_intervals"]["0"][1:3]
        )
        require(
            rate > 0
            and all(hot["direct_aperture_calibration"][k] > 0 for k in ("-1", "1")),
            "The joined passive tag or a signed branch disappeared",
        )
        floor = hot["joint_before_opening_light_bounds"][0] - max(
            a["joint_before_opening_light_bounds"][1]
            for a in (cut, reads["32"]["idle"], reads["0"]["upper_inspected"])
        )
        lines = native["clock_standards"]["0"]["affordable_lines"]
        loss = panel["observed_smaller_loss_interval"][0]
        require(
            0 < floor < lower <= rate
            and native["power"]["difference_lower_bound"] > 0
            and 0.1 * loss
            < min(lines)
            <= max(lines)
            < min(loss, 0.1 * panel["observed_source_clock_intervals"][-1][0]),
            "Passive transfer, contact power or lightness scale fails",
        )
        require(
            all(
                x["aperture"] + x["complement"] == 0
                for x in panel["independent_charge_ledger"].values()
            ),
            "Passive aperture imbalance",
        )
        print(
            f"{len(panel['dimers']) - 3} passive dimers: joint probability {rate:.8g}, excess ≥ {floor:.8g}."
        )


if __name__ == "__main__":
    directory = Path(__file__).resolve().parent
    snapshot = directory / "snapshot"
    author = snapshot if snapshot.is_dir() else directory.parents[2]
    source = author / "model/candidate_laws/interval_echo/openwave"
    one_product(source)
    far_end(source)
    passive(source)
    check(source / "row_09_neutral/critical_emission")
    evidence = Path(__file__).resolve().parent / 'development_headline'
    prepared = runpy.run_path(str(evidence / 'read.py'))['check'](evidence)
    rates = prepared['heralded_parent']
    print('Heralded neutral-light excess per original start: ' + ', '.join(
        f"{n} dimers {record['lower_excess_per_original_start']:.10g}"
        for n, record in rates.items()))

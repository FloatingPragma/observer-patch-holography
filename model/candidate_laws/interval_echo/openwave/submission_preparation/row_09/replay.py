"""Verify the byte-bound row 9 packet and replay its offline observer records."""

import argparse
from hashlib import sha256
import json
from math import comb, fsum, isclose, log, sqrt
import os
from pathlib import Path
import runpy
import subprocess


HERE = Path(__file__).resolve().parent
SNAPSHOT = HERE / "snapshot"
ROW = Path("model/candidate_laws/interval_echo/openwave/row_09_neutral")
REVIEW = Path("openwave/interval_echo/preparation/row_09")
READERS = ("check.py", "science_gate/check.py", "science_gate/check_interface.py")
ARTIFACTS = {
    "CHECKLIST.md",
    "DESIGN.md",
    "CELL.md",
    "PIN.md",
    "PR_DRAFT.md",
    "PREREG.json",
    "RECEIPT.json",
    "REVIEW.json",
    "ROADMAP_ENTRY.md",
    "CLAUSES.md",
    "CONTROLS.md",
    "TASK_DRAFT.md",
    "VERIFICATION.txt",
    "headline.py",
    "observer_records.png",
    "plot.py",
    "METHOD_NOTE.md",
    "PROVENANCE.json",
    "PROVENANCE.md",
    "README.md",
    "REVIEW.md",
    "replay.py",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify(source, *, compare_notes=True):
    require((HERE / "MANIFEST.sha256").read_bytes() == (HERE / "SHA256SUMS").read_bytes(), "The two packet custody indexes disagree")
    entries = {}
    for line in (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        checksum, name = line.split("  ", 1)
        file = HERE / name
        require(
            name not in entries
            and file.is_file()
            and file.resolve().is_relative_to(HERE),
            f"Invalid custody entry for {name}",
        )
        require(digest(file) == checksum, f"Packet digest differs for {name}")
        entries[name] = checksum
    provenance = read(HERE / "PROVENANCE.json")
    require(
        provenance["openwave_revision"] == "c9b5707ac03285eb4c885115245ac2cd5e90273d"
        and provenance["adopted_pin"] == "09f062f77f7f540f2783f128ae6314c5d8b818ea"
        and provenance["official_row_text"]
        == "light charge-0 states released in decays"
        and provenance["packet_disposition"] == "HOLD",
        "Review decision is outside its frozen criterion and pin",
    )
    snapshot = provenance["snapshot_files"]
    added = {
        path.relative_to(HERE).as_posix()
        for directory in (
            'confirmation', 'parent_preparation', 'development_headline', 'clock_resolution',
            'source_refs', 'release', 'full_band', 'local_research', 'reservoir_read',
        )
        for path in (HERE / directory).rglob('*')
        if path.is_file() and '__pycache__' not in path.parts and path.name != '.DS_Store'
    }
    require(
        set(entries) == ARTIFACTS | added | {f"snapshot/{rel}" for rel in snapshot},
        "Missing or extra packet manifest entry",
    )
    actual_snapshot = {
        str(file.relative_to(SNAPSHOT))
        for file in SNAPSHOT.rglob("*")
        if file.is_file()
    }
    require(actual_snapshot == set(snapshot), "Extra or untracked snapshot file")
    for rel, binding in snapshot.items():
        expected = binding["sha256"]
        require(
            entries.get(f"snapshot/{rel}") == expected, f"Unbound author file {rel}"
        )
        if source is not None and (compare_notes or not rel.endswith(".md")):
            require(
                digest(source / rel) == expected, f"Author checkout differs for {rel}"
            )
    print(
        f"Verified {len(entries)} packet digests and {len(snapshot)} source byte bindings."
    )


def neutral_controls():
    aperture = read(SNAPSHOT / ROW / "pinned_aperture.json")
    ports, inside, home_seams = 240, 12, 30
    outside = ports - inside
    expected = [
        (0, comb(outside, 2), 0),
        (1, inside * outside, 0),
        (2, comb(inside, 2) - home_seams, home_seams),
    ]
    actual = [
        (row["local_load"], row["quiet_words"], row["seam_click_words"])
        for row in aperture["local_inventory_branches"]
    ]
    require(
        aperture["adopted_pin"] == read(HERE / "PROVENANCE.json")["adopted_pin"]
        and aperture["distinct_port_words"] == comb(ports, 2)
        and len(aperture["receiver_ports"]) == inside
        and aperture["reference_load_per_port"] == 0
        and actual == expected,
        "Pinned terminal word census disagrees with the carrier and home detector",
    )
    print("M10.4 aperture: quiet admits all three local inventories.")

    exterior = read(SNAPSHOT / ROW / "extended_decay/strand_exterior.json")
    appointment = exterior["waits"].index(32)
    require(set(exterior["panels"]) == {"6", "8"}, "Incomplete exterior comparison")
    for length, panel in exterior["panels"].items():
        arms = panel["settings"]["open"][appointment]["native_pulse"]
        retain, reset = arms["retain"], arms["reset"]
        require(
            set(retain) == set(reset) == {"0", "1", "2"},
            "The open interface lost a signed receiver branch",
        )
        minus, plus = fsum(retain["0"]), fsum(retain["2"])
        soft = panel["receiving_affordable"]
        actual = fsum(retain["1"][i] for i in soft)
        cold = fsum(reset["1"][i] for i in soft)
        require(
            min(minus, plus, actual) > 0 and cold - actual > 1e-6,
            "Open signed receiver control does not reproduce the recorded outcome",
        )
        print(
            f"{length} dimers, open receiver: signed rates {minus:.7g}, {plus:.7g}; "
            f"neutral soft retain {actual:.7%}, reset {cold:.7%}."
        )


def complete(bank, shots, size):
    return (
        len(bank) == size
        and all(type(x) is int and x >= 0 for x in bank)
        and sum(bank) == shots
    )


def charge_open_decay():
    path = SNAPSHOT / ROW / "critical_emission/charge_open_tag"
    receipt = read(path / "results.json")
    instrument, samples = receipt["instrument"], receipt["samples"]
    require(
        instrument["protocol_sha256"] == digest(path / "PROTOCOL.md"),
        "Charge-open acquisition and protocol differ",
    )
    shots = samples["shots"]
    require(shots == 2**42, "Wrong charge-open original-start denominator")
    # Independently bound the count error on both tails of all 120 bins.
    count_error = sqrt(log(240 / 0.01) / (2 * shots))
    require(set(instrument["panels"]) == {"23", "45"}, "Missing powered guide")
    for n, panel in instrument["panels"].items():
        support = panel["charge_support"]
        for q, record in zip((-2, 0, 2), support["pointer_charge_records"], strict=True):
            aperture = record["inside_dimer"] + record["final_probe_dimer"]
            complement = record["outside_neighbor"] + record["other_guide_dimers"]
            require(
                aperture == q and complement == -q
                and record["parent"] == record["pointer_stock_change"] == 0,
                "Independent regional charge records disagree",
            )
        ranges = {}
        for name, arm in panel["arms"].items():
            bank = samples["draws"][n][name]
            require(
                len(bank) == 2 and all(len(row) == 3 for row in bank)
                and all(len(pair) == 2 for row in bank for pair in row)
                and complete([k for row in bank for pair in row for k in pair], shots, 12),
                "Incomplete joined charge and clock bank",
            )
            primary = arm["parent_records"][0]
            require(primary["parent_exchange"] == 1, "Parent-lower record changed")
            probability = bank[0][1][0] / shots
            amplitude = sqrt(primary["pre_open_light_absent_tag_upper"])
            ranges[name] = (
                max(0, sqrt(max(0, probability - count_error)) - amplitude)**2,
                (sqrt(min(1, probability + count_error)) + amplitude)**2,
            )
        arms = panel["arms"]
        require(
            all(samples["draws"][n]["cut"][0][i][0] == 0 for i in range(3))
            and not arms["half_common_link_duty"]["eligible_positive_energies"]
            and all(
                check["clock_at_signed_line"] > 0.5
                for check in arms["decay"]["signed_detector_calibration"]
            )
            and all(sum(samples["draws"][n]["decay"][0][i]) > 0 for i in (0, 2)),
            "A charge accessibility or light-line control failed",
        )
        lower = ranges["decay"][0] - max(ranges["cold"][1], ranges["cut"][1])
        require(lower > 0, "No positive same-event excess after accounting for opening")
        print(
            f"{n} dimers: positive light contribution with independent balanced charge; "
            f"excess >= {lower:.8g} by independent conservative reduction."
        )


def ordinary_link_decay():
    directory = SNAPSHOT / ROW / "critical_emission/link_aperture"
    receipt = read(directory / "results.json")
    require(receipt["protocol_sha256"] == digest(directory / "PROTOCOL.md"), "Wrong ordinary-link protocol")
    require(receipt["receiver_charge_order"] == [-2, 0, 2], "Wrong receiver signs")
    require(set(receipt["panels"]) == {"23", "45"}, "Incomplete ordinary-link layouts")
    for n, panel in receipt["panels"].items():
        cutoff = panel["target_and_cutoff"][1]
        energy = panel["ordinary_full_link_energy"]
        lo, hi = energy["cycle_average_contact_energy"]["simultaneous_99pct_interval"]
        require(0 < lo <= energy["held_scale_phase_derivative_energy"] <= hi < cutoff, "Ordinary light energy gate failed")
        positive_apertures = set()
        for arm in panel["first_link_and_aperture_arms"]:
            decay = arm["decay"]
            if decay["first_link_fraction"] != 1:
                continue
            for name in ("decay", "cold", "cut_parent"):
                banks = arm[name]["record_banks"]
                totals = [fsum(p for pair in b["charge_then_clock_per_original_launch"] for p in pair) for b in banks]
                require(len(banks) == 3 and isclose(fsum(totals[:2]), 1, abs_tol=1e-11)
                        and isclose(totals[2], 1, abs_tol=1e-11), "Incomplete parent and aperture record")
            if decay["common_drive"] == "half":
                require(not decay["positive_mode_energies_below_cutoff"], "Half-duty light band failed to reject")
                continue
            aperture = arm["dimers_in_aperture"]
            positive_apertures.add(aperture)
            for index, saved in zip((0, 2), arm["excess_lower"], strict=True):
                intervals = []
                for name in ("decay", "cold", "cut_parent"):
                    b = arm[name]["record_banks"][index]
                    p = b["charge_then_clock_per_original_launch"][1][0]
                    pad = sqrt(b["no_preopening_light_tag_upper"])
                    intervals.append((max(0, sqrt(p) - pad)**2, (sqrt(p) + pad)**2))
                excess = intervals[0][0] - max(intervals[1][1], intervals[2][1])
                require(excess > 0 and isclose(excess, saved["light_before_opening"], abs_tol=1e-13),
                        "Ordinary full-link light excess did not reproduce")
            print(f"{n} dimers, {aperture}-dimer aperture: ordinary-link charge-balanced light excess passes.")
        require(positive_apertures == {2, 3}, "Missing moved aperture")
        contrast = next(x["pulse_excess"] for x in panel["motion_under_half_common_duty"] if x["waits"] == 18 * int(n))
        require(abs(contrast) > 0.2, "Half-duty motion sensitivity is unresolved")


def echoed_calendar_energy():
    receipt = read(SNAPSHOT / ROW.parent / "row_20_electric/guard_echo/energy_audit.json")
    require(receipt["inherited_light_fraction"] == 0.1, "Wrong independently calibrated light fraction")
    seen = set()
    for row in receipt["long_contact_reductions"]:
        label = row["dimers"], row["relative_link_duty"]
        seen.add(label)
        energy = (
            row["elapsed_integral_short_and_echoed_ordering"] + row["elapsed_integral_two_full_swaps"]
        ) / row["physical_period_exchange_units"]
        cutoff = 0.1 * row["isolated_parent_ordinary_energy_difference"]
        require(
            isclose(energy, row["ordinary_energy_difference"], abs_tol=1e-10)
            and isclose(cutoff, row["light_cutoff_from_isolated_parent"], abs_tol=1e-10)
            and row["phase_gap_per_physical_period"] < cutoff < energy,
            "Echoed guard ordinary energy does not reproduce the adverse comparison",
        )
    require(seen == {(n, d) for n in (23, 45) for d in (0.5, 1)}, "Incomplete echo energy checks")
    print("The fully echoed guard fails the same-calendar ordinary light cutoff.")


def decay():
    raw = read(SNAPSHOT / ROW / "critical_emission/emitter.json")
    total = raw["shots"]
    require(total == 2**26, "Wrong original-start denominator")
    coverage = set()
    measured = {}
    for panel in raw["panels"]:
        n = panel["dimers"]
        duty = panel["source_link_fraction"]
        require((n, duty) not in coverage, "Repeated source and drive panel")
        coverage.add((n, duty))
        parent, ground, packet = panel["sources"]
        require(
            [a["launch"] for a in panel["sources"]]
            == [a["launch"] for a in raw["panels"][0]["sources"]],
            "Source assignment changes across drive controls",
        )
        for source in panel["sources"]:
            require(
                complete(source["joint_counts"], total, 6)
                and complete(source["uninspected_counts"], total, 3)
                and all(
                    complete(x["joint_end_counts"], total, 4)
                    for x in source["local_records"]
                ),
                "Incomplete original parent/absorption bank",
            )
        k = parent["joint_counts"][0]
        require(ground["joint_counts"][0] == 0, "Ground sham generated a joint tag")
        if duty == 0:
            require(k == 0, "Closed-parent control did not reject")
            continue
        # Independent conservative inversion of Bernstein's binomial tail.
        # k minus this radius is a lower mean bound at familywise error .01
        # for 24 comparisons, given the simulation's Bernoulli draw model.
        p_low = max(0, k - sqrt(2 * k * log(2400))) / total
        bright = panel["bright_only_tag_upper"]
        require(p_low > bright, "Original draw fails conservative same-mode check")
        if duty == 0.5:
            calibrated_mode = (sqrt(p_low) - sqrt(bright)) ** 2
            require(packet["joint_counts"][0] > 0, "Known packet control is dark")
            measured[n] = calibrated_mode
            print(
                f"{n} dimers: primary joint {k:,}/{total:,}, "
                f"independent conservative low-mode contribution >= {calibrated_mode:.8g}"
            )
    require(
        coverage == {(n, d) for n in (23, 45) for d in (0, 0.25, 0.5, 1)},
        "Missing source drive control",
    )
    return measured


def release(daughter_floor):
    raw = read(SNAPSHOT / ROW / "critical_emission/release.json")
    total, levels = raw["original_starts_per_contact_and_arm"], raw["clock_levels"]
    require(total == 2**42 and levels == [0, 8, 9, 32, 33], "Static meter differs")
    coverage = set()
    for p in raw["panels"]:
        for mount in p["mounts"]:
            n = p["dimers"]
            name = mount["mount"]
            require((n, name) not in coverage, "Repeated static mount")
            coverage.add((n, name))
            terms, variances = [], []
            for row in mount["contacts"]:
                a, b = row["path_positions"]
                width = 1 if a // 2 == b // 2 else 33
                for key, sign in (("daughter", 1), ("host", -1)):
                    bank = row[key]
                    require(complete(bank, total, 7), "Incomplete static contact bank")
                    enrolled = sum(bank[2:])
                    require(enrolled > 0, "Empty static contact bank")
                    terms.append(
                        sign
                        * sum(c * e for c, e in zip(bank[2:], levels, strict=True))
                        / enrolled
                    )
                    variances.append(width**2 / enrolled)
            average = fsum(terms)
            radius = sqrt(log(800) * fsum(variances) / 2)
            require(
                isclose(average, mount["measured_increment"], rel_tol=0, abs_tol=5e-12)
                and isclose(radius, mount["joint_99_radius"], rel_tol=0, abs_tol=5e-12)
                and average + radius < 0,
                "Static contrast does not decode within its declared confidence radius",
            )
            certificate = mount["static_ground_spectral_bound"]
            gap = certificate["separated_gap_lower"]
            weight = certificate["coupling_norm_squared_upper"] / gap**2
            require(
                gap > 0
                and isclose(weight, certificate["low_weight_upper"], rel_tol=2e-14)
                and weight < daughter_floor[n],
                "Ordinary ground-band weight fails the measured-yield comparison",
            )
            print(
                f"{n} dimers, {name} release: mean {average:+.6f} ± {radius:.6f}; "
                f"low spectral weight <= {weight:.8g}"
            )
    require(
        coverage == {(n, mount) for n in (23, 45) for mount in ("path", "full")},
        "Missing static mount",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--compare-source",
        type=Path,
        metavar="RER_ROOT",
        help="also require each staged file to match this author checkout",
    )
    parser.add_argument("--full", action="store_true", help="Reacquire the short, passive and independent current records with the RER interpreter")
    parser.add_argument("--python", type=Path, help="Python environment for a clean candidate checkout")
    args = parser.parse_args()
    rer = (args.compare_source or HERE.parents[1] / "reverse-engineering-reality").resolve()
    # The packet contains the original narrative used for the historical comparison.
    # An explicit source comparison also checks its prose byte-for-byte.
    verify(rer if args.full else args.compare_source, compare_notes=args.compare_source is not None)
    neutral_controls()
    charge_open_decay()
    ordinary_link_decay()
    runpy.run_path(str(HERE / "headline.py"), run_name="__main__")
    echoed_calendar_energy()
    for reader in READERS:
        runpy.run_path(str(SNAPSHOT / REVIEW / reader), run_name="__main__")
    release(decay())
    if args.full:
        interpreter = args.python.absolute() if args.python else rer / ".venv/bin/python"
        env = os.environ | dict.fromkeys(("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"), "1")
        prefix = "model.candidate_laws.interval_echo.openwave."
        for suffix in (
            "row_20_electric.guard_echo.short.measure",
            "row_20_electric.guard_echo.short.mode_waves",
            "row_20_electric.guard_echo.short.far",
            "row_09_neutral.critical_emission.charge_current.measure",
            "row_09_neutral.critical_emission.charge_current.compact",
            "row_09_neutral.passive_signed_release.measure",
            "row_09_neutral.passive_signed_release.short_echo_audit",
        ):
            subprocess.run([interpreter, "-B", "-W", "error", "-m", prefix + suffix], cwd=rer, env=env, check=True)
    print("Verified the charge-balanced powered decay records. The adopted candidate remains on HOLD.")


if __name__ == "__main__":
    main()

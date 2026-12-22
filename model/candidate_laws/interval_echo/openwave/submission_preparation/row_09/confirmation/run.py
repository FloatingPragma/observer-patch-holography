"""Row 9 development replay and preregistration-gated confirmatory acquisition."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from urllib.request import urlopen


HERE = Path(__file__).resolve().parent
PACKET = HERE.parent
LENGTHS = tuple(range(25, 44, 2))
DEVELOPMENT = (23, 45)
HELD_MULTIPLIER = 7
DEV_MULTIPLIERS = (4, 9)
SEEDS = (98236, 98237)
REGISTERED_STOCK = "connected_bath_with_first_link_cut"
ACQUISITION_SCHEMA = 1
AUTHOR_REPOSITORY = "FloatingPragma/observer-patch-holography"
OPENWAVE_REPOSITORY = "openwave-labs/openwave"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def default_checkout():
    for path in HERE.parents:
        for candidate in (path, path / "reverse-engineering-reality"):
            if (candidate / "model/executable_model/carrier.py").is_file():
                return candidate
    return HERE.parent


def code_bindings(rer):
    source = {}
    for name, module in sorted(sys.modules.items()):
        filename = getattr(module, "__file__", None)
        if (name == "model" or name.startswith("model.")) and filename:
            path = Path(filename).resolve()
            require(
                path.is_relative_to(rer),
                f"Imported an unexpected RER module from {path}",
            )
            source[path.relative_to(rer).as_posix()] = digest(path)
    return {
        "confirmation_file_sha256": {
            path.name: digest(path) for path in sorted(HERE.glob("*.py"))
        },
        "rer_python_source_sha256": source,
    }


def read_plan(path):
    registration = json.loads(path.read_bytes())
    plan = registration["plan"]
    require(
        tuple(plan["unopened_prefixes"]) == LENGTHS, "Unrecognized held-prefix family"
    )
    require(
        tuple(plan["prior_guides"]) == DEVELOPMENT, "Unrecognized prior guide family"
    )
    require(
        tuple(plan["prior_holds_in_periods_per_dimer"]) == DEV_MULTIPLIERS,
        "Unrecognized prior hold family",
    )
    require(plan["hold_in_periods_per_dimer"] == HELD_MULTIPLIER, "Held clock changed")
    require(tuple(plan["proposed_seeds"]) == SEEDS, "Acquisition seeds changed")
    require(plan["simulated_launches_per_event_bank"] == 2**32, "Shot budget changed")
    require(
        plan["proposed_familywise_confidence"] == 0.99, "Familywise confidence changed"
    )
    return registration


def public_bytes(repository, commit, path):
    require(
        re.fullmatch(r"[0-9a-f]{40}", commit),
        "Public commits must be immutable 40-hex SHAs",
    )
    require(
        re.fullmatch(r"[A-Za-z0-9_.\-/]+", path)
        and ".." not in Path(path).parts
        and not path.startswith("/"),
        "Invalid public repository path",
    )
    url = f"https://raw.githubusercontent.com/{repository}/{commit}/{path}"
    with urlopen(url, timeout=20) as response:
        require(response.status == 200, "Could not read the public registration")
        return response.read(4_000_001)


def verify_public_registration(options, local, bindings, rer):
    require(
        options.author_commit and options.official_commit and options.task_path,
        "Held execution requires an immutable public author preregistration and OpenWave task",
    )
    path = options.author_preregistration_path
    remote_plan_path = public_bytes(AUTHOR_REPOSITORY, options.author_commit, path)
    require(
        len(remote_plan_path) <= 4_000_000,
        "Public preregistration exceeds the reader's limit",
    )
    remote = json.loads(remote_plan_path)
    require(remote["plan"] == local["plan"], "Public and local held plans differ")
    require(remote["official_base"] == local["official_base"], "Official base changed")
    require(
        remote["exact_terms_and_gates"] == local["exact_terms_and_gates"],
        "Public and local terms differ",
    )

    confirmed = remote.get("confirmation")
    require(
        isinstance(confirmed, dict),
        "Public preregistration lacks the executable bindings",
    )
    require(
        confirmed["code_bindings"] == bindings,
        "Public and executing source hashes differ",
    )
    require(confirmed["schema"] == ACQUISITION_SCHEMA, "Public receipt schema differs")
    require(
        confirmed["official_task_path"] == options.task_path,
        "Official task path differs",
    )
    require(
        bool(
            re.fullmatch(
                r"openwave/xperiments/m10_oph/research/tasks/m10_[0-9]+_task_details\.md",
                options.task_path,
            )
        ),
        "The task path is outside the OpenWave M10 task tree",
    )
    actual = public_bytes(
        OPENWAVE_REPOSITORY, options.official_commit, options.task_path
    )
    require(
        sha256(actual).hexdigest() == confirmed["official_task_sha256"],
        "The public task content differs from the author binding",
    )
    require(
        remote.get("official_task_id"),
        "The public preregistration has no allocated task",
    )
    for filename, recorded in bindings["rer_python_source_sha256"].items():
        blob = subprocess.run(
            ["git", "-C", str(rer), "show", f"{options.author_commit}:{filename}"],
            capture_output=True,
            check=False,
        )
        require(
            blob.returncode == 0 and sha256(blob.stdout).hexdigest() == recorded,
            f"Local checkout lacks the public author commit's registered source: {filename}",
        )
    for filename, recorded in confirmed["code_bindings"][
        "confirmation_file_sha256"
    ].items():
        sourcepath = str(Path(path).parent / "confirmation" / filename)
        public_source = public_bytes(
            AUTHOR_REPOSITORY, options.author_commit, sourcepath
        )
        require(
            sha256(public_source).hexdigest() == recorded,
            f"Public confirmation file does not match its digest: {filename}",
        )
    for filename, recorded in remote["exact_terms_and_gates"].items():
        require(
            digest(PACKET / filename) == recorded, f"Local term changed: {filename}"
        )
        public_term = public_bytes(
            AUTHOR_REPOSITORY, options.author_commit, str(Path(path).parent / filename)
        )
        require(
            sha256(public_term).hexdigest() == recorded,
            f"Public term changed: {filename}",
        )
    return {
        "author_commit": options.author_commit,
        "author_registration_sha256": sha256(remote_plan_path).hexdigest(),
        "openwave_task_commit": options.official_commit,
        "openwave_task_sha256": sha256(actual).hexdigest(),
        "openwave_task_id": remote["official_task_id"],
    }


def geometry_only(instrument):
    rows = {}
    for n in LENGTHS:
        try:
            _, rails, degrees, pins, mouths, refusals = instrument.geometry(n)
            rows[n] = {
                "dimer_rails": rails,
                "degrees": degrees,
                "end_pins": pins,
                "eligible_sends_and_receives": mouths,
                "refusals": refusals,
            }
        except (ValueError, AssertionError) as error:
            rows[n] = {
                "refusals": {"geometry": str(error) or "Geometry enrollment refused"}
            }
    primary = next(
        (
            n
            for n, row in rows.items()
            if set(row.get("eligible_sends_and_receives", {})) == {2, 3}
        ),
        None,
    )
    return {
        "scope": "Address and degree enrollment only",
        "primary_geometry": primary,
        "cohort_geometry": rows,
    }


def probe_checks(tape, records):
    names = list(tape)
    native = [name for name in names if name.endswith(":8")]
    positive = True
    contrast = []
    for key in native:
        meter = tape[key]
        minus = records.clopper_pearson(
            meter["-2"]["Y"]["counts_from_algebraic_law"][0]
        )
        plus = records.clopper_pearson(meter["2"]["Y"]["counts_from_algebraic_law"][0])
        neutral_x = meter["0"]["X"]["counts_from_algebraic_law"]
        positive &= (minus[1] < plus[0] or plus[1] < minus[0]) and neutral_x == [
            records.SHOTS,
            0,
        ]
        alternative = tape[key[:-1] + "0"]["2"]["X"]["counts_from_algebraic_law"][0]
        original = meter["2"]["X"]["counts_from_algebraic_law"][0]
        a, b = records.clopper_pearson(original), records.clopper_pearson(alternative)
        contrast.append(a[1] < b[0] or b[1] < a[0])
    return {
        "both_native_signed_calibrations_and_neutral_return": positive,
        "altered_plate_changes_signed_observable": all(contrast),
    }


def model_count_calibrations(source, receiver, records, rng):
    standards = records.source_standards(source, receiver, rng)
    signed = standards["signed_same_clock_acceptance_at_independently_enrolled_line"]
    signed_liveness = all(
        records.clopper_pearson(value["counts_from_algebraic_law"][0])[0] > 0.01
        for value in signed.values()
    )
    motion_upper = records.clopper_pearson(
        standards["severed_one_period_handoff"]["counts_from_algebraic_law"][0]
    )[1]
    motion_lower = records.clopper_pearson(
        standards["native_one_period_handoff"]["counts_from_algebraic_law"][0]
    )[0]
    return standards, {
        "both_signed_clocks_live": signed_liveness,
        "local_neighbor_handoff_excess": 2 * (motion_lower - motion_upper),
    }


def observed_case(
    source,
    width,
    multiplier,
    instruments,
    records,
    references,
    clock,
    rng_cal,
    rng_counts,
):
    n = source.n
    label = instruments.antecedent_phase(n)
    phase_lower = 0.1 * clock["parent_phase_interval"][0]
    receiver = source.mount(width, label, phase_lower)
    aperture = receiver.metadata()
    calibration, checks = model_count_calibrations(source, receiver, records, rng_cal)
    arms = {}
    for name in instruments.ARM:
        rows, metadata = receiver.arm(name, multiplier * n, REGISTERED_STOCK)
        banks = {
            read: {
                key: records.draw(data, rng_counts)
                for key, data in records.with_external_probe(law, references).items()
            }
            for read, law in rows.items()
        }
        arms[name] = {"banks": banks, **metadata}
    analyses = records.analyze_arms(
        arms, aperture, calibration["far_high_on_independently_prepared_light_mode"]
    )
    hot = arms["excited_parent"]["banks"]["parent_only"][records.named_probe_axis()]
    signed_body = {}
    for index, q in ((0, -2), (2, 2)):
        model, draws = records.probability_range(
            hot, (0, 0, index, slice(None), slice(None))
        )
        error = arms["excited_parent"]["physical_hilbert_amplitude_allowance"]
        lo = max(0.0, model[0] ** 0.5 - error) ** 2
        signed_body[str(q)] = {
            "nominal_model_interval": model,
            "physical_probability_lower": lo,
            "draw_interval": draws,
        }
    energy = records.energy_allowance(source)
    limit = phase_lower / source.cfg.period
    energy_inside = (
        0 < energy["ordinary_energy_interval"][0]
        and energy["ordinary_energy_interval"][1] < limit
    )
    half_outside = (
        energy["ordinary_energy_interval"][0] > limit and not receiver.q_phases
    )
    checks.update(
        {
            "signed_event_probability_nonzero": all(
                row["physical_probability_lower"] > 0 for row in signed_body.values()
            ),
            "ordinary_light_gate": energy_inside,
            "changed_law_above_gate": half_outside,
            "light_support_identifies_one_positive_line": len(receiver.q_phases) == 1,
        }
    )
    return {
        "aperture": aperture,
        "standards": calibration,
        "ordinary_energy_comparison": {
            **energy,
            "independently_clocked_lower_light_cutoff": limit,
        },
        "arm_records": arms,
        "signed_outcomes_per_original_start": signed_body,
        "observer_comparisons": analyses,
        "gates": checks,
    }


def assess(report):
    full, half = (report["calendars"][name]["apertures"] for name in ("1", "0.5"))
    if any(
        "gates" not in arm.get(str(width), {})
        for arm in (full, half)
        for width in (2, 3)
    ):
        return False
    required = ("both_signed_clocks_live", "signed_event_probability_nonzero")
    return all(
        all(
            full[str(width)]["gates"][name]
            for name in (
                *required,
                "ordinary_light_gate",
                "light_support_identifies_one_positive_line",
            )
        )
        and all(
            half[str(width)]["gates"][name]
            for name in (*required, "changed_law_above_gate")
        )
        and half[str(width)]["gates"]["local_neighbor_handoff_excess"] > 0.01
        and all(
            full[str(width)]["observer_comparisons"]["primary_comparisons"][key][
                "source_lower_joint_light_excess"
            ]
            > 0
            for key in ("computed", "draw")
        )
        and full[str(width)]["observer_comparisons"]["primary_comparisons"]["computed"][
            "injected_bath_detector_positive"
        ]
        for width in (2, 3)
    ) and all(report["probe_gates"].values())


def acquire(instruments, records, n_values, multiplier, mode):
    import numpy as np
    import scipy

    cal_seed, event_seed = (
        SEEDS
        if mode == "confirmation"
        else ((SEEDS[0], 2, multiplier), (SEEDS[1], 2, multiplier))
    )
    rng_cal = np.random.default_rng(cal_seed)
    rng_counts = np.random.default_rng(event_seed)
    oracle = instruments.independent_ground_and_vacuum_check()
    pointers, references, columns = instruments.charge_references()
    ref = records.reference_pulse_banks(rng_cal, references)
    probe = probe_checks(ref, records)
    panel = {}
    family_used = sum(len(axes) for m in ref.values() for axes in m.values())
    for n in n_values:
        try:
            geom = instruments.geometry(n)
        except (AssertionError, ValueError) as error:
            panel[str(n)] = {"length": n, "geometry_refusal": str(error), "pass": False}
            continue
        if set(geom[-2]) != {2, 3}:
            panel[str(n)] = {"length": n, "aperture_refusals": geom[-1], "pass": False}
            continue
        row = {
            "length": n,
            "periods_before_local_read": n * multiplier,
            "probe_gates": probe,
            "calendars": {},
        }
        for duty in (1.0, 0.5):
            diary = format(duty, "g")
            try:
                source = instruments.ShortSource(n, duty, geom)
                clock = records.clock_phase(source, rng_cal)
            except (AssertionError, ArithmeticError, ValueError) as failure:
                row["calendars"][diary] = {
                    "apertures": {},
                    "source_or_calibration_refusal": f"{type(failure).__name__}: {failure}",
                }
                continue
            fields = {}
            for width in (2, 3):
                try:
                    fields[str(width)] = observed_case(
                        source,
                        width,
                        multiplier,
                        instruments,
                        records,
                        references,
                        clock,
                        rng_cal,
                        rng_counts,
                    )
                except (AssertionError, ArithmeticError, ValueError) as failure:
                    fields[str(width)] = {
                        "aperture_acquisition_refusal": f"{type(failure).__name__}: {failure}"
                    }
                    continue
                family_used += sum(
                    np.asarray(b["counts_from_algebraic_law"]).size
                    for arm in fields[str(width)]["arm_records"].values()
                    for read in arm["banks"].values()
                    for b in read.values()
                )
                # Local standards and the aggregated cohort comparisons in
                # analyze_arms use fewer than 100 extra binomial statements.
                family_used += 100
            family_used += len(clock["draws"])
            row["calendars"][diary] = {
                "observer_clock": clock,
                "native_source": source.source_metadata(),
                "apertures": fields,
            }
        row["pass"] = assess(row)
        panel[str(n)] = row
    require(
        family_used < records.FAMILY_LIMIT, "Registered binomial family was exceeded"
    )
    return {
        "scope": mode,
        "comparison_schema": ACQUISITION_SCHEMA,
        "shot_budget_per_event_bank": records.SHOTS,
        "confidence_family_upper_limit": records.FAMILY_LIMIT,
        "conservative_family_comparisons_used": family_used,
        "sampling_grid": records.GRID,
        "simulation_seed_material": {
            "independent_clock": cal_seed,
            "independent_events": event_seed,
        },
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "numpy_random_generator": "PCG64",
        },
        "outcome_index": {
            "measurements": instruments.READS,
            "receiving_charge": instruments.CHARGES,
            "complement_charge_given_exact_balance": tuple(
                -q for q in instruments.CHARGES
            ),
            "clock_and_vacuum": instruments.OUTCOMES,
            "external_probe_exit_word": ["20", "02"],
        },
        "synthetic_draws_disclaimer": "Counts are simulated draws from the computed probability law.",
        "native_receiver_address_and_charge_oracles": {
            "closed_balance_standards": pointers,
            "native_before_after_probe_column_errors": columns,
            "independent_full_word_opening_vacuum_comparison": oracle,
        },
        "independent_external_phase_calibrations": ref,
        "length_panels": panel,
    }


def summary(receipt):
    for row in receipt["length_panels"].values():
        if "calendars" not in row:
            print(f"{row['length']} dimers: geometry or mouth refused", file=sys.stderr)
            continue
        print(f"{row['length']} dimers at {row['periods_before_local_read']} periods")
        for width, bank in row["calendars"]["1"]["apertures"].items():
            if "observer_comparisons" not in bank:
                print(f"  aperture {width}: {bank['aperture_acquisition_refusal']}")
                continue
            x = bank["observer_comparisons"]["primary_comparisons"]
            print(
                f"  aperture {width}: computed and draw lower source excess "
                f"{x['computed']['source_lower_joint_light_excess']:.8g}, "
                f"{x['draw']['source_lower_joint_light_excess']:.8g}; "
                f"higher far after selection {x['draw']['higher_far_after_mode_selection_bound']}"
            )


def verify_record(receipt, bindings, instruments, records):
    require(receipt["code_bindings"] == bindings, "Receipt source binding changed")
    scope = receipt["scope"]
    require(scope in {"development", "confirmation"}, "Unknown receipt scope")
    if scope == "confirmation":
        require(receipt["public_registration"], "Held receipt lacks a public binding")
        require(
            set(map(int, receipt["length_panels"])) == set(LENGTHS),
            "Held prefix missing",
        )
    reference = receipt["independent_external_phase_calibrations"]
    for dwell in reference.values():
        for axes in dwell.values():
            for reading in axes.values():
                records.validate_bank(reading, (2,))
    probe = probe_checks(reference, records)
    for n, panel in receipt["length_panels"].items():
        n = int(n)
        if "calendars" not in panel:
            require(not panel["pass"], "A refused geometry cannot pass")
            continue
        require(
            n in (LENGTHS if scope == "confirmation" else DEVELOPMENT),
            "Wrong scope for prefix",
        )
        holds = (HELD_MULTIPLIER,) if scope == "confirmation" else DEV_MULTIPLIERS
        require(
            panel["periods_before_local_read"] in [n * t for t in holds],
            "Wrong source appointment",
        )
        require(panel["probe_gates"] == probe, "Probe verdict changed")
        for source in panel["calendars"].values():
            if "observer_clock" not in source:
                continue
            clock = source["observer_clock"]
            for tape in clock["draws"]:
                records.validate_bank(tape, (2,))
            require(
                clock == records.recover_clock(clock["draws"]),
                "Clock reconstruction changed",
            )
            for aperture in source["apertures"].values():
                if "arm_records" not in aperture:
                    continue
                for arm in aperture["arm_records"].values():
                    for read, (p, f) in instruments.READS.items():
                        for bank in arm["banks"][read].values():
                            records.validate_bank(bank, (len(p), len(f), 3, 3, 2))
                w = aperture["standards"][
                    "far_high_on_independently_prepared_light_mode"
                ]
                checked = records.analyze_arms(
                    aperture["arm_records"], aperture["aperture"], w
                )
                require(
                    checked == aperture["observer_comparisons"],
                    "Scientific readback disagrees with the frozen receiver tapes",
                )
        require(
            bool(assess(panel)) == panel["pass"], "Primary comparison verdict changed"
        )
    return all(panel["pass"] for panel in receipt["length_panels"].values())


def encode(data):
    return json.dumps(
        data,
        allow_nan=False,
        separators=(",", ":"),
        default=lambda scalar: scalar.item(),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rer", type=Path, default=default_checkout())
    sub = parser.add_subparsers(dest="mode", required=True)
    sub.add_parser("inventory")
    sub.add_parser("bindings")
    development = sub.add_parser("development")
    development.add_argument("--length", type=int, choices=DEVELOPMENT, action="append")
    development.add_argument(
        "--hold", type=int, default=DEV_MULTIPLIERS[0], choices=DEV_MULTIPLIERS
    )
    development.add_argument("--output", type=Path)
    sensitivity = sub.add_parser("sensitivity")
    sensitivity.add_argument("--length", choices=DEVELOPMENT, action="append", type=int)
    sensitivity.add_argument("--output", type=Path)
    verify = sub.add_parser("verify")
    verify.add_argument("filepath", type=Path)
    confirmation = sub.add_parser("confirm")
    confirmation.add_argument("--author-commit")
    confirmation.add_argument("--official-commit")
    confirmation.add_argument("--task-path")
    confirmation.add_argument(
        "--author-preregistration-path",
        default="openwave/interval_echo/row_09/PREREG.json",
    )
    confirmation.add_argument("--output", required=True, type=Path)
    opts = parser.parse_args()
    rer = opts.rer.resolve()
    require(
        (rer / "model/executable_model/carrier.py").is_file(),
        "RER checkout was not found",
    )
    sys.path.insert(0, str(rer))
    import instrument
    import records

    bindings = code_bindings(rer)
    if opts.mode == "bindings":
        print(json.dumps(bindings, indent=2, sort_keys=True))
        return
    if opts.mode == "inventory":
        print(json.dumps(geometry_only(instrument), indent=2))
        return
    if opts.mode == "verify":
        result = json.loads(opts.filepath.read_bytes())
        verdict = verify_record(result, bindings, instrument, records)
        summary(result)
        if not verdict:
            raise SystemExit(1)
        return
    if opts.mode == "sensitivity":
        import sensitivity

        if opts.output:
            require(not opts.output.exists(), "Receipt already exists")
        result = sensitivity.run(tuple(dict.fromkeys(opts.length or DEVELOPMENT)))
        result["code_bindings"] = bindings
        if opts.output:
            saved = encode(result)
            with opts.output.open("x") as archive:
                archive.write(saved + "\n")
        sensitivity.summary(result)
        return
    prereg = read_plan(PACKET / "PREREG.json")
    publication = None
    if opts.mode == "confirm":
        publication = verify_public_registration(opts, prereg, bindings, rer)
        lengths, multiplier = LENGTHS, HELD_MULTIPLIER
    else:
        lengths, multiplier = (
            tuple(dict.fromkeys(opts.length or DEVELOPMENT)),
            opts.hold,
        )
    if opts.output:
        require(not opts.output.exists(), "Receipt already exists")
    result = acquire(
        instrument,
        records,
        lengths,
        multiplier,
        "confirmation" if publication else "development",
    )
    result["code_bindings"] = bindings
    result["public_registration"] = publication
    if opts.output:
        encoded = json.dumps(
            result,
            allow_nan=False,
            separators=(",", ":"),
            default=lambda scalar: scalar.item(),
        )
        with opts.output.open("x") as archive:
            archive.write(encoded + "\n")
    summary(result)
    if not all(panel["pass"] for panel in result["length_panels"].values()):
        raise SystemExit(1)


if __name__ == "__main__":
    try:
        main()
    except (KeyError, OSError, ValueError) as problem:
        print(f"Row 9 acquisition refused: {problem}", file=sys.stderr)
        raise SystemExit(2) from problem

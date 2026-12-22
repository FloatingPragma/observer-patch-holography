"""Replay separately measured dispersion, six wall corrections and the prism implication."""

from fractions import Fraction
from hashlib import sha256
import json
from math import asin, atan, atan2, cos, isclose, isfinite, pi, sin, sqrt, tan
from pathlib import Path
import runpy


def require(ok, why):
    if not ok:
        raise ValueError(why)


def signed(bank):
    require(
        len(bank) == 4 and min(bank) >= 0 and abs(sum(bank) - 1) < 2e-12,
        "The two-sign record is incomplete",
    )
    return bank[0] - bank[1] - bank[2] + bank[3]


def error(tapes, a, b):
    return max(
        abs(
            tapes[t + 1][j]
            + tapes[t - 1][j]
            - 2 * cos(a) * cos(b) * tapes[t][j]
            - sin(a) * sin(b) * (tapes[t][j - 1] + tapes[t][j + 1])
        )
        for t in range(1, len(tapes) - 1)
        for j in range(1, len(tapes[t]) - 1)
    )


def subtract(a, b):
    return a[0] - b[1], a[1] - b[0]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def clocked_lines(directory):
    receipt = json.loads((directory / "clocked_lines.json").read_bytes())
    units = receipt["observer_units"]
    slow = units["massive_predicted_reference_speed"]
    fast = units["measured_full_duty_reference_speed"]
    require(
        0 < slow[0] < slow[1] < fast[0] < fast[1], "Reference speeds no longer separate"
    )
    tally = [0, 0, 0, 0, 0, 0]
    for arm in ("mass_23", "mass_45", "reduced_unlike_45"):
        for line in receipt["panels"][arm]["lines"]:
            omega = line["omega"]
            k = line["k"]
            require(
                overlap(k, line["stencil_check"]),
                "Independent held spatial check fails",
            )
            gate = line["native_prediction"]
            if arm == "reduced_unlike_45":
                require(
                    not overlap(omega, gate["exact_native_frequency"])
                    and overlap(
                        omega, line["changed_prediction"]["exact_native_frequency"]
                    ),
                    "The moving comparison no longer distinguishes the native prediction",
                )
                tally[5] += 1
                continue
            require(
                overlap(omega, gate["exact_native_frequency"]),
                "Finite time and spatial lines disagree",
            )
            tally[0] += 1
            if k[1] <= 0.50:
                tally[1] += 1
                tally[2] += int(not overlap(omega, gate["parabolic_frequency_tangent"]))
                for candidate, expected in (
                    (gate, True),
                    (line["unchanged_full_speed_prediction"], False),
                ):
                    target = candidate["ordinary_continuum_frequency"]
                    residual = [
                        omega[0] ** 2 - target[1] ** 2,
                        omega[1] ** 2 - target[0] ** 2,
                    ]
                    eps = candidate["finite_fourth_order_bound"]
                    require(
                        overlap(residual, [-eps, eps]) == expected,
                        "Fourth-order frequencies do not give the claimed speed comparison",
                    )
                tally[3] += 1
            else:
                tally[4] += int(
                    not overlap(omega, gate["ordinary_continuum_frequency"])
                )
    require(tally == [17, 10, 7, 10, 7, 7], "The full line or control bank changed")
    print(
        "17 massive lattice lines agree. 7 of 10 low lines reject the tangent; all 10 reject the unchanged massless speed."
    )


def prism(directory):
    source = (directory / "clocked_lines.json").read_bytes()
    record = json.loads((directory / "refinement.json").read_bytes())
    require(
        record["source_count_receipt_sha256"] == sha256(source).hexdigest(),
        "Prism reference bank changed",
    )
    angle, gap_scale = 1 / 8, 1 / 16

    def clock(inter_angle):
        dwell = inter_angle / 32.5
        rotor = sqrt(16**2 + 0.5**2)
        phase = atan(16 / rotor * tan(rotor * dwell / 4))
        return angle + dwell + 4 * (pi - 2 * phase) / 32 + 2 * pi

    reference = clock(angle)
    mass, speed = gap_scale / reference, sin(angle) / reference
    interval = json.loads(source)["observer_units"][
        "measured_full_duty_reference_speed"
    ]
    require(
        interval[0] <= speed <= interval[1]
        and isclose(speed, record["reference_speed_exact"])
        and isclose(mass, record["reference_mass_exact"]),
        "Independent speed or rest-gap calculation failed",
    )
    require(
        [p["ruler_scale"] for p in record["panels"]] == [1, 2, 4, 8],
        "A prism scale is missing",
    )
    previous_mesh = float("inf")
    for p, expected in zip(record["panels"], (7, 14, 28, 57), strict=True):
        scale = p["ruler_scale"]
        gap = gap_scale / scale
        other = angle - gap
        time = clock(other)
        bench = p["local_benches"]
        for value, measured in zip(
            (time, angle, other, gap_scale),
            (bench["clock"], *bench["local_angles"], bench["macro_gap_numerator"]),
            strict=True,
        ):
            require(
                measured[0] <= value <= measured[1],
                "Prism local clock or contact measurement misses the construction",
            )
        lines = p["model_lines"]
        mesh = 3 * pi * scale / (p["dimers"] + 1)
        require(
            p["dimers"] == 45 * scale**2
            and len(lines) == expected
            and isclose(mesh, p["k_mesh_bound"])
            and mesh < previous_mesh,
            "Wrong length, mode count or finite-end mesh",
        )
        previous_mesh = mesh
        velocity = sin(angle) * sin(other)
        z0 = sin(gap / 2) ** 2
        rho = (0.5 * angle / 32.5 / 4) ** 2
        period_error = gap / 32.5 * rho / (1 - rho)
        bm = 2 * gap_scale**2 * period_error / reference**3
        bc = (
            sin(angle) * gap + sin(angle) ** 2 * gap**2 / (6 - gap**2)
        ) / reference**2 + 2 * sin(angle) ** 2 * period_error / reference**3
        last = 0
        for line in lines:
            k = line["ordinary_macro_k"]
            require(
                last < k <= 0.5 and k - last <= mesh,
                "Prism line out of order or excessive mesh",
            )
            last = k
            z = z0 + velocity * sin(k / (2 * scale)) ** 2
            omega = 2 * scale * asin(sqrt(z)) / time
            bound = (
                bm
                + bc * k**2
                + k**4
                / (scale * time) ** 2
                * (velocity / (12 * (1 - z0)) + velocity**2 / (8 * (1 - z) ** 2))
            )
            require(
                isclose(omega, line["macro_omega"], rel_tol=2e-13)
                and isclose(bound, line["squared_reference_bound"], rel_tol=2e-13)
                and abs(omega**2 - mass**2 - speed**2 * k**2) <= bound,
                "A finite prism does not satisfy the common-speed error bound",
            )
        require(0.5 - last <= mesh, "The low-wave window is incomplete")
    print(
        f"Four local prism clock and angle banks pass. Their finite recurrence implies 7/14/28/57 lines, with limiting speed {speed:.10f} and rest phase gap {mass:.10f}."
    )


def check(directory):
    clocked_lines(directory)
    prism(directory)
    prism_records = json.loads((directory / "prism_lines.json").read_bytes())
    ref = json.loads((directory / "refinement.json").read_bytes())
    for arm, case in prism_records["cases"].items():
        require(case["motion_lower"] > 0.01, "Prism control lost transport")
        lines = case["lines"]
        require(
            [x["scout_rank"] for x in lines] == [6, 8, 10, 12],
            "Prism scout ranks changed",
        )
        for line in lines:
            k, omega = line["macro_k"], line["macro_omega"]
            require(
                all(overlap(k, b) for b in line["separate_spatial_banks"]),
                "The two prism spatial readers disagree",
            )
            require(
                overlap(omega, line["own_macro_forecast"])
                and overlap(omega, line["native_macro_forecast"]) == (arm == "mass"),
                "The native and changed prism predictions do not separate",
            )
            speed = ref["reference_speed_independent_count_interval"]
            m = ref["reference_mass_exact"]
            residual = [
                omega[0] ** 2 - m**2 - (speed[1] * k[1]) ** 2,
                omega[1] ** 2 - m**2 - (speed[0] * k[0]) ** 2,
            ]
            eps = line["finite_prism_allowance"]
            require(
                not overlap(residual, [0, 0])
                and overlap(residual, [-eps, eps]) == (arm == "mass"),
                "Prism finite correction or limiting-shell comparison changed",
            )
        require(
            sum(x["macro_k"][1] <= 0.5 for x in lines) == (4 if arm == "mass" else 3),
            "A prism observation crossed the low-wave window",
        )
    print(
        "180-dimer prism: four independently measured long waves meet the corrected prediction and exclude the uncorrected limit. Four moving control lines miss the native prediction."
    )
    wave = json.loads((directory / "wave_receipt.json").read_bytes())
    require(
        wave["outcome_signs"] == [[1, 1], [1, -1], [-1, 1], [-1, -1]],
        "Sign order differs",
    )
    for name in ("1", "0.5"):
        conditions = wave["conditions"][name]
        ref = conditions["isolated_two_sign_calibrations"]
        a = atan2(-signed(ref["intra"][1]), signed(ref["intra"][0]))
        b = atan2(signed(ref["link"][1]), signed(ref["link"][0]))
        if name == "1":
            native = (a, b)
        require(
            [p["dimers"] for p in conditions["panels"]] == [23, 45], "Length missing"
        )
        for panel in conditions["panels"]:
            tapes = [
                [signed(bank) for bank in row]
                for row in panel["all_two_sign_probabilities"]
            ]
            require(
                len(tapes) == 6 and all(len(row) == 13 for row in tapes),
                "Partial time/position bank",
            )
            motion = max(abs(c) for row in tapes for c in row[:6])
            require(
                motion > 0.05 and error(tapes, a, b) < 1e-10,
                "Motion or local recurrence failed",
            )
            if name == "0.5":
                require(
                    error(tapes, *native) > 0.01,
                    "Moving changed law reproduces the original stencil",
                )
    walls = json.loads((directory / "wall_lines.json").read_bytes())["runs"]
    require([r["dimers"] for r in walls] == [18, 20], "Missing native wall length")
    for run in walls:
        native_lines, moving = run["native"], run["wall_count_held"]
        require(
            len(native_lines) == len(moving) == run["dimers"] + 1,
            "Missing a wall frequency",
        )
        require(
            run["motion_native"][0] > 0.15 and run["motion_wall_count_held"][0] > 0.31,
            "Wall transport unresolved",
        )
        for i, bound in enumerate(run["native_enclosures"]):
            require(
                0
                <= Fraction(bound["boundary_correction"][0])
                <= Fraction(bound["boundary_correction"][1])
                < Fraction("0.0005526"),
                "Finite-end correction exceeds its bound",
            )
            require(
                Fraction(bound["frequency_squared_error_upper"]) < Fraction("0.170"),
                "Ordinary-wave remainder exceeds its bound",
            )
            for rows, match in ((native_lines, True), (moving, False)):
                line = rows[i]
                require(
                    all(isfinite(v) for v in line["frequency"])
                    and 0 < line["q"][0] < line["q"][1] < 0.5,
                    "A claimed low line is unresolved",
                )
                require(
                    overlap(line["frequency"], line["certified_native_frequency"])
                    == match,
                    "Mobile control or native frequency gate failed",
                )
                if i:
                    require(
                        overlap(
                            subtract(line["frequency"], rows[0]["frequency"]),
                            line["native_difference_from_first"],
                        )
                        == match,
                        "First-line alignment no longer distinguishes the control",
                    )
        require(
            all(
                not overlap(line["frequency"], line["unadjusted_native_kg_frequency"])
                for line in native_lines[3:]
            ),
            "A high native line meets the uncorrected comparison",
        )
    print(
        "Two calibrated moving sign tapes, six native long waves, six control misses, four increment misses."
    )
    print(
        "All 34 higher native lines miss the uncorrected comparison; finite squared-frequency error < 0.170."
    )


if __name__ == "__main__":
    check(Path(__file__).resolve().parent)
    evidence = Path(__file__).resolve().parent / 'development_headline'
    runpy.run_path(str(evidence / 'read.py'))['check'](evidence)

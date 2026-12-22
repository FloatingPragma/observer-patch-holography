"""Read the clock, exchange and connected-work banks with the standard library."""

import argparse
import cmath
import copy
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
FAMILY = 16384
ALPHA = 0.01


def check(condition, message):
    if not condition:
        raise ValueError(message)


def error(span, n):
    return span * math.sqrt(math.log(2 * FAMILY / ALPHA) / (2 * n))


def signed(counts):
    total = sum(counts[:2])
    return (counts[0] - counts[1]) / total, error(2, total)


def measured_energy(counts, n, station, shots):
    # The return YES on the two-minus word is the same five-triplet instrument.
    # Split out the original raw failures and use the simultaneous frequency
    # uncertainty. Numerical phase leakage enters through the actual hand X read.
    check(sum(counts) == shots, "lost starting material")
    x, dx = signed(station["modes"]["odd_energy_read"]["hand_XY"]["X"])
    xhi = min(1.0, x + dx)
    xlo = max(-1, x - dx)
    check(xhi < 0, "the measured clock must distinguish the two parities")
    yes = counts[8] / shots
    eps = error(1, shots)
    # 144 times the accepted conditional probability is 2+2x-4xp.
    # The measured capture/readiness probability for each random edge is 1/81.
    vals = [
        n * (144 * 81 * v - 2 - 2 * c) / (-4 * c)
        for c in (xlo, xhi)
        for v in (max(0, yes - eps), yes + eps + 1e-16)
    ]
    return min(vals), max(vals)


def audit(data):
    gates = data["mediator"]
    rings = data["spatial"]["rings"]
    out = {}
    shots = data["spatial"]["shots_per_random_bond_read"]
    for lab, station in gates["stations"].items():
        readings = {}
        for name, run in station["modes"].items():
            hand = run["angular_calibration"]
            cts = hand["minus_AA_BB_AB"]
            copies = gates["pilots_per_sign"]
            check(
                sum(run["auxiliary_label_counts"]) == copies,
                "missing source weight calibration",
            )
            for count, ideal in zip(cts, hand["probabilities_AA_BB_AB"], strict=True):
                check(
                    abs(count / copies - ideal) < error(1, copies), "wrong pilot stocks"
                )
            aa, bb, ab = cts
            check(
                abs(
                    math.sqrt(max(0, min(2, 2 * (2 * ab - aa - bb) / copies)))
                    - hand["observed_s"]
                )
                < 2e-12,
                "wrong posted clock setting",
            )
            u = run["u"]
            w = 1 / (2 + u)
            for j, c in enumerate(run["auxiliary_label_counts"]):
                check(
                    abs(c / copies - (u if j == 2 else 1) * w) < error(1, copies),
                    "auxiliary source mismatch",
                )
            for key, cts in run["return_polarizer_standards"].items():
                a, b, sgn = key.split(",")
                polar = [math.sqrt(w), math.sqrt(w), math.sqrt(u * w)]
                p = (
                    abs(
                        polar[int(a)]
                        + {"plus": 1, "minus": -1, "circular": 1j}[sgn] * polar[int(b)]
                    )
                    ** 2
                    / 2
                )
                check(
                    sum(cts) == copies and abs(cts[0] / copies - p) < error(1, copies),
                    "reference analyzer",
                )
            hx, dx = signed(run["hand_XY"]["X"])
            hy, dy = signed(run["hand_XY"]["Y"])
            z = cmath.exp(1j * hand["circular_phase"])
            check(abs(hx - z.real) < dx and abs(hy - z.imag) < dy, "actual hand phase")
            starts = run["starts_per_cohort"]
            for which, pack in run["preparations"].items():
                check(
                    sum(pack["all_15_unready_then_8_live"]) == starts,
                    "missing original signs",
                )
                prepared = pack["terminal_plus_complement_other_live_unready"]
                for c in prepared.values():
                    check(sum(c) == starts, "terminal source denominator")
            c = run["preparations"]["left"][
                "terminal_plus_complement_other_live_unready"
            ]["parity_Y"]
            y, ey = signed(c)
            readings[name] = [y - ey, y + ey]
            if name == "balanced":
                check(
                    y + ey < -0.99 and (c[0] + c[1]) > 1e6,
                    "native exchange parity and hand",
                )
            if name == "conjugate":
                check(y - ey > 0.99, "conjugate hand")
            if name in ("dephased", "equal_stock"):
                check(abs(y) < ey, "unclocked or dephased exchange")
            if name == "fine_clock":
                beta = 2 * math.atan(1 / u)
                check(
                    y + ey < 0 and abs(y + math.sin(beta)) < ey,
                    "weak exchange did not resolve dispersive motion",
                )
                # Factorizing all other pilot variables is justified by the supplied iid source.
                # A disk from the independent material pulse bounds the true transfer on the chosen clock.
                e = abs(complex(hx, hy) + 1j) + math.hypot(dx, dy)
                ratio_error = (
                    2 * u * e / (math.sqrt(1 + u * u) * (math.sqrt(1 + u * u) - u * e))
                )
                layers = 2048
                m = 20
                # Pinned-edge compression costs <= beta^2 per edge; only adjacent
                # odd projectors fail to commute. N-cycle has m such unordered pairs.
                repaired = (1 + ratio_error) ** (m * layers) - 1
                physical_error = repaired + layers * (m + m / 4) * beta**2
                work_error = math.asin(min(1, physical_error)) / (layers * beta)
                check(work_error < 0.035, "finite hand and pinned-product accuracy")
                readings["refinement"] = {
                    "unitary_norm_error": physical_error,
                    "generator_phase_rate_error_on_a_prepared_exact_eigenray": math.asin(
                        min(1, physical_error)
                    )
                    / (layers * beta),
                    "gate_phase_error_per_bond": ratio_error,
                }
        board = rings["20"]
        comp = board["observers"][lab]
        intervals = {
            k: measured_energy(c, 20, station, shots)
            for k, c in comp[
                "twist_bond_readiness_timeout_then_sign_and_return"
            ].items()
        }
        near = board["pinned"]["1"]["entangled_lower"]
        far = intervals["10"][1]
        check(far < near, "connected near/far stationary work")
        for k, counts in comp[
            "candidate_bond_readiness_timeout_then_sign_and_return"
        ].items():
            r, q = k.split(",")
            lo, hi = measured_energy(counts, 20, station, shots)
            check(
                lo <= board["momentum_spectra"][r][int(q)]["energy"] <= hi,
                "many-mark energy count",
            )
        readings["near_lower_far_measured_upper"] = [near, far]
        out[lab] = readings
    for n, board in rings.items():
        n = int(n)
        for r, entries in board["momentum_spectra"].items():
            if int(r) > 1:
                check(abs(entries[0]["binding"]) < 1e-10, "rest binding")
            if n == 20 and int(r) > 1:
                check(entries[10]["binding"] > 0.15, "nonzero-winding fragment energy")
        for r, entry in board["pinned"].items():
            r = int(r)
            exact = sum(1 / (2 * (4 * l - 3)) for l in (r, n - r))
            check(
                abs(entry["entangled_lower"] - exact) < 2e-12
                and entry["twist_upper"] >= exact,
                "path source bound",
            )
    comp = data["composition"]
    for lab, arms in comp["two_gate_observed"].items():
        for mode, d in arms.items():
            x = d["ramsey_exit_1_2"]["X"]
            y = d["ramsey_exit_1_2"]["Y"]
            check(
                sum(x) == sum(y) == comp["two_gate_raw_starts"],
                "two-gate original denominator",
            )
            sx, ex = signed(x[4:6])
            sy, ey = signed(y[4:6])
            check(
                abs(sx) < ex and (sy if mode == "balanced" else -sy) - ey > 0.9,
                "successive-gate coherent exchange",
            )
    for geo in comp["moving_ring"].values():
        for lab, arms in geo["labs"].items():
            ys = []
            for arm in arms.values():
                xy = arm["wave_clock_original_XY"]
                n = comp["source_only_shots"]
                for j, axis in enumerate(("X", "Y")):
                    c = xy[axis]
                    check(sum(c) == n, "wave comparison denominator")
                    v = (c[0] - c[1]) / n
                    check(
                        abs(v - arm["input_wave_overlap"][j]) < error(2, n),
                        "direct source on wave",
                    )
                    if axis == "Y":
                        ys.append(v)
            check(
                ys[1] - ys[0] > 2 * error(2, n),
                "central source phase at enrolled sites",
            )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mutate", action="store_true")
    args = p.parse_args()
    root = json.loads((HERE / "RESULTS.json").read_text())
    if args.mutate:
        for s in root["mediator"]["stations"].values():
            s["modes"]["balanced"] = copy.deepcopy(s["modes"]["equal_stock"])
    try:
        print(json.dumps(audit(root), indent=2))
    except ValueError as e:
        raise SystemExit(str(e)) from None

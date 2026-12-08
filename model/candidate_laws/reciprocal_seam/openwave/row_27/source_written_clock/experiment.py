"""Read the pair clock after a source word without the source settings, then score the readings."""

import argparse
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import loads
from model.candidate_laws.reciprocal_seam.openwave.row_27.clock_reconstruction.check_circuit import check_projection
from model.candidate_laws.reciprocal_seam.openwave.row_27.clock_reconstruction.decoder import decimal_band, generator_reading, probability_band, reconstruct
from model.candidate_laws.reciprocal_seam.openwave.row_27.clock_reconstruction.experiment import forecast_singlet, overlaps

HERE = Path(__file__).resolve().parent
REFERENCE = Fraction(-1, 2)   # coefficient of the untouched pair clock at coupling one
# Apparatus knowledge of each reading end: owner 1 held the double, so its moved word has link F + 3 and
# its coefficient is (F^2 - (F + 3)^2)/18 = -F/3 - 1/2. Owner 66 held the vacancy: F/3 - 1/2.
SLOPE = {1: Fraction(-1, 3), 66: Fraction(1, 3)}
COPIES, COVERAGE_ERROR, BANK_SEED = 2**20, Fraction(1, 100), 27640067
MOVING = ("calibration", "held_short", "held_long")


def link_values(owner, coefficient):
    """Whole link values, in charge thirds, whose coefficient lies in the interval."""
    ends = sorted((Fraction(str(c)) - REFERENCE) / SLOPE[owner] for c in coefficient)
    return list(range(math.ceil(ends[0]), math.floor(ends[1]) + 1))


def bands(panel, error):
    return {reader: probability_band(value, error) for reader, value in panel.items()}


def witness_change(initial, final, error):
    """Interval of the change of W = p_E + lambda_r p_P between the two matched cohorts."""
    start, end = bands(initial, error), bands(final, error)
    singlet = end["phase"][0] - start["phase"][1], end["phase"][1] - start["phase"][0]
    flux = end["flux"][0] - start["flux"][1], end["flux"][1] - start["flux"][0]
    scaled = sorted(REFERENCE * x for x in flux)
    return singlet[0] + scaled[0], singlet[1] + scaled[1]


def read_blind(observations):
    """Decode every cohort from its own readings. No setting, source label or exposure enters."""
    error = Fraction(str(observations["probability_allowance"]))
    visits = {}
    for row in observations["cohorts"]:
        key = row["cohort"], row["owner"]
        if row["role"] in visits.setdefault(key, {}):
            raise ValueError(f"{row['id']}: repeated visit")
        visits[key][row["role"]] = row
    readings = {}
    for (cohort, owner), panel in sorted(visits.items()):
        if panel.keys() != {"zero", *MOVING}:
            raise ValueError(f"{cohort}/{owner}: incomplete visits")
        zero = reconstruct(panel["zero"]["initial"], panel["zero"]["final"], error)
        if zero["status"] != "unresolved flux displacement":
            raise ValueError(f"{cohort}/{owner}: the zero-exposure visit moved")
        source = panel["calibration"]
        flux, singlet = (probability_band(source["final"][reader], error) for reader in ("flux", "phase"))
        coefficient, _ = generator_reading(source["initial"], flux, singlet, error)
        if coefficient is None:
            raise ValueError(f"{cohort}/{owner}: unresolved calibration displacement")
        band = decimal_band(*coefficient)
        entry = {"cohort": cohort, "owner": owner, "calibration_id": source["id"], "coefficient": band,
                 "link_thirds": link_values(owner, band), "held": [], "witness": []}
        for role in MOVING:
            row = panel[role]
            orbit = reconstruct(row["initial"], row["final"], error)   # raises unless the three queries fit one orbit
            if orbit["status"] != "resolved":
                raise ValueError(f"{row['id']}: a moving visit shows no displacement")
            low, high = witness_change(row["initial"], row["final"], error)
            entry["witness"].append({"id": row["id"], "role": role, "change": decimal_band(low, high),
                                     "verdict": "constant" if low <= 0 <= high else "changed"})
            if role != "calibration":
                # The held singlet and quadrature of this visit do not enter either forecast.
                entry["held"].append({"id": row["id"], "role": role,
                                      "forecast": forecast_singlet(band, row["initial"], row["final"]["flux"], error),
                                      "slowed_reference": forecast_singlet([REFERENCE, REFERENCE], row["initial"],
                                                                           row["final"]["flux"], error)})
        readings[cohort, owner] = entry
    for cohort in {c for c, _ in readings}:
        ends = [readings[cohort, owner]["link_thirds"] for owner in (1, 66)]
        if any(len(values) != 1 for values in ends) or ends[0][0] + ends[1][0]:
            raise ValueError(f"{cohort}: the two ends do not read one opposite whole link value")
    return readings


def gap(left, right):
    return max(0, left[0] - right[1], right[0] - left[1])


def rate_bound(difference, exposure):
    """Largest |s - 1| at which the reference clock run at rate s keeps its flux reading within `difference`.

    The flux drop sin^2(omega s t/2)/omega^2 rises with s through the first half swing, which holds the
    booked exposure. The bound covers every rate factor on that branch.
    """
    omega = math.sqrt(1 + float(REFERENCE) ** 2)
    angle = omega * exposure / 2
    if not 0 < angle < math.pi / 2:
        raise ValueError("The booked exposure lies outside the first half swing")
    targets = [math.sin(angle) ** 2 + sign * omega ** 2 * float(difference) for sign in (1, -1)]
    if not all(0 < target < 1 for target in targets):
        raise ValueError("The allowance does not bound a rate change")
    return max(abs(math.asin(math.sqrt(target)) / angle - 1) for target in targets)


def score(observations, key, source_map, readings):
    """Compare the blind readings with the settings, the source record and the withheld queries."""
    error = Fraction(str(observations["probability_allowance"]))
    rows = {row["id"]: row for row in observations["cohorts"]}
    settings = {row["id"]: row for row in key["cohorts"]}
    if rows.keys() != settings.keys() or len(rows) != len(observations["cohorts"]):
        raise ValueError("Observation and setting records differ")
    by_cohort = {}
    for setting in settings.values():
        by_cohort.setdefault((setting["cohort"], setting["owner"]), {})[setting["role"]] = setting
    arms = {(arm["arm"], arm["shot"]): arm for arm in source_map["arms"]}
    summary = {"cohort_ends": 0, "widest_coefficient_interval": 0.0, "held_forecasts": 0, "slowed_reference_excluded": 0,
               "slowed_reference_agrees": 0, "witness_changed": 0, "witness_constant": 0}
    margins, rival_gaps, changed, constant, identity, table = [], [], [], [], [], []
    for (cohort, owner), entry in sorted(readings.items()):
        visits = by_cohort[cohort, owner]
        setting = visits["calibration"]
        link, coefficient = setting["outward_link_thirds"], Fraction(setting["lambda"]).limit_denominator(18)
        source = arms[setting["arm"], setting["shot"]]["source"]
        if (link != (1 if owner == 1 else -1) * setting["winding_on_clock_seam"] * source["difference"]
                or coefficient != REFERENCE + SLOPE[owner] * link
                or source["difference"] != setting["source_charge_difference_thirds"]):
            raise ValueError(f"{cohort}/{owner}: the setting key disagrees with the source record")
        if entry["link_thirds"] != [link] or not entry["coefficient"][0] <= coefficient <= entry["coefficient"][1]:
            raise ValueError(f"{cohort}/{owner}: decoded link differs from the seam reading after the source word")
        summary["cohort_ends"] += 1
        summary["widest_coefficient_interval"] = max(summary["widest_coefficient_interval"],
                                                     entry["coefficient"][1] - entry["coefficient"][0])
        shift = coefficient - REFERENCE
        for record in entry["witness"]:
            row = rows[record["id"]]
            if (record["verdict"] == "changed") != (link != 0):
                raise ValueError(f"{record['id']}: witness verdict differs from the written link")
            (changed if link else constant).append(min(abs(x) for x in record["change"]) if link
                                                   else max(abs(x) for x in record["change"]))
            summary["witness_changed" if link else "witness_constant"] += 1
            # Proposition: the witness changes by d times the drop of the flux query.
            drop = Fraction(str(row["initial"]["flux"])) - Fraction(str(row["final"]["flux"]))
            center = (Fraction(str(row["final"]["phase"])) - Fraction(str(row["initial"]["phase"]))
                      + REFERENCE * -drop)
            identity.append(abs(center - shift * drop))
        for record in entry["held"]:
            measured = probability_band(rows[record["id"]]["final"]["phase"], error)
            forecast = [Fraction(str(x)) for x in record["forecast"]]
            if not (forecast[0] <= measured[0] and measured[1] <= forecast[1]):
                raise ValueError(f"{record['id']}: withheld singlet band leaves its forecast")
            margins.append(min(measured[0] - forecast[0], forecast[1] - measured[1]))
            excluded = not overlaps(record["slowed_reference"], measured)
            if excluded != (link != 0):
                raise ValueError(f"{record['id']}: wrong verdict on the slowed reference clock")
            summary["held_forecasts"] += 1
            summary["slowed_reference_excluded" if excluded else "slowed_reference_agrees"] += 1
            if excluded:
                rival_gaps.append(gap([Fraction(str(x)) for x in record["slowed_reference"]], measured))
        table.append({"arm": setting["arm"], "shot": setting["shot"], "owner": owner,
                      "source_charge_difference_thirds": source["difference"],
                      "winding_on_clock_seam": setting["winding_on_clock_seam"],
                      "outward_link_thirds": link, "decoded_link_thirds": entry["link_thirds"][0],
                      "coefficient": entry["coefficient"]})
    if max(identity) > 2 * (1 + abs(REFERENCE)) * error:
        raise ValueError("Witness change differs from the generator shift times the flux drop")

    visit = {(s["arm"], s["shot"], s["owner"], s["role"]): name for name, s in settings.items()}

    def reading(arm, shot, owner, role, reader):
        return float(Fraction(str(rows[visit[arm, shot, owner, role]]["final"][reader])))

    def separation(left, right, reader):
        return min(abs(reading(*left, owner, role, reader) - reading(*right, owner, role, reader))
                   for owner in (1, 66) for role in MOVING)

    def agreement(left, right, readers=("flux", "phase", "phase_y")):
        return max(abs(reading(*left, owner, role, reader) - reading(*right, owner, role, reader))
                   for owner in (1, 66) for role in MOVING for reader in readers)

    # Three returns of the same stocks at the same electric work on the prepared word.
    matched = [("clock_face_plus", 0), ("clock_face_minus", 0), ("other_face_plus", 0)]
    work = {arms[arm]["words"][0]["electric_work"] for arm in matched}
    if work != {"1/3"} or any(arms[arm]["words"][0]["owners_with_changed_stock"] for arm in matched):
        raise ValueError("The three returns are not matched in work and stocks")
    pairs = [(a, b) for i, a in enumerate(matched) for b in matched[i + 1:]]
    # Sources of equal gap: a fitted frequency reads them equal and the singlet separates them.
    equal_gap = [(("clock_face_plus", 0), ("clock_face_plus", 3)), (("untouched", 0), ("clock_face_plus", 13))]
    # Different sources that leave the same link: the clock cannot tell them apart.
    same_link = [(("clock_face_minus", 0), ("clock_face_plus", 7)), (("untouched", 0), ("gateway_return", 0)),
                 (("untouched", 0), ("other_face_plus", 0)), (("untouched", 0), ("backtrack", 0)),
                 (("untouched", 0), ("clock_face_plus", 4))]
    # A return that stores the same link energy off the clock seam: bound the rate change it could have caused.
    numerator, denominator = settings[visit["untouched", 0, 1, "calibration"]]["exposure_over_pi"]
    stored = max(abs(reading("other_face_plus", 0, owner, "calibration", "flux")
                     - reading("untouched", 0, owner, "calibration", "flux")) for owner in (1, 66))
    rate = rate_bound(Fraction(str(stored)) + 2 * error, math.pi * numerator / denominator)
    refusals = [mount["refusal"] for mount in arms["pair_circuit", 0]["mounts"]]
    if len(refusals) != 2 or any(w["owners_with_changed_stock"] for w in arms["pair_circuit", 0]["words"]):
        raise ValueError("The pair-circuit control has to restore every stock and be refused at both ends")
    if (summary["cohort_ends"], summary["held_forecasts"], summary["slowed_reference_excluded"],
            summary["witness_changed"], summary["witness_constant"]) != (24, 48, 28, 42, 30):
        raise ValueError("Incomplete fixed panel")
    summary.update(
        widest_coefficient_interval=round(summary["widest_coefficient_interval"], 8),
        smallest_forecast_containment_margin=math.floor(min(margins) * 10**8) / 10**8,
        smallest_gap_to_slowed_reference=math.floor(min(rival_gaps) * 10**8) / 10**8,
        smallest_witness_change=math.floor(min(changed) * 10**8) / 10**8,
        largest_constant_witness_bound=math.ceil(max(constant) * 10**8) / 10**8,
        largest_witness_identity_residual=float(max(identity)),
        matched_work={"electric_work_on_prepared_word": "1/3",
                      "smallest_singlet_separation": round(min(separation(a, b, "phase") for a, b in pairs), 8)},
        rate_change_bound_at_stored_work=math.ceil(rate * 10**8) / 10**8,
        equal_gap_sources=[{"pair": [list(a), list(b)], "largest_flux_and_quadrature_difference":
                            agreement(a, b, ("flux", "phase_y")), "smallest_singlet_separation":
                            round(separation(a, b, "phase"), 8)} for a, b in equal_gap],
        same_link_sources=[{"pair": [list(a), list(b)], "largest_reading_difference": agreement(a, b)}
                           for a, b in same_link],
        pair_circuit_refusals=refusals)
    return {"summary": summary, "readings": table}


def counted(observations, key, source_map):
    """Replace every probability by a seeded count of independent copies and decode the counts."""
    rng = np.random.default_rng(BANK_SEED)
    queries = sum(len(row[epoch]) for row in observations["cohorts"] for epoch in ("initial", "final"))
    # Hoeffding half-width for all queries at once, rounded up, plus the compiler allowance of the records.
    radius = Fraction(math.isqrt(math.ceil(math.log(2 * queries / COVERAGE_ERROR) / (2 * COPIES) * 10**16)) + 1, 10**8)
    allowance = radius + Fraction(str(observations["probability_allowance"]))
    bank = {"probability_allowance": str(allowance), "cohorts": []}
    for row in observations["cohorts"]:
        drawn = {epoch: {reader: str(Fraction(int(rng.binomial(COPIES, min(1.0, max(0.0, p)))), COPIES))
                         for reader, p in row[epoch].items()} for epoch in ("initial", "final")}
        bank["cohorts"].append({**row, **drawn})
    readings = read_blind(bank)
    result = score(bank, key, source_map, readings)["summary"]
    return {"copies_per_query": COPIES, "queries": queries, "seed": BANK_SEED,
            "joint_coverage_at_least": str(1 - COVERAGE_ERROR), "probability_allowance": float(allowance),
            **{name: result[name] for name in ("cohort_ends", "widest_coefficient_interval", "held_forecasts",
                                               "smallest_forecast_containment_margin", "slowed_reference_excluded",
                                               "smallest_gap_to_slowed_reference", "witness_changed",
                                               "smallest_witness_change", "witness_constant",
                                               "rate_change_bound_at_stored_work")}}


def retained_outcomes(observations, branches):
    """Every reading is the hit weight of a query whose three outcomes are on record, with no refusal."""
    rows = {row["id"]: row for row in observations["cohorts"]}
    panels = branches["cohorts"]
    if branches["outcomes"] != [0, 1, "refused"] or {panel["id"] for panel in panels} != rows.keys() or len(panels) != len(rows):
        raise ValueError("Outcome branches and observations differ")
    for panel in panels:
        check_projection(panel, rows[panel["id"]], 2e-10)
    return sum(len(panel[epoch]) for panel in panels for epoch in ("initial", "final"))


def run():
    names = ("observations.json", "scoring.json", "source-map.json", "branches.json")
    blobs = {name: (HERE / name).read_bytes() for name in names}
    observations, key, source_map, branches = (loads(blobs[name]) for name in names)
    queries = retained_outcomes(observations, branches)
    readings = read_blind(observations)
    result = score(observations, key, source_map, readings)
    result["summary"]["queries_with_three_retained_outcomes"] = queries
    return {"schema": "oph.row27.source-written-clock.v1",
            "input_sha256": {name: hashlib.sha256(blob).hexdigest() for name, blob in blobs.items()},
            "blind": [readings[k] for k in sorted(readings)], **result,
            "counted": counted(observations, key, source_map)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not args.write and not args.verify:
        # With no setting key a reader still decodes every cohort.
        blind = read_blind(loads((HERE / "observations.json").read_bytes()))
        print(json.dumps([blind[k] for k in sorted(blind)], indent=1))
    else:
        result = run()
        receipt = HERE / "result.json"
        if args.write:
            receipt.write_bytes((json.dumps(result, indent=1, allow_nan=False) + "\n").encode())
        elif not matches(receipt, result):
            raise SystemExit("The source-written clock result differs from its stored receipt")
        s = result["summary"]
        print(f"{s['cohort_ends']} cohort ends decoded, {s['held_forecasts']} withheld singlets forecast, "
              f"{s['slowed_reference_excluded']} slowed-reference forecasts excluded")

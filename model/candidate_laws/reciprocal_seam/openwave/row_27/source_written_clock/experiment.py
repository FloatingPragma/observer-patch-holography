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
# Declared function of the commissioned circuit at coupling one, known to the reader with its end of the
# seam. The circuit gives a link value F the energy F^2/18. Owner 1 held the double, so its moved word has
# link F + 3 and its coefficient is (F^2 - (F + 3)^2)/18 = -F/3 - 1/2. Owner 66 held the vacancy: F/3 - 1/2.
REFERENCE = Fraction(-1, 2)
SLOPE = {1: Fraction(-1, 3), 66: Fraction(1, 3)}
MOVING = ("calibration", "held_short", "held_long")
EXPOSURES = {"zero": [0, 1], "calibration": [1, 2], "held_short": [1, 3], "held_long": [5, 8]}   # booked, in units of pi
COPIES, COVERAGE_ERROR, BANK_SEED = 2**20, Fraction(1, 100), 27640067


def down(value):
    return math.floor(Fraction(value) * 10**8) / 10**8


def up(value):
    return math.ceil(Fraction(value) * 10**8) / 10**8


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
    """Decode every cohort from its own readings.

    The reader uses the allowance, the cohort token that joins the two ends and the four visits of one
    preparation, the reading end, the role of each visit and the readings. Record names serve as labels.
    """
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
        zero_bands = bands(panel["zero"]["final"], error)
        for query, expected in (("flux", 1), ("phase", Fraction(1, 2)), ("phase_y", Fraction(1, 2))):
            low, high = zero_bands[query]
            if not low <= expected <= high:
                raise ValueError(f"{cohort}/{owner}: zero-exposure {query} excludes the prepared word")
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
            raise ValueError(f"{cohort}: the two ends do not read one whole link value with opposite signs")
    return readings


def gap(left, right):
    return max(0, left[0] - right[1], right[0] - left[1])


def check_key(observations, key, source_map):
    """The setting key has to describe the observations and agree with the source map on every visit."""
    rows = {row["id"]: row for row in observations["cohorts"]}
    settings = {row["id"]: row for row in key["cohorts"]}
    if rows.keys() != settings.keys() or len(rows) != len(observations["cohorts"]) or len(settings) != len(key["cohorts"]):
        raise ValueError("Observation and setting records differ")
    arms = {(arm["arm"], arm["shot"]): arm for arm in source_map["arms"]}

    def digest(*parts):
        return hashlib.sha256(json.dumps([key["salt"], *parts], separators=(",", ":")).encode()).hexdigest()[:12]

    if len({(s["arm"], s["shot"], s["owner"], s["role"]) for s in settings.values()}) != len(settings):
        raise ValueError("Two key rows name one visit")
    for name, setting in settings.items():
        row, arm = rows[name], arms[setting["arm"], setting["shot"]]
        # The salted names bind every row to its visit and every token to one preparation.
        if (name != digest("source-written-clock", setting["arm"], setting["shot"], setting["owner"], setting["exposure_over_pi"])
                or setting["cohort"] != digest("cohort", setting["arm"], setting["shot"])
                or (row["cohort"], row["owner"], row["role"]) != (setting["cohort"], setting["owner"], setting["role"])):
            raise ValueError(f"{name}: the key names another cohort, end or visit")
        mount = next(m for m in arm["mounts"] if m["owner"] == setting["owner"])
        link, source = setting["outward_link_thirds"], arm["source"]
        if (setting["exposure_over_pi"] != EXPOSURES[setting["role"]] or mount.get("outward_link_thirds") != link
                or link != (1 if setting["owner"] == 1 else -1) * setting["winding_on_clock_seam"] * source["difference"]
                or (setting["source_labels"], setting["source_charge_difference_thirds"]) != (source["labels"], source["difference"])
                or abs(Fraction(setting["lambda"]) - REFERENCE - SLOPE[setting["owner"]] * link) > Fraction(1, 10**12)):
            raise ValueError(f"{name}: the setting key disagrees with the source map")
        # The coefficient is minus the difference of the link energies of the two words after the source word.
        if REFERENCE + SLOPE[setting["owner"]] * link != -Fraction(arm["word_energy_gap"][-1]):
            raise ValueError(f"{name}: the coefficient differs from the energy difference of the two words")
    return rows, settings, arms


def score(observations, key, source_map, readings):
    """Compare the blind readings with the settings, the source record and the withheld queries."""
    error = Fraction(str(observations["probability_allowance"]))
    rows, settings, arms = check_key(observations, key, source_map)
    by_cohort = {}
    for setting in settings.values():
        by_cohort.setdefault((setting["cohort"], setting["owner"]), {})[setting["role"]] = setting
    summary = {"cohort_ends": 0, "held_forecasts": 0, "slowed_reference_excluded": 0, "slowed_reference_agrees": 0,
               "witness_changed": 0, "witness_constant": 0}
    widths, margins, rival_gaps, changed, constant, identity, table = [], [], [], [], [], [], []
    distinct = {"forecasts": set(), "witness_changes": set()}
    for (cohort, owner), entry in sorted(readings.items()):
        setting = by_cohort[cohort, owner]["calibration"]
        link, coefficient = setting["outward_link_thirds"], REFERENCE + SLOPE[owner] * setting["outward_link_thirds"]
        if entry["link_thirds"] != [link] or not entry["coefficient"][0] <= coefficient <= entry["coefficient"][1]:
            raise ValueError(f"{cohort}/{owner}: decoded link differs from the seam reading after the source word")
        summary["cohort_ends"] += 1
        widths.append(Fraction(str(entry["coefficient"][1])) - Fraction(str(entry["coefficient"][0])))
        shift = coefficient - REFERENCE
        for record in entry["witness"]:
            row = rows[record["id"]]
            if (record["verdict"] == "changed") != (link != 0):
                raise ValueError(f"{record['id']}: witness verdict differs from the written link")
            (changed if link else constant).append((min if link else max)(abs(Fraction(str(x))) for x in record["change"]))
            if link:
                distinct["witness_changes"].add(tuple(record["change"]))
            summary["witness_changed" if link else "witness_constant"] += 1
            # Proposition: the witness changes by d times the drop of the flux query.
            drop = Fraction(str(row["initial"]["flux"])) - Fraction(str(row["final"]["flux"]))
            center = Fraction(str(row["final"]["phase"])) - Fraction(str(row["initial"]["phase"])) - REFERENCE * drop
            identity.append(abs(center - shift * drop))
        for record in entry["held"]:
            measured = probability_band(rows[record["id"]]["final"]["phase"], error)
            forecast = [Fraction(str(x)) for x in record["forecast"]]
            if not (forecast[0] <= measured[0] and measured[1] <= forecast[1]):
                raise ValueError(f"{record['id']}: withheld singlet band leaves its forecast")
            margins.append(min(measured[0] - forecast[0], forecast[1] - measured[1]))
            distinct["forecasts"].add(tuple(record["forecast"]))
            excluded = not overlaps(record["slowed_reference"], measured)
            if excluded != (link != 0):
                raise ValueError(f"{record['id']}: wrong verdict on the slowed reference clock")
            summary["held_forecasts"] += 1
            summary["slowed_reference_excluded" if excluded else "slowed_reference_agrees"] += 1
            if excluded:
                rival_gaps.append(gap([Fraction(str(x)) for x in record["slowed_reference"]], measured))
        table.append({"arm": setting["arm"], "shot": setting["shot"], "owner": owner,
                      "source_charge_difference_thirds": setting["source_charge_difference_thirds"],
                      "winding_on_clock_seam": setting["winding_on_clock_seam"],
                      "outward_link_thirds": link, "decoded_link_thirds": entry["link_thirds"][0],
                      "coefficient": entry["coefficient"]})
    if max(identity) > 2 * (1 + abs(REFERENCE)) * error:
        raise ValueError("Witness change differs from the generator shift times the flux drop")
    if (summary["cohort_ends"], summary["held_forecasts"], summary["slowed_reference_excluded"],
            summary["witness_changed"], summary["witness_constant"]) != (24, 48, 28, 42, 30):
        raise ValueError("Incomplete fixed panel")

    visit = {(s["arm"], s["shot"], s["owner"], s["role"]): name for name, s in settings.items()}

    def reading(arm, shot, owner, role, reader):
        return Fraction(str(rows[visit[arm, shot, owner, role]]["final"][reader]))

    def separation(left, right, reader):
        return min(abs(reading(*left, owner, role, reader) - reading(*right, owner, role, reader))
                   for owner in (1, 66) for role in MOVING)

    def agreement(left, right, readers=("flux", "phase", "phase_y")):
        return max(abs(reading(*left, owner, role, reader) - reading(*right, owner, role, reader))
                   for owner in (1, 66) for role in MOVING for reader in readers)

    # Three returns of the same two stocks that store the same electric work on the prepared word w0.
    matched = [("clock_face_plus", 0), ("clock_face_minus", 0), ("other_face_plus", 0)]
    work = {arm: [arms[arm]["words"][word]["electric_work"] for word in (0, 1)] for arm in matched}
    if {w[0] for w in work.values()} != {"1/3"} or any(arms[arm]["words"][word]["owners_with_changed_stock"]
                                                       for arm in matched for word in (0, 1)):
        raise ValueError("The three returns are not matched in work on the prepared word and in stocks")
    pairs = [(a, b) for i, a in enumerate(matched) for b in matched[i + 1:]]
    # Sources of equal gap: a fitted frequency reads them equal and the singlet separates them.
    equal_gap = [(("clock_face_plus", 0), ("clock_face_plus", 3)), (("untouched", 0), ("clock_face_plus", 13))]
    control = arms["pair_circuit", 0]
    refusals = [mount.get("refusal") for mount in control["mounts"]]
    if len(refusals) != 2 or None in refusals or any(w["owners_with_changed_stock"] for w in control["words"]):
        raise ValueError("The pair-circuit control has to restore every stock and fail the mount check at both ends")
    # The instrument is compiled from its end and its link value alone. Count the numerically distinct content.
    panels = {tuple(row["final"][reader] for reader in ("flux", "phase", "phase_y"))
              for name, row in rows.items() if settings[name]["role"] in MOVING}
    summary.update(
        widest_coefficient_interval=up(max(widths)),
        smallest_forecast_containment_margin=down(min(margins)),
        smallest_gap_to_slowed_reference=down(min(rival_gaps)),
        smallest_witness_change=down(min(changed)),
        largest_constant_witness_bound=up(max(constant)),
        largest_witness_identity_residual=float(max(identity)),
        distinct_moving_panels=len(panels), distinct_held_forecasts=len(distinct["forecasts"]),
        distinct_witness_changes=len(distinct["witness_changes"]),
        distinct_link_values=len({s["outward_link_thirds"] for s in settings.values() if s["owner"] == 1}),
        matched_work={"electric_work_on_w0_and_w1": {arm: w for (arm, _), w in work.items()},
                      "smallest_singlet_separation": down(min(separation(a, b, "phase") for a, b in pairs))},
        equal_gap_sources=[{"pair": [list(a), list(b)], "largest_flux_and_quadrature_difference":
                            float(agreement(a, b, ("flux", "phase_y"))), "smallest_singlet_separation":
                            down(separation(a, b, "phase"))} for a, b in equal_gap],
        pair_circuit_mount_check=refusals)
    return {"summary": summary, "readings": table}


def counted(observations, key, source_map):
    """Replace every probability by a seeded draw of independent copies and decode the draws."""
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
    result = score(bank, key, source_map, read_blind(bank))["summary"]
    return {"copies_per_query": COPIES, "queries": queries, "seed": BANK_SEED,
            "joint_coverage_at_least": str(1 - COVERAGE_ERROR), "probability_allowance": float(allowance),
            **{name: result[name] for name in ("cohort_ends", "widest_coefficient_interval", "held_forecasts",
                                               "smallest_forecast_containment_margin", "slowed_reference_excluded",
                                               "smallest_gap_to_slowed_reference", "witness_changed",
                                               "smallest_witness_change", "witness_constant")}}


def retained_outcomes(observations, branches):
    """Every reading is the hit weight of a query whose three outcomes are on record."""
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
        # The reader needs no setting key.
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

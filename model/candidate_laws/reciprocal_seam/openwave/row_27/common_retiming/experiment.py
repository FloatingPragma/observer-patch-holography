"""Read hands, light and a tag on matched copies and ask whether one factor re-times them alike.

The reader receives the records of a reference preparation and of a test
preparation, the declared booking and an allowance. It receives no source
label, no stock of the guard or the reservoir, no orientation and no planted
setting. The records hold each witness's own seven stock outcomes and the
withheld records as well. The name of a change rests on the calibration records
alone: the hands without a dwell and at landmark 12 and the two prompt echoes.
The withheld hands, the held echo and the tag enter the scoring of the
forecasts and the report on the tag. The scoring then opens the setting key.
"""

from hashlib import sha256
from itertools import product
from math import asin, ceil, floor, log, pi, sin, sqrt, tau
from pathlib import Path
import argparse
import json

import numpy as np

HERE = Path(__file__).resolve().parent
OBSERVATIONS = HERE / "observations.json"
KEY = HERE / "scoring.json"
MAP = HERE / "source-map.json"
OUT = HERE / "result.json"
STEP = pi / 24
ALLOWANCE = 1e-9
SEED, COPIES = 27640071, 2**20
# The two-quadrature hand of a station: gap, swing and exposure unit of the registered clock audit.
GAP, SWING, UNIT = (5 - sqrt(5)) / 2, sqrt(3) / 12, pi / 6
EXPECTED = {"null": "no change", "source": "contact visibility", "loop_source": "no change",
            "planted_common": "common re-timing", "planted_hand_rate": "hand rate only",
            "planted_reply_wait": "reply wait", "planted_detuning": "changed generator"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rounded(value):
    """Floats to nine decimals, so that a receipt does not depend on the last bits of a platform."""
    if isinstance(value, float):
        return round(value, 9) + 0.0
    if isinstance(value, dict):
        return {k: rounded(v) for k, v in value.items()}
    if isinstance(value, list):
        return [rounded(v) for v in value]
    return value


def span(function, *intervals):
    """The range of a function that is monotone in each argument over a box."""
    values = [function(*corner) for corner in product(*intervals)]
    return [min(values), max(values)]


def overlap(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def gap(a, b):
    return max(a[0] - b[1], b[0] - a[1], 0.0)


def moved(visit, prepared):
    return 0.5 * sum(abs(x - y) for x, y in zip(visit["stock"], prepared["stock"], strict=True))


def fit_hand(hand, allowance):
    """Visibility from the prepared parity, phase from the moved share of the witness's own stock."""
    visits = {v["landmark"]: v for v in hand["visits"]}
    prepared, share = visits[0], 7 * allowance
    for visit in hand["visits"]:
        total = sum(visit["stock"])
        parity = visit["parity"]
        complete = abs(total - 1) < 1e-9 and abs(parity["odd"] + parity["even"] + parity["refused"] - 1) < 1e-9
        require(complete and len(visit["stock"]) == 7 and min(visit["stock"]) >= 0, f"{hand['bond']}: incomplete instrument")
        require(parity["refused"] == 0, f"{hand['bond']}: a refused query entered a reading")
    require(sorted(visits) == [0, 8, 12, 15] and len(hand["visits"]) == 4, f"{hand['bond']}: incomplete visits")
    odd = prepared["parity"]["odd"]
    # The hand rule holds where the exchanged word of every prepared word is absent and the partner stock is sharp.
    # An absent exchanged word keeps the parity at or below one half; a birth seam, odd under the exchange, reads 1.
    require(odd <= 0.5 + allowance, f"{hand['bond']}: a parity above one half lies outside the hand rule")
    visibility = [max(0.0, 2 * (odd - allowance)), min(1.0, 2 * (odd + allowance))]
    fit = {"bond": hand["bond"], "visibility": visibility, "dark": visibility[0] == 0.0,
           "parity_drift": {str(n): abs(v["parity"]["odd"] - odd) for n, v in visits.items() if n},
           "moved": {str(n): [max(0.0, moved(v, prepared) - share), moved(v, prepared) + share] for n, v in visits.items() if n}}
    if not fit["dark"]:
        ratio = [min(1.0, max(0.0, fit["moved"]["12"][0] / visibility[1])), min(1.0, fit["moved"]["12"][1] / visibility[0])]
        fit["rate"] = [2 * asin(sqrt(x)) / (12 * STEP) for x in ratio]
        require(fit["rate"][0] > 0, f"{hand['bond']}: a visible hand shows no moved share at the calibration visit")
        # The point value: the same reading with no allowance.
        fit["rate_point"] = 2 * asin(sqrt(min(1.0, moved(visits[12], prepared) / (2 * odd)))) / (12 * STEP)
    return fit


def fit_light(reference, test, timing):
    far, near = (lambda r, name=name: r[name]["return_landmark"] for name in ("far", "near"))
    require(timing >= 0 and all(near(r) - far(r) > 2 * timing for r in (reference, test)),
            "the echo spacing is unresolved at this timing allowance")
    width = [-2 * timing, 2 * timing]
    factor = span(lambda a, b: (near(reference) - far(reference) + a) / (near(test) - far(test) + b), width, width)
    wait = span(lambda k, t, r: t - r / k, factor,
                [far(test) - timing, far(test) + timing],
                [far(reference) - timing, far(reference) + timing])
    return {"factor": factor, "wait": wait}


def forecast_hand(visibility, rate, landmark):
    if visibility[0] == 0.0:
        return [0.0, visibility[1]]  # The calibration cannot resolve a rate.
    low, high = (r * landmark * STEP for r in rate)
    ends = [sin(low / 2) ** 2, sin(high / 2) ** 2]
    trough = ceil(low / tau) <= floor(high / tau)
    peak = ceil((low - pi) / tau) <= floor((high - pi) / tau)
    return [visibility[0] * (0.0 if trough else min(ends)),
            visibility[1] * (1.0 if peak else max(ends))]


def read(reference, test, booking, allowance, timing):
    """Everything the reader concludes about one comparison, from the observer records alone."""
    require(booking == {"exposure_per_landmark_at_reference_cadence": "pi/24", "calibration_landmark": 12,
                        "held_landmarks": [8, 15], "prepared_landmark": 0, "updates_per_landmark_at_reference_cadence": 1},
            "another booking than the declared one")
    require(set(reference) == set(test) == {"hands", "light", "tag"}, "a record holds more than hands, light and tag")
    hands = [(fit_hand(a, allowance), fit_hand(b, allowance)) for a, b in zip(reference["hands"], test["hands"], strict=True)]
    light = fit_light(reference["light"], test["light"], timing)
    drift = 2 * allowance
    rows, one = [], [1.0, 1.0]
    for before, after in hands:
        require(before["bond"] == after["bond"], "the two records name different bonds")
        row = {"bond": after["bond"], "visibility_reference": before["visibility"], "visibility_test": after["visibility"],
               "visibility_changed": not overlap(before["visibility"], after["visibility"]),
               "generator_changed": after["parity_drift"]["12"] > drift,
               "largest_parity_drift": max(after["parity_drift"].values())}
        if not before["dark"] and not after["dark"]:
            row["factor"] = span(lambda x, y: x / y, after["rate"], before["rate"])
            row["factor_point"] = after["rate_point"] / before["rate_point"]
        elif before["dark"] != after["dark"]:
            row["factor"] = None  # no factor maps a hand without visibility to one with visibility
        rows.append(row)
    factors = [row["factor"] for row in rows if row.get("factor")]
    hand_one = all(overlap(f, one) for f in factors)
    light_one, no_wait = overlap(light["factor"], one), overlap(light["wait"], [0.0, 0.0])
    if any(row["generator_changed"] for row in rows):
        verdict = "changed generator"
    elif any(row["visibility_changed"] for row in rows):
        verdict = "contact visibility"
    elif hand_one and light_one and no_wait:
        verdict = "no change"
    elif not hand_one and not light_one and no_wait and all(overlap(f, light["factor"]) for f in factors):
        verdict = "common re-timing"
    elif not hand_one and light_one and no_wait:
        verdict = "hand rate only"
    elif hand_one and light_one and not no_wait:
        verdict = "reply wait"
    else:
        verdict = "mixed"

    # Withheld records: the hands at landmarks 8 and 15, the held echo and the tag of the test preparation.
    common = light["factor"]  # the common model takes its one factor from the two calibration echoes
    forecasts = {"common": [], "contact": []}
    share = 7 * allowance
    for (before, after), row in zip(hands, rows, strict=True):
        held = {v["landmark"]: v for v in test["hands"][rows.index(row)]["visits"]}
        prepared = held[0]
        for n in booking["held_landmarks"]:
            band = [moved(held[n], prepared) - share, moved(held[n], prepared) + share]
            rate = before.get("rate", one)
            predicted = {"common": forecast_hand(before["visibility"], span(lambda k, r: k * r, common, rate), n),
                         "contact": forecast_hand(after["visibility"], after.get("rate", one), n)}
            for model, interval in predicted.items():
                forecasts[model].append({"record": f"hand {after['bond'][0]} at landmark {n}", "forecast": interval, "band": band,
                                         "holds": overlap(interval, band), "miss": gap(interval, band)})
    echo = test["light"]["near_held"]["return_landmark"]
    band = [echo - timing, echo + timing]
    held_reference = reference["light"]["near_held"]["return_landmark"]
    reference_band = [held_reference - timing, held_reference + timing]
    predicted = {"common": span(lambda r, k: r / k, reference_band, common),
                 "contact": span(lambda r, k, w: r / k + w, reference_band, light["factor"], light["wait"])}
    for model, interval in predicted.items():
        forecasts[model].append({"record": "held echo off the near contact", "forecast": interval, "band": band,
                                 "holds": overlap(interval, band), "miss": gap(interval, band)})
    before, after = reference["tag"]["far_first_landmark"], test["tag"]["far_first_landmark"]
    require(len(before) == 1, "the reference tag has more than one first landmark")
    (landmark,) = map(float, before)
    interval = span(lambda r, k: r / k, [landmark - timing, landmark + timing], common)
    marks = {float(k): v for k, v in after.items()}
    inside = sum(v for k, v in marks.items() if overlap([k - timing, k + timing], interval))
    tag = {"share_at_the_retimed_landmark": inside, "holds_the_common_forecast": inside + allowance >= 1.0}
    return {"verdict": verdict, "tag_split": len(marks) > 1, "tag": tag, "parity_allowance": drift, "light": light, "hands": rows,
            "forecasts": forecasts,
            "held": {model: {"holds": sum(f["holds"] for f in rows_), "of": len(rows_),
                             "least_miss": min((f["miss"] for f in rows_ if not f["holds"]), default=None)}
                     for model, rows_ in forecasts.items()}}


def read_all(observations, allowance=None, timing=0.0):
    require(observations["allowance"] == ALLOWANCE, "another allowance than the declared one")
    allowance = observations["allowance"] if allowance is None else allowance
    return {token: read(observations["records"][names["reference"]], observations["records"][names["test"]],
                        observations["booking"], allowance, timing)
            for token, names in observations["comparisons"].items()}


def draws(observations):
    """Replace every computed probability by a seeded draw of independent copies. These are draws, no outcomes of the law."""
    rng = np.random.default_rng(SEED)
    drawn = json.loads(json.dumps(observations))
    entries = 0
    for name in sorted(drawn["records"]):
        for hand in drawn["records"][name]["hands"]:
            for visit in hand["visits"]:
                stock = np.array(visit["stock"], dtype=float)
                visit["stock"] = (rng.multinomial(COPIES, stock / stock.sum()) / COPIES).tolist()
                odd = int(rng.binomial(COPIES, visit["parity"]["odd"])) / COPIES
                visit["parity"] = {"odd": odd, "even": 1 - odd, "refused": 0}
                entries += 8
    allowance = sqrt(log(2 * entries / 0.01) / (2 * COPIES))
    # The timing allowance of a station's two-quadrature hand at the same number of copies: a bound of the
    # hand model of the owning package, with no hand drawn here.
    panels, stop = 3 * len(drawn["records"]), 26
    click = sqrt(log(4 * panels * (stop + 1) / 0.01) / (2 * COPIES))
    timing = 2 * asin(sqrt(2) * click / SWING) / (GAP * UNIT)
    return drawn, allowance, timing, entries


def score(readings, key, observations, source_map):
    """Open the setting key: every record has to be the acquired record of its named setting."""
    require(observations["schema"] == "oph.row27.common-retiming.observations.v1" and key["schema"] == "oph.row27.common-retiming.setting-key.v1",
            "another schema of the observations or the setting key")
    require(set(readings) == set(key["comparisons"]) == set(observations["comparisons"]), "observation and setting records differ")
    rows, used = [], set()
    for index, token in enumerate(sha256(f"{key['salt']}|comparison|{i}".encode()).hexdigest()[:16] for i in range(len(readings))):
        require(token in key["comparisons"], "a comparison name is no salted digest")
        setting, names = key["comparisons"][token], observations["comparisons"][token]
        expected_names = {role: sha256(f"{key['salt']}|{index}|{role}".encode()).hexdigest()[:16] for role in ("reference", "test")}
        require(names == expected_names, "a record name is no salted digest of its comparison")
        used.update(names.values())
        reference, test = (observations["records"][names[role]] for role in ("reference", "test"))
        arm = source_map["arms"][setting["orientation"] + "|reference"]
        require(reference["hands"] == arm["hands"], "the reference record is no acquired reference arm")
        if setting["kind"] in ("null", "source"):
            arm = source_map["arms"][setting["orientation"] + ("|source" if setting["kind"] == "source" else "|reference")]
            require(test["hands"] == arm["hands"], "the test record is no acquired arm of its setting")
            require(test["tag"]["far_first_landmark"] == {str(b["far_first"]): eval_fraction(b["probability"]) for b in arm["tag"]},
                    "the tag record is no acquired tag of its setting")
            transcript = source_map["light"]["transcript"]
            require(all(test["light"][k]["return_landmark"] == transcript[k]["returned"] for k in transcript),
                    "the light record is no acquired echo")
        reading = readings[token]
        rows.append({"token": token, "kind": setting["kind"], "orientation": setting["orientation"], "setting": setting["setting"],
                     "verdict": reading["verdict"], "expected": EXPECTED[setting["kind"]],
                     "verdict_correct": reading["verdict"] == EXPECTED[setting["kind"]],
                     "tag_split": reading["tag_split"], "tag": reading["tag"], "held": reading["held"],
                     "light_factor": reading["light"]["factor"], "light_wait": reading["light"]["wait"],
                     "hand_factors": [row.get("factor") for row in reading["hands"]],
                     "hand_factor_points": [row.get("factor_point") for row in reading["hands"]],
                     "visibility_changed": [row["bond"][0] for row in reading["hands"] if row["visibility_changed"]]})
        if setting["kind"] in ("null", "source", "loop_source"):
            # On a registered preparation every record has to follow the contact forecast at the one declared rate.
            moved_stock = setting["kind"] == "source"
            require(all(f is None or f[0] <= 1.0 <= f[1] for f in rows[-1]["hand_factors"]), f"{token}: a hand changes its rate")
            require(reading["held"]["contact"]["holds"] == reading["held"]["contact"]["of"], f"{token}: a withheld record leaves its contact forecast")
            require(max(row["largest_parity_drift"] for row in reading["hands"]) <= reading["parity_allowance"], f"{token}: a parity drifts along a dwell")
            require(reading["tag_split"] == moved_stock, f"{token}: the tag record does not follow the stock at the guard")
            require(rows[-1]["visibility_changed"] == ([h["bond"][0] for h in test["hands"][:3]] if moved_stock else []),
                    f"{token}: the visibility of a hand does not follow the stock at the guard")
            require(overlap(reading["light"]["factor"], [1.0, 1.0]) and overlap(reading["light"]["wait"], [0.0, 0.0]), f"{token}: a light record changes")
        planted = setting["setting"] or {}
        if setting["kind"] in ("planted_common", "planted_hand_rate"):
            recovered = [f for f in rows[-1]["hand_factors"] if f] + ([reading["light"]["factor"]] if setting["kind"] == "planted_common" else [])
            require(recovered and all(f[0] <= planted["factor"] <= f[1] for f in recovered), f"{token}: the recovered factor differs from the planted one")
        if setting["kind"] == "planted_reply_wait":
            require(reading["light"]["wait"][0] <= planted["wait"] <= reading["light"]["wait"][1], f"{token}: the recovered wait differs from the planted one")
    require(used == set(observations["records"]), "a record belongs to no comparison")
    return rows


def eval_fraction(text):
    numerator, _, denominator = text.partition("/")
    return int(numerator) / int(denominator or 1)


def tally(rows, kind, model):
    chosen = [row["held"][model] for row in rows if row["kind"] == kind]
    misses = [h["least_miss"] for h in chosen if h["least_miss"] is not None]
    return {"comparisons": len(chosen), "held_records": sum(h["of"] for h in chosen), "hold": sum(h["holds"] for h in chosen),
            "least_miss": min(misses, default=None)}


def tag_tally(rows, kind):
    chosen = [row["tag"] for row in rows if row["kind"] == kind]
    return {"at_the_retimed_landmark": sum(t["holds_the_common_forecast"] for t in chosen), "of": len(chosen),
            "least_share": min(t["share_at_the_retimed_landmark"] for t in chosen)}


def spread(rows, field):
    """The largest distance of a hand factor of the registered preparations from one."""
    values = [f for row in rows if row["kind"] in ("null", "source", "loop_source") for f in row[field] if f is not None]
    return max(abs(x - 1) for f in values for x in (f if isinstance(f, list) else [f]))


def run(observations=None, key=None, source_map=None):
    stored = [json.loads(p.read_bytes()) for p in (OBSERVATIONS, KEY, MAP)]
    observations, key, source_map = (given or kept for given, kept in zip((observations, key, source_map), stored, strict=True))
    readings = read_all(observations)
    rows = score(readings, key, observations, source_map)
    drawn, allowance, timing, entries = draws(observations)
    drawn_rows = score(read_all(drawn, allowance, timing), key, observations, source_map)
    kinds = sorted({row["kind"] for row in rows}, key=list(EXPECTED).index)
    summary = lambda table: {kind: {"verdicts_correct": sum(r["verdict_correct"] for r in table if r["kind"] == kind),
                                    "tag_split": sum(r["tag_split"] for r in table if r["kind"] == kind), "tag": tag_tally(table, kind),
                                    "common": tally(table, kind, "common"), "contact": tally(table, kind, "contact")} for kind in kinds}
    require(all(row["verdict_correct"] for row in rows), "a verdict differs from the setting")
    require(spread(rows, "hand_factor_points") < 1e-11, "a point value of a hand factor differs from one")
    return rounded({
        "schema": "oph.row27.common-retiming.result.v1",
        "inputs_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in (OBSERVATIONS, KEY, MAP)},
        "allowance": observations["allowance"],
        "comparisons": rows,
        "readings": readings,
        "summary": summary(rows),
        "hand_factor_of_the_registered_preparations": {
            "point_values_within": "1e-11", "allowance_interval_within": spread(rows, "hand_factors"),
            "draw_interval_within": spread(drawn_rows, "hand_factors")},
        "draws": {"label": "seeded draws from the computed outcome law", "seed": SEED, "copies_per_query": COPIES,
                  "probabilities_drawn": entries, "allowance": allowance, "timing_allowance_landmarks": timing,
                  "verdicts_correct": sum(r["verdict_correct"] for r in drawn_rows), "of": len(drawn_rows),
                  "verdicts": {r["token"]: r["verdict"] for r in drawn_rows}, "summary": summary(drawn_rows)},
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    if not (options.write or options.verify):
        observations = json.loads(OBSERVATIONS.read_bytes())
        for token, reading in read_all(observations).items():
            held = reading["held"]
            print(token, reading["verdict"], "withheld tag split" if reading["tag_split"] else "withheld tag at one landmark",
                  f"common {held['common']['holds']}/{held['common']['of']}", f"contact {held['contact']['holds']}/{held['contact']['of']}")
        return
    receipt = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if options.write:
        OUT.write_text(receipt, encoding="utf-8", newline="\n")
    elif OUT.read_text(encoding="utf-8") != receipt:
        raise SystemExit("result.json differs from the reading of the observations")
    print("Read 13 comparisons from the observer records and scored them against the setting key.")


if __name__ == "__main__":
    main()

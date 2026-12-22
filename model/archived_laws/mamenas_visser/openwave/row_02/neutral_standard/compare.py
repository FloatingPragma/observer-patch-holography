"""Compare two archived instruments under an explicit transfer of clock units."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_inertia.unpolarized import infer


HERE = Path(__file__).resolve().parent
OPENWAVE = HERE.parents[1]
COUNTS = OPENWAVE / "observer_metrology/electron_inertia/unpolarized_counts.json.gz"
MOTION_CLOCKS = COUNTS.with_name("counts.json.gz")
FAMILY = OPENWAVE.parents[2] / "experiments/mamenas_visser_family_measurements"
REFERENCE = FAMILY / "electron_prediction/standard/results.json"
REST_CLOCKS = FAMILY / "rest_mass/results.json"
CHARTS = ("L12", "L13", "independent_charts")


def compare(gap, neutral, z_mass_mev, seconds_ratio=1.0):
    """seconds_ratio is neutral-reference chart seconds per charged chart second."""
    z, low, high = neutral
    if not low <= z <= high or seconds_ratio <= 0 or z_mass_mev <= 0:
        raise ValueError("Inconsistent frequency interval or invalid scale")
    if low <= 0:
        return None
    g = gap["rest_gap"]
    g_low, g_high = gap["gap_interval"]
    ratio = seconds_ratio * g / z
    limits = [seconds_ratio * g_low / high, seconds_ratio * g_high / low]
    return {
        "gap_ratio": ratio,
        "gap_ratio_interval": limits,
        "mass_MeV_c2": z_mass_mev * ratio,
        "mass_interval_MeV_c2": [z_mass_mev * bound for bound in limits],
    }


def clock_comparison(reference):
    motion = json.loads(gzip.decompress(MOTION_CLOCKS.read_bytes()))["labs"]
    neutral_words = json.loads(REST_CLOCKS.read_bytes())["clock_bits"]
    digest = hashlib.sha256(json.dumps(neutral_words).encode()).hexdigest()
    if digest != reference["clock_tape_sha256"]:
        raise ValueError("Wrong neutral reference tapes")
    stations = reference["bridge"]["mesh64"]["common"]["labs"]
    readings = {}
    for lab, neutral, station in zip(("A", "B"), neutral_words, stations, strict=True):
        charged = motion[lab]["clock_word"]
        if charged != neutral[:len(charged)]:
            raise ValueError("The charged and neutral archives have different starting histories")
        stops = {}
        for accepted, opportunities in station["opportunities"].items():
            if sum(neutral[:opportunities]) != int(accepted) or not neutral[opportunities - 1]:
                raise ValueError("Wrong neutral stop")
            periods, tail = divmod(opportunities, len(charged))
            stops[accepted] = {
                "offered": opportunities,
                "charged_accepted": periods * sum(charged) + sum(charged[:tail]),
                "neutral_accepted": int(accepted),
            }
        readings[lab] = {"shared_offers": len(charged), "shared_accepts": sum(charged), "stops": stops}
    return readings


def run():
    raw = gzip.decompress(COUNTS.read_bytes())
    banks = json.loads(raw)
    reference_bytes = REFERENCE.read_bytes()
    reference = json.loads(reference_bytes)
    z_mass = 1000 * reference["Z_GeV"]
    arms = {key: value["Z_frequency"] for key, value in reference["bridge"]["mesh64"].items()}
    clocks = clock_comparison(reference)
    if set(arms) != {"common", "literal", "double_rate", "double_break", "unbroken"}:
        raise ValueError("Neutral reference controls changed")
    results = {}
    for chart in CHARTS:
        results[chart] = {}
        for lab in ("A", "B"):
            # The terminal tag was identified independently by the daughter
            # counts. These banks contain only the four sign pairs and refusals.
            gap = infer(banks[lab][f"{chart}/64/terminal"], 64)
            stop = clocks[lab]["stops"]["96"]
            rate = stop["charged_accepted"] / stop["neutral_accepted"]
            results[chart][lab] = {
                "charged_gap": float(gap["rest_gap"]),
                "charged_gap_interval": gap["gap_interval"],
                "neutral_settings": {key: compare(gap, freq, z_mass) for key, freq in arms.items()},
                "common_setting_per_matched_offer_at_96": compare(gap, arms["common"], z_mass, rate),
            }
    return {
        "schema": "mv.ow02.charged-neutral-reference.v1",
        "seconds_ratio_assumed": 1,
        "charged_mesh": 64,
        "clock_records": clocks,
        "physical_Z_MeV_c2": z_mass,
        "physical_Z_one_sigma_MeV_c2": 1000 * reference["Z_one_sigma_GeV"],
        "simultaneous_counting_coverage_at_least": 0.98,
        "neutral_frequencies_on_reference_chart": arms,
        "source_sha256": {"uncompressed_charged_counts": hashlib.sha256(raw).hexdigest(),
                          "neutral_receipt": hashlib.sha256(reference_bytes).hexdigest()},
        "charts": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the local comparison receipt")
    args = parser.parse_args()
    result = run()
    receipt = HERE / "results.json"
    # Keep archived readouts stable across platforms at sub-counting precision.
    encoded = json.dumps(result, indent=2, allow_nan=False)
    if args.write:
        receipt.write_text(encoded + "\n", encoding="utf-8")
    else:
        from model.experiments.replay_comparison import check_replay
        check_replay(result, json.loads(receipt.read_bytes()))
    for chart, labs in result["charts"].items():
        print(chart, [round(float(lab["neutral_settings"]["common"]["mass_MeV_c2"]), 6)
                      for lab in labs.values()])

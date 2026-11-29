"""Apply the single benchmark scale only after computing the two model gaps."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_inertia.rebooking import __main__ as booking


HERE = Path(__file__).resolve().parent
METERS = HERE.parents[1] / "observer_metrology"
ROLES = METERS / "electron_roles/results.json"
TRAVEL = METERS / "electron_inertia/unpolarized.json"
STOCKS = booking.family.HERE / "results.json"
ANCHOR = 0.511
CASES = (("independent_charts", "independent_charts"), ("L12", "L12"), ("L13", "L13"),
         ("independent_charts", "L12"))


def scoped_inputs():
    roles = json.loads(ROLES.read_bytes())
    orders = [p["compatible_orders"] for p in roles["panels"] if p["arm"] == "matched_return"]
    if not orders or len(orders[0]) != 1 or any(item != orders[0] for item in orders):
        raise ValueError("No unique charged-family order")
    low, middle, _ = orders[0][0]

    stocks = json.loads(STOCKS.read_bytes())
    slots = {chart: data["selector_stock"]["minus_aa_bb_ab"][2] for chart, data in stocks["runs"].items()}
    service = stocks["stock_bookings"]["64"]["minus_aa_bb_ab"][2]
    receipt = json.loads(TRAVEL.read_bytes())
    measured = {lab: {key: {k: record[k] for k in ("rest_gap", "gap_interval")}
                      for key, record in entries.items()} for lab, entries in receipt["motion"].items()}
    return [low, middle], slots, service, measured


def forward(anchor, tags, selectors, service, travel):
    if anchor <= 0:
        raise ValueError("The physical scale must be positive")
    angle = booking.booked_angle(service)
    predictions = []
    for source, comparator in CASES:
        def model_gap(chart, tag):
            return float(64 * booking.gap(booking.weight(booking.booked_angle(selectors[chart]), tag), angle))

        terminal = model_gap(source, tags[0])
        middle = model_gap(comparator, tags[1])
        predicted = anchor * middle / terminal
        labs = {}
        for lab, entries in travel.items():
            lower = entries[source + "/64/terminal"]
            upper = entries[comparator + "/64/middle"]
            lo = anchor * upper["gap_interval"][0] / lower["gap_interval"][1]
            hi = anchor * upper["gap_interval"][1] / lower["gap_interval"][0]
            labs[lab] = {
                "estimated_MeV": anchor * upper["rest_gap"] / lower["rest_gap"], "interval": [lo, hi],
                "covers_fixed_booking_forecast": lo <= predicted <= hi,
            }
        predictions.append({"terminal_chart": source, "middle_chart": comparator,
                            "dimensionless_gaps": [terminal, middle], "middle_to_terminal": middle / terminal,
                            "predicted_MeV": predicted, "held_travel": labs})
    return predictions


def external_comparison(predictions):
    # External physical input read only at the comparison stage.
    muon, sigma = 105.6583755, 0.0000023
    for p in predictions:
        p["forecast_minus_physical_keV"] = 1000 * (p["predicted_MeV"] - muon)
        p["fixed_forecast_in_physical_1sigma"] = abs(p["predicted_MeV"] - muon) <= sigma
        for reading in p["held_travel"].values():
            lo, hi = reading["interval"]
            reading["covers_physical_1sigma_band"] = lo <= muon - sigma and muon + sigma <= hi
    return [muon, sigma]


def run():
    inputs = scoped_inputs()
    predictions = forward(ANCHOR, *inputs)
    doubled = forward(2 * ANCHOR, *inputs)
    for p, q in zip(predictions, doubled, strict=True):
        if q["middle_to_terminal"] != p["middle_to_terminal"] or q["predicted_MeV"] != 2*p["predicted_MeV"]:
            raise ValueError("Calibration changed a dimensionless prediction")
    muon = external_comparison(predictions)
    return {"schema": "mv.ow02.forward-anchor.v1", "anchor_MeV": ANCHOR,
            "tag_names_terminal_middle": inputs[0], "predictions": predictions,
            "external_muon_MeV_one_sigma": muon, "input_sha256": {label:
                sha256(p.read_bytes()).hexdigest() for label, p in
                (("protocol", HERE/"PROTOCOL.md"), ("daughter_order", ROLES), ("bookings", STOCKS), ("travel", TRAVEL))}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    options = parser.parse_args()
    result = run()
    path = HERE / "results.json"
    if options.check:
        if result != json.loads(path.read_text()):
            raise SystemExit("Forward-anchor results differ from replay")
    else:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("All four single-anchor predictions and both held travel banks replayed.")


if __name__ == "__main__":
    main()

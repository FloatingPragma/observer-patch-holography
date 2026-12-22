"""Read the historical OW-04 banks without importing the producer or any reviewer code."""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path


HERE = Path(__file__).resolve().parent
RAW = Path("model/candidate_laws/mamenas_visser/openwave/row_04/independent_release/records.json")
STOPS = (0, 1, 11, 37, 150)
ARMS = ("native", "quarter_exchange", "sector_erasure")
SHOTS, BELL, SECTOR = 2**16, 2**36, 2**32
THRESHOLD = 5 / 6
RADIUS = math.sqrt(math.log(2 * 2 * 60 * len(STOPS) * len(ARMS) * 13 / .005) / (2 * SHOTS))


def require(test, message):
    if not test:
        raise ValueError(message)


def decode(counts):
    require(len(counts) == 12 and all(type(n) is int and 0 <= n <= SHOTS for n in counts),
            "invalid terminal census")
    high = [p for p, n in enumerate(counts) if n / SHOTS - RADIUS > THRESHOLD]
    low = sum(n / SHOTS + RADIUS < THRESHOLD for n in counts)
    return high[0] if len(high) == 1 and low == 11 else None


def joint_hits(setting):
    bins = setting["draws"]
    require(len(bins) == 3 and all(len(row) == 3 for row in bins), "missing Bell outcomes")
    require(all(type(n) is int and n >= 0 for row in bins for n in row)
            and sum(map(sum, bins)) == BELL, "incomplete Bell bank")
    return bins[0][0]


def check_lab(lab, edges):
    calibration = lab["calibration"]
    settings = calibration["settings"]
    menu = {(tuple(s["edge"]), s["active"]) for s in settings}
    require(len(settings) == 120 and menu == {(e, b) for e in edges for b in (False, True)},
            "incomplete communication menu")
    require(all(joint_hits(s) == BELL for s in settings), "native Bell target lost")
    # For dimension d=3, tr(S)/d²=1/d. Orthogonal readouts include all leakage.
    d = 3
    fidelity = {"quarter_exchange": Fraction(3, 4) + Fraction(1, 4*d*d),
                "coherent_half_exchange": Fraction(d*d + 1, 2*d*d),
                "sector_erasure": Fraction(1, d**4)}
    for arm, f in fidelity.items():
        empirical = joint_hits(calibration["controls"][arm]) / BELL
        require(abs(empirical - f) < .0001, f"{arm} Bell control misses its computed probability")
    # Exact one-sided zero-failure limits. They quantify a hypothetical sampled instrument.
    infidelity = -math.expm1(math.log(.004 / 240) / BELL)
    outside = -math.expm1(math.log(.001 / 120) / SECTOR)
    delta = d*d * math.sqrt(infidelity)
    flights = lab["flights"]
    require(len(flights) == 60 and {tuple(f["unsealed_source_edge"]) for f in flights} == edges,
            "missing release orientation")
    totals = {n: dict.fromkeys(ARMS, 0) for n in STOPS}
    bounds = []
    for flight in flights:
        sector = flight["source_sector"]
        require(sector["all_first_sector"] == SECTOR and sector["any_other"] == 0,
                "source sector condition failed")
        panels = flight["panels"]
        require([p["visits"] for p in panels] == list(STOPS), "missing appointment")
        launch = panels[0]["readers"]["native"]["swap_plus"]
        home = decode(launch)
        require(home is not None and home == flight["unsealed_source_edge"][0], "launch address unresolved")
        for panel in panels:
            n = panel["visits"]
            for arm in ARMS:
                counts = panel["readers"][arm]["swap_plus"]
                totals[n][arm] += int(decode(counts) == home)
        end = panels[-1]["readers"]["native"]["swap_plus"]
        drift = 2 * STOPS[-1] * delta + 4 * math.sqrt(outside)
        bounds.append((launch[home] / SHOTS - RADIUS - drift,
                       max(n for i, n in enumerate(launch) if i != home) / SHOTS + RADIUS + drift,
                       end[home] / SHOTS - RADIUS,
                       max(n for i, n in enumerate(end) if i != home) / SHOTS + RADIUS))
    require(all(row["native"] == 60 for row in totals.values()), "held address mismatch")
    require(all(totals[150][arm] == 0 for arm in ARMS[1:]), "changed law retained the address")
    limits = [min(b[0] for b in bounds), max(b[1] for b in bounds),
              min(b[2] for b in bounds), max(b[3] for b in bounds)]
    require(limits[1] < THRESHOLD < limits[0] and limits[3] < THRESHOLD < limits[2],
            "calibration or terminal bounds do not separate all ports")
    return {"agreements": totals, "forecast_and_terminal_bounds": limits}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    default = next((parent / RAW for parent in HERE.parents if (parent / RAW).is_file()), None)
    parser.add_argument("--receipt", type=Path, default=default)
    args = parser.parse_args()
    if args.receipt is None:
        parser.error("supply --receipt or run inside the prepared source checkout")
    r = json.loads(args.receipt.read_text())
    require(r["schema"] == "mv.openwave.04.entangled_channel_calibration.v1", "wrong instrument")
    require((r["swaps_per_port_and_clicks_per_meter"], r["bell_shots_per_setting"],
             r["source_shots_per_lot"]) == (SHOTS, BELL, SECTOR), "wrong denominators")
    edges = {tuple(e) for e in r["orientations"]}
    require(len(edges) == 60 and all((b, a) in edges for a, b in edges)
            and all(sum(a == p for a, b in edges) == 5 for p in range(12)), "wrong port menu")
    require([lab["seed"] for lab in r["labs"]] == [640411, 640412], "wrong simulated banks")
    print(json.dumps([check_lab(lab, edges) for lab in r["labs"]], indent=2))


if __name__ == "__main__":
    main()

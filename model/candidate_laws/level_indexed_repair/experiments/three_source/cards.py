"""Render the measured outlet books and the blind source-clock forecast."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "local_service"))
from screening.read import read as gate_readings


def frame(label, substrate, observer, clock, reading, *values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def cards(read, books, diag, held):
    a, b = read["arms"]
    pair = a["display"]["outlets"]
    assert pair == b["display"]["outlets"] == [34, 35]
    marked = books[0]
    pulses = marked["serial"][0]["steps"]
    control = diag["sourceCredits"]
    h = held[0]["witness"]
    totals = sum(sum(r["correct"]) for r in held)
    frozen = sum(sum(r["preProbeCorrect"]) for r in held)
    frames = [
        frame(
            "Calibrate three independent releases",
            "On a fully settled Level 0 sphere, prepare the medium with counted grants at 0 and 1. Release a single unit at 0, 1 or 8.",
            "Sources 0, 1 and 8 and the six collecting-door operators",
            "Each station counts its own receipts. Every exposure ends at clearance.",
            "The same six outlet totals are recovered by adding the single-source counts in every one of the eight source settings.",
            ("Prepared profiles per opening", a["profiles"]),
            ("Openings", 2),
            (
                "All sources open · counts at 32–37 on first opening",
                a["meanCountNumerators"][7],
            ),
        ),
        frame(
            "Let 34 and 35 compare their counts",
            "Test each pair of sources, then release all three. Count every pair consisting of one terminal debit at 34 and one at 35.",
            "Stations 34 and 35",
            "Number-resolving terminal books between opening and clearance",
            "A common free propagation model with unchanged pair preparations predicts that the three-source count equals the sum of the two-source counts.",
            ("Two-source counts", a["display"]["controls"]),
            ("Forecast", a["display"]["forecast"]),
            ("Observed", a["display"]["measured"]),
        ),
        frame(
            "Repeat the same comparison on another opening",
            "Settle the independent seed-1901 sphere and run every source setting on its 972 enrolled profiles.",
            "Stations 34 and 35 and the four remaining outlets",
            "The scoring counts debits across each complete exposure.",
            "The same pair again falls below its forecast. The redistribution across all 21 possible outlet pairs preserves the six individual means.",
            ("Two-source forecast", b["display"]["forecast"]),
            ("Three-source reading", b["display"]["measured"]),
            (
                "Total variation · first and second openings",
                f"{a['distance']}, {b['distance']}",
            ),
        ),
        frame(
            "Why a sequence of single releases forecasts the outcome",
            "On the first display preparation each source alone pays outlet 34. Allow the medium to change after each successive release.",
            "32, 34 and 35",
            " · ".join(
                f"{r['exit']['site']} credits {r['exit']['credit']}" for r in pulses
            ),
            "The joint release and each separately cleared ordering pay the same three outlets. Calibrating the profile after each single release predicts the joint occupations in both censuses.",
            (
                "Outlets in the recorded serial order",
                [r["exit"]["site"] for r in pulses],
            ),
            ("Collector ordinals", [r["exit"]["ordinal"] for r in pulses]),
        ),
        frame(
            "Read the medium using only observer 0’s clock",
            "Release one probe at 0, wait for clearance and repeat. Keep the increase in 0’s own receipt count between marked grants.",
            "Observer 0",
            "Relative receipt counts, with the initial reading withheld",
            "Two enrolled preparations have the same first fifteen readings. The sixteenth distinguishes them, completing a dictionary for all 1,944 preparations.",
            ("Distinct 15-probe records", control["previousDistinct"]),
            ("Distinct 16-probe records", control["distinct"]),
            ("Sixteenth readings in the surviving pair", control["firstDifference"]),
        ),
        frame(
            "Forecast a new four-unit release",
            "Give the predictor only the 16 clock increases. Use the single-release calibration to account for the probe payments, then predict two new four-unit settings.",
            "Observer 0 and collecting stations 32–37",
            f"0 ends its probe train at credit {h['afterProbeCredit']} in the displayed trial",
            "Both six-outlet forecasts were frozen before either four-unit result was read. A control consults the profile from before the probes disturbed it.",
            ("Counts for grants (2, 1, 1) at (0, 1, 8)", h["outcomes"][0]["counts"]),
            ("Counts for grants (1, 2, 1)", h["outcomes"][1]["counts"]),
            ("Correct full outlet records", f"{totals} / {totals}"),
            ("Correct with the pre-probe profile", f"{frozen} / {totals}"),
        ),
    ]
    first, second = gate_readings()
    w = first["witnesses"]["2"]
    assert w["joint"][0]["forecast"] == second["witnesses"]["2"]["joint"][0]["forecast"]
    frames.append(
        frame(
            "Open the second gate without another grant",
            "On the same whole sphere, release 193 units from station 2 while receivers 0 and 1 store their arrivals. Then let 1 pay again.",
            "Observers 0 and 1",
            f"Their joint readings close on credits {w['firstCutCredits'][0]} and {w['firstCutCredits'][1]}",
            "Two calibration releases forecast both counts. Work retained at 1 can reach 0 when 1 reopens. The measured cross-response predicts the increase at 0's own clock.",
            (
                "At 0 · forecast and observed",
                f"{w['joint'][0]['forecast'][0]}–{w['joint'][0]['forecast'][1]} / {w['joint'][0]['count']}",
            ),
            (
                "At 1 · forecast and observed",
                f"{w['joint'][1]['forecast'][0]}–{w['joint'][1]['forecast'][1]} / {w['joint'][1]['count']}",
            ),
            ("Extra at 0 · forecast", "–".join(map(str, w["laterAt0"]["forecast"]))),
            ("Extra at 0 · observed", w["laterAt0"]["count"]),
        )
    )
    return dict(
        id="three-source",
        title="Can one observer forecast four released units?",
        rows=["OW-04", "OW-07", "OW-20", "OW-30"],
        preparation="Two whole Level 0 openings, each with 972 equally enrolled preparations. Three independently funded homes and six number-resolving collecting doors. In the last exposure observers 0 and 1 hold their arrivals.",
        scope="Tests how preparing and probing the medium changes particle coincidences. A common two-particle response requires consistent pair inputs and detectors. Exchange sign, mass and dispersion remain unmeasured.",
        frames=frames,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()

    def read(path):
        return json.loads((HERE / path).read_text())

    doc = cards(
        read("readings.json"),
        read("books.json"),
        read("probe-readings.json"),
        [read(f"held-{seed}.json") for seed in (1879, 1901)],
    )
    path = HERE / "replay.json"
    out = json.dumps(doc, indent=2, ensure_ascii=False) + "\n"
    if args.record:
        path.write_text(out)
    else:
        assert path.read_text() == out
    print(f"Verified {len(doc['frames'])} frames")

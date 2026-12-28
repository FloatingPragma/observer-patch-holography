"""Build the junction supplement to the Collider's parked-charge replay."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def card(label, observer, clock, substrate, reading, values):
    return dict(
        label=label,
        observer=observer,
        clock=clock,
        substrate=substrate,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def build():
    primary = json.loads((HERE / "readings.json").read_bytes())
    returning = json.loads((HERE / "return_probe/readings.json").read_bytes())
    held = json.loads((HERE / "return_probe/held/readings.json").read_bytes())
    one, pair, outside = [
        primary["examples"][k] for k in ("single", "double", "outside")
    ]
    stats = primary["counts"]["held/standard"]
    later = returning["examples"]["4"]
    six = held["counts"]["all"][6]
    cycle = json.loads(
        (HERE / "return_probe/held/full_cycle/readings.json").read_bytes()
    )
    witness = json.loads(
        (HERE / "return_probe/held/full_cycle/witnesses.json").read_bytes()
    )
    latest = witness["witnesses"]["both/chronological/latest"]
    reader = next(
        row
        for row in latest["readers"]
        if row["firstDistinct"] == latest["firstDifference"]
    )
    credit = reader["localCreditWindows"][0]
    return dict(
        id="parked-charge",
        rows=["OW-01"],
        frames=[
            card(
                "Follow the odd response through Ada [OW-01]",
                f"Ada (0), complete Level 0, opening {one['seed']}",
                f"Ada receives from {one['payers'][0]} at credit {one['lastCredit']}",
                "One grant moves freely from a neighbour into the junction. No further funding enters the flight.",
                "All six calibrated parities move with the payable unit across the next contact. The original holder, Ada and the exit receiver can each pay one task on separate copies at their respective cuts.",
                [
                    ("First payer", one["donors"][0]),
                    ("Next payee", one["payees"][0]),
                    ("Held singles exiting by another spoke", stats["differentExit"]),
                ],
            ),
            card(
                "Reunite two odd inputs [OW-01]",
                "Ada (0), same opening",
                f"Ada credits {pair['firstCredit']} and {pair['lastCredit']}",
                "Two distinct neighbours send one unit apiece. Ada can now pay two different neighbours without further funding.",
                "The combined binary reading is even. If two equal outgoing responses came from one odd input, the initial odd reading would have to remain elsewhere.",
                [
                    ("Paying neighbours", str(pair["payers"])),
                    ("Grant-free tasks", pair["arrivalTasks"]),
                    ("Outgoing payees", str(pair["payees"])),
                ],
            ),
            card(
                "Return to a source outside the junction [OW-01]",
                f"Observer {later['hub']}, complete Level 0, opening {later['seed']}",
                "Four separately admitted and cleared local test grants after the scientific flight",
                "A direct grant and an exterior grant give the same first payment at the centre. Their remote ready doors differ.",
                "The first three challenges also give identical local words. The fourth distinguishes the alternatives when the next admission closes its reading.",
                [
                    ("Direct donor", later["leaf"]),
                    ("Exterior donor", later["exterior"]),
                    ("Direct entries", len(later["directWord"])),
                    ("Exterior entries", len(later["exteriorWord"])),
                ],
            ),
            card(
                "Withhold the source address [OW-01]",
                "Observer 0 or 1, complete Level 0, 64 new openings",
                "Local admissions close each of six successive challenges",
                "The solitary grant can originate at any of 38 stations. The forecast uses the cold paid directions at all working stations.",
                "Both hubs independently reproduce the forecast words on their own copies. Several sources still give the same answers. Counts here condition on one scientific grant.",
                [
                    ("Scientific settings", held["releases"]),
                    ("Unique source parity", six["uniquePanel"]),
                    ("Unique donor", six["uniqueOrigin"]),
                    ("Settings matching a blank", six["matchesBlank"]),
                ],
            ),
            card(
                "Read the order on two matched copies [OW-01]",
                "Observers 0 and 1 on separate copies, complete Level 0",
                f"Observer {reader['hub']} credits {credit[0]} to {credit[1]} on challenge {latest['firstDifference']}",
                "Each centre probes a different repeat of the same hidden launch. Two origins produce matching responses at both centres through 23 grants.",
                "On the 24th challenge, observer 1 counts three arrivals for either origin. The orders of the three doors are reversed. Across the tested openings every pair of origins, including the blank, is distinguishable by this point.",
                [
                    ("Latest pair of origins", str(latest["origins"])),
                    (
                        "Fully separated 39-option menus",
                        cycle["counts"]["both"]["chronological"]["menusFullyResolved"],
                    ),
                    (
                        "Native full-cycle control trajectories",
                        witness["nativeTrajectories"],
                    ),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    s = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    p = HERE / "replay.json"
    if args.record:
        p.write_text(s)
    assert p.read_text() == s

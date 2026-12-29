"""Rebuild the saved-work replay from paid receiver assays."""
import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def value(label, entry):
    return {"label": label, "value": str(entry)}


def build():
    means, samples = run_path(str(HERE / "read.py"))["audit"]()
    continuing = HERE / "continuing"
    _, bank = run_path(str(continuing / "read.py"))["audit"]()
    gains = []
    for stage, targets in enumerate(((0,), (0, 1), (0, 1, 5)), 6):
        gains.append(", ".join(str(bank[stage + 1][t] - bank[stage][t]) for t in targets))
    probes = json.loads(gzip.decompress((continuing / "probes.json.gz").read_bytes()))
    mixed = []
    for shot in probes[:-1]:
        responses = shot["trials"]
        # Each list consists of its paid tasks and one final refusal.
        mixed.append(len(responses["34"][1]) - len(responses["3"][1])
                     - len(responses["4"][1]) + len(shot["dark"]))
    assert len(mixed) == 18 and sum(mixed) == 0
    patterns, _ = run_path(str(HERE / "balanced_sources" / "read.py"))["audit"]()
    losses, _, checks = run_path(str(HERE / "balanced_sources" / "two_receivers.py"))["audit"]()
    exterior = run_path(str(HERE / "balanced_sources" / "exterior" / "read.py"))
    terminal, first, flows, _, max_error = exterior["audit"]()
    cross = sum(count for (u, v), count in flows.items() if v is not None and u != v)
    pair = means[(0, 3), 1]
    triple = means[(0, 1, 5), 3]
    return {
        "id": "receiver-work",
        "title": "Can single receivers predict which of three will collect?",
        "rows": ["OW-20", "OW-23", "OW-29"],
        "preparation": "On a six-station ring, a vacant receiver can catch one free release. After clearance it attempts its own next paid task on a copy. Compare its cost with the same receiver’s dark trial.",
        "scope": "The measured unit is the grant saved on one job. Identifying an electric source, a physical range or the speed of a propagating excitation requires independent measurements.",
        "frames": [
            {
                "label": "Price a single catch",
                "substrate": "Compare a dark receiver, a direct deposit, and a launch from another station. Count the grants needed to fund the receiver’s job after each free flight.",
                "observer": "For a launch at station 33360896 the single receiver at 32670721 saves one grant on two of its eighteen launches. Each paid task has matching records at its two ends.",
                "clock": "Restore stocks after each launch and retain the doors left by the science payments. Stop when that opening recurs.",
                "reading": "One captured release saves one grant on the actual job. An intact receiver visited by the same source has a different visit fraction when each instrument prepares its own next opening.",
                "values": [value("Grant saving per launch at 32670721", means[(0,), 3][0]),
                           value("Intact first-visit fraction", "5/51"),
                           value("Single-receiver cycle, launches", samples[(0,), 3])],
            },
            {
                "label": "Open competing receivers",
                "substrate": "Measure one open receiver at a time for all six sources. Predict all 15 two-receiver settings and the held three-receiver setting by balancing the measured payments.",
                "observer": "For a launch at 33360896, receiver 32670721 saves nothing when 33358336 and 32676864 also open. Each of the latter two saves one grant in seven launches.",
                "clock": "Each receiver prices the same cleared science shot on its own copy. The payee’s receipt checks the completed job.",
                "reading": "The single-receiver measurements predict every held panel. Applying each solo price independently fails on every panel. Stopping a flight changes the doors carried into the next launch.",
                "values": [value("Held receiver panels predicted", "96 of 96"),
                           value("Source 1, receivers 0 and 3", ", ".join(map(str, pair))),
                           value("Source 3, receivers 0, 1 and 5", ", ".join(map(str, triple)))],
            },
            {
                "label": "Match the opening before comparing instruments",
                "substrate": "On selected identical openings, insert a vacancy on one copy. Compare its paid capture with the first visit on the intact copy.",
                "observer": "The paths match up to the catcher on all 180 comparisons. With each detector running its own continuing cycle, passive visits and active savings differ for all 30 distinct source–receiver pairs.",
                "clock": "Compare ordered bilateral tickets through the first arrival, then full-cycle readings in the separate continuing runs.",
                "reading": "A fixed correction per source or receiver cannot turn passive readings into reciprocal work prices. The directed product around a triangle cancels all such corrections.",
                "values": [value("Reciprocal triangle checks, work", "20 of 20"),
                           value("Reciprocal triangle checks, passive visits", "3 of 20")],
            },
            {
                "label": "Keep one detector bank running",
                "evidence": "continuing/README.md",
                "substrate": "Use 107 grants to calibrate the circulating payments. Without resetting a door or emptying a catcher, hold station 0, then also 1, then also 5. Admit 18, 55 and 7 further grants.",
                "observer": "On copies of each opening and closing cut, the collectors spend until refusal. Their additional paid jobs match all three forecasts. In the last phase station 0 still buys ten jobs, although it catches no new payment.",
                "clock": "Match each grant and each paid task on the continuing payer and payee books. Each station dates its own receipts.",
                "reading": "The intact calibration predicts gains on this same running bank even when work accumulated on an earlier phase is still present.",
                "values": [value("Extra jobs at 0", gains[0]), value("Extra jobs at 0 and 1", gains[1]),
                           value("Extra jobs at 0, 1 and 5", gains[2])],
            },
            {
                "label": "Test the effect of a second source",
                "evidence": "continuing/README.md",
                "substrate": "At each of 18 successive openings, grant at 33360896 alone, at 32674305 alone, at both in each order, or at neither. Use a separate copy for each trial.",
                "observer": "32670721 spends its receipts on real jobs. Compare the combined increment with the sum of the two single-source increments, all relative to the blank on the same opening.",
                "clock": "Retain each launch’s place in the complete 18-launch cycle; count its matched paid tasks through the first refusal.",
                "reading": "The extra joint work can have either sign on an individual opening. Both grant orders give the same purchasable work and the whole-cycle mean is zero.",
                "values": [value("Openings with −1, 0, +1 extra jobs",
                                 ", ".join(str(mixed.count(k)) for k in (-1, 0, 1))),
                           value("Net extra jobs over the cycle", sum(mixed))],
            },
            {
                "label": "Locate a changed catcher",
                "evidence": "balanced_sources/README.md",
                "substrate": "On a bounded Level 202 ring, grant once at site 1 and four times at 3, then compare five at site 2. Repeat with the sources reflected. The same observer counts its payments through one exterior door.",
                "observer": "Both mixtures initially give 15 payments. After a remote catcher begins forwarding, the signs and ratio of the two differences identify which of five remote sites changed.",
                "clock": "The six mixtures occupy successive intervals of the observer's journal. All stocks, doors and previous entries carry forward between batches.",
                "reading": "When both neighbouring catchers change, the two remote comparisons still balance. Including a grant at the observer breaks the tie by 49 actual payments. A physical distance and an electric probe require independent measurements.",
                "values": [value("Differences when site 1 changes", ", ".join(map(str, patterns["1"][:2]))),
                           value("Both neighbours, three differences", ", ".join(map(str, patterns["1+5"])))],
            },
            {
                "label": "Recover every boundary return",
                "evidence": "balanced_sources/TWO_RECEIVERS.md",
                "substrate": "Prepare a fresh Level 202 ring. Allow all six exterior neighbours and one additional station at every other branch to forward. Run six equal-cost source mixtures without emptying the bank.",
                "observer": "Two observers infer every return fraction from their six payment counts apiece. Their instruments can have separate gains and references. The exterior workers then open their own journals to check the inferred fractions.",
                "clock": "Each source mixture defines a window in the continuing local journals. Its real issue and receipt counts complete full turns at every forwarding site.",
                "reading": "Any two of the six observers recover the alternating return fractions. After two calibration readings at another receiver, they also predict its other four. The reconstruction requires balanced transfers on the surveyed ring.",
                "values": [value("Held return fractions", ", ".join(str(1 - v) for v in losses)),
                           value("Held reading checks across ten mountings", checks)],
            },
            {
                "label": "Follow a return through another gate",
                "evidence": "balanced_sources/exterior/README.md",
                "substrate": "Use the ordinary settled patch and the gravity team's six observers. On separate copies, hold the ring and send 512 grants from each exterior neighbour. Let the exterior continue to pay.",
                "observer": "On free release four, observer 13 paid station 24. The payment travelled via 11, 2 and 1, reaching observer 4. With the ring held, 110 of the 512 grants at 24 reached a different ring station.",
                "clock": "13 issued the free payment at receipt %d. 4 received it at its own receipt %d. Dates at different observers are compared through the intervening bilateral tickets." % (first[3], first[4]),
                "reading": "The earlier interior work measurements predict population returns across gates. Given the counts leaving each gate, the forecasts at all 96 receiver readings on a different opening were within one payment.",
                "values": [value("Cross-returns on the original 64 grants", cross),
                           value("At the six stations, then the patch sink", ", ".join(map(str, terminal["1501/0", "open", 24, 512]))),
                           value("Maximum discrepancy over 102 readings", f"{float(max_error):.3f} payment")],
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the source records.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate replay.json.")
    args = parser.parse_args()
    result = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.write:
        path.write_text(result)
    elif path.read_text() != result:
        raise SystemExit("The archived replay differs from the verified result.")

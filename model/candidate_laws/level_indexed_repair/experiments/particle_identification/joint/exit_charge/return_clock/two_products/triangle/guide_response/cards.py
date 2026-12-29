"""Rebuild the two-product guide and source-price controls from the paid books."""
import argparse
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def value(label, entry):
    return {"label": label, "value": str(entry)}


def build():
    run_path(str(HERE / "read.py"))["check"]()
    deflection = run_path(str(HERE.parents[1] / "order_balance/deflection/read.py"))
    deflection["compare"]()
    deflection["bound"]()
    landmarks = run_path(str(HERE.parents[1] / "order_balance/deflection/landmarks/read.py"))
    rings, counts = landmarks["measured"]()
    landmarks["metric"]()
    a = ("202", "3")
    witnesses = [
        value(f"Observer {rings[a][position]}", ", ".join(
            str(counts[a + (position, donor)]) for donor in (0, 1, 5)
        ))
        for position in (3, 4, 2)
    ]
    optical_path = "../../../../../../photon/charged_target/backward_energy"
    optical = run_path(str(HERE / optical_path / "read.py"))
    returned = optical["compare"]()
    ceiling, _, _ = optical["limits"]()
    returned_payees = sorted({str(site) for site, _, _ in returned})
    after_capture = "../../order_balance/after_capture"
    route_reports = run_path(str(HERE / after_capture / "stamps.py"))["verify"]()
    target = (HERE / optical_path).parent
    arrival_memory = run_path(str(target / "arrival_memory/read.py"))
    pulse_dates = run_path(str(target / "pulse_dates/read.py"))
    return {
        "id": "guide-recoil",
        "title": "Can three guide probes establish a two-product recoil?",
        "rows": ["OW-02"],
        "preparation": "Observer 33363969 emits along two of its three doors. After both payments clear, interrogate the branches and independently price the parent’s next three jobs on copies.",
        "scope": "The readings distinguish branch coverage and changes in paid job prices. Testing momentum balance also needs independent measurements of product momentum, parent recoil and impulse absorbed or supplied by the guide.",
        "frames": [
            {
                "label": "Ask three quiet payers",
                "substrate": "After clearance send one funded inquiry to each of the three targets. On control copies keep the parent quiet and let neighbours independently mark those targets.",
                "observer": "The three payees’ receipt credits distinguish all eight subsets of branches. The independent markers give the same three dated probe tickets for every subset.",
                "clock": "Each probe leaves its payer on local receipt credit zero. Each payee counts its own earlier receipts.",
                "reading": "The three probes identify which targets got paid. A source-off preparation can duplicate that information without either emitted product.",
                "values": [value("Two branches 0 and 1", "2, 2, 1"), value("1 and 2", "1, 2, 2"),
                           value("2 and 0", "2, 1, 2")],
            },
            {
                "label": "Pulse the omitted outlet after clearance",
                "substrate": "Offer a third grant to the parent. Compare with an independent single launch through the missing outlet and with a quiet parent preset to the same final door.",
                "observer": "The third grant pays the predicted missing neighbour and restores all three job prices. A clean single through that door exchanges the same two price lists in reverse.",
                "clock": "Match the parent’s third issue to the new payee’s receipt after the original two captures.",
                "reading": "Every fixed function of the price list gives opposite changes on the pair and its complementary single. A measured single momentum could reject a balanced pair once other guide impulses and parent recoil missed by these prices are independently bounded.",
                "values": [value("Price savings after branches 0 and 1", "−1, −1, +2"),
                           value("Savings on the missing-door single", "+1, +1, −2"),
                           value("Payee of the late third grant", "33358336")],
            },
            {
                "label": "Steer the arriving product before or after the current grant",
                "evidence": "../../order_balance/deflection/README.md",
                "substrate": "At each direct catcher put one resident on the incoming route. Move one additional paid turn from before emission to after capture. Retain any earlier paired deposits.",
                "observer": "33360903 and 32674310 each identify the first outside payee after their own emitter’s receipt. Paying early sends the current surplus to the next door. Paying late sends it to the initial door.",
                "clock": "Both outside monitors finish with one receipt on the early and late trials. The catcher’s local issue order identifies which monitor received the current surplus.",
                "reading": "The steering response agrees when the distant recoil partner changes. The charged-lepton interpretation requires a momentum ratio of about 4.094 across those two orders. Testing it needs independently calibrated outgoing bearings and mechanical impulse.",
                "values": [value("A’s outside payee, early / late", "33360900 / 33360898"),
                           value("B’s outside payee, early / late", "32674309 / 32674307"),
                           value("Tasks cheaper at the current monitor", "3 of 3")],
            },
            {
                "label": "Ask three other observers to range the steering exits",
                "evidence": "../../order_balance/deflection/landmarks/README.md",
                "substrate": "After the steering trial, separately give 40 grants to catcher 33360903 and each of its two actual outside payees. Keep the six surveyed stations working and hold service beyond them. Repeat on the continuing doors.",
                "observer": "The three witnesses count arrivals. The columns follow the funded station: catcher, initial exit, then pre-turned exit. Each witness singles out a different station as the weakest.",
                "clock": "Each witness counts its own receipts over the second batch. Both partner orders, both steering settings and the source-off control preserve these final counts. Initial prices and ordered books can differ.",
                "reading": "If weaker signals always mean farther from that witness, the three funded stations cannot lie on one line in a stationary Euclidean reconstruction. An independent range calibration and sharp outgoing bearings are still needed to test a recoil impulse.",
                "values": witnesses,
            },
            {
                "label": "A separate optical test returns to its last payer",
                "evidence": optical_path + "/README.md",
                "substrate": "On a separate Level 202 mounting, 1940 funds the optical pulse and the final contact leads to 32676884. Two prepared target settings send it straight back through the incoming door.",
                "observer": "Each last payer confirms its own returning payment. A local substitute gives the same two target words. The target’s measured ternary sign changes in both cases.",
                "clock": "32676884 receives its first science credit and issues on that same credit. This establishes the order. A physical reversal of light and a calibrated return energy are separate measurements.",
                "reading": "If the initial target is a resting electron, forward light is the only input, and no guide supplies the missing energy or momentum, directly backward light can carry at most 255.5 keV. The experiment records a returning payment and leaves its physical energy open.",
                "values": [value("Confirmed returning payees", " / ".join(returned_payees)),
                           value("Return cases across the two circulations", len(returned)),
                           value("Predicted ceiling using the 511 keV anchor", f"{float(ceiling):g} keV")],
            },
            {
                "label": "Identify the reference partner on its first receipt",
                "evidence": after_capture + "/RECEIPT.md",
                "substrate": "After the same first capture of B, admit A early, late, as the two routes meet, or leave A off. Place one ordinary mark on B’s relay and let the junction report its receipt count.",
                "observer": "At its only receipt from the junction, reference catcher 33363974 reads the route mark and the junction’s delivered credit. Observer 41 reads the corresponding report on complete Level 1.",
                "clock": "At junction credit one, an absent mark identifies B’s low reference and a present mark identifies its high reference. At junction credit two both routes arrived before either payment and both funding assignments fit.",
                "reading": "A later grant can change the reference even after the candidate is captured. The catcher identifies both clean outcomes and flags every ambiguous one. The inferred partner changes with the apparatus; a pre-capture rest energy still needs an independent recoil measurement.",
                "values": [
                    value("Low reference identified", route_reports["one receipt", "low"]),
                    value("High reference identified", route_reports["one receipt", "high"]),
                    value("Ambiguous meetings flagged", route_reports["one receipt", "unresolved"]),
                    value("Comparisons across clock and mark placements", route_reports["comparisons"]),
                ],
            },
            arrival_memory["replay_frame"](),
            pulse_dates["replay_frame"](),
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

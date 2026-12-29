"""Verify the signed-release comparisons and rebuild their Collider replay."""
import argparse
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = HERE.parent


def reader(folder, script="read.py"):
    return run_path(str(LAB / folder / script))


def value(label, reading):
    return {"label": label, "value": str(reading)}


def build():
    signed = reader("sign_preparation")
    suffix, _ = signed["measure_ring"]()
    positive, negative = (suffix[i][2][0][3] for i in (0, 3))
    calibration = reader("continuing_calibration")
    rows, _, _ = calibration["main"]()
    reader("continuing_calibration", "forecast.py")["main"]()

    delay = reader("delay_bracket")
    delay["compare"]()
    delay["timing_controls"]()
    reader("delay_bracket", "roundtrips.py")["compare"]()
    reader("delay_bracket/reciprocal")["check"]()
    timings = reader("delay_bracket/reciprocal/turnaround")["check"]()
    clock_gaps = {gaps for gaps, decoded in timings}
    assert len(clock_gaps) == 1 and set(timings.values()) == {8}
    [gaps] = clock_gaps
    watch_settings = sorted(decoded for gaps, decoded in timings)
    marks = delay["load"](LAB / "delay_bracket/outer-books.json.gz")

    def clock(route):
        books = delay["Books"](marks["roster"])
        arm = marks["rows"][f"0/{route}/1"]
        opening = [books.take(raw) for raw in arm["opening"]][-1]
        arrival, issue, _ = [books.take(cut["entries"]) for cut in arm["cuts"]]
        closing = [books.take(raw) for raw in arm["closing"]][-1]
        return [books.events[ticket][index] for ticket, index in
                ((opening, 3), (arrival, 3), (issue, 2), (closing, 3))]

    returned, diverted = (clock(route) for route in ("return", "divert"))
    field = reader("field_reversal")
    load = field["RETURN"]["load"]
    settings = load(LAB / "field_reversal/books.json.gz")
    field["audit"](settings)
    triggered = reader("field_reversal", "read_trigger.py")
    triggered["audit"](load(LAB / "field_reversal/triggered.json.gz"))
    common = reader("field_reversal/common_receiver")
    common_dir = LAB / "field_reversal/common_receiver"
    carriage = load(common_dir / "carriage.json.gz")
    common["audit"](carriage, False)
    common["audit"](load(common_dir / "books.json.gz"), True)
    reader("field_reversal/common_receiver/packet")["main"]()
    sender, receiver, ring_exit = carriage["ring"][2:5]
    outside = carriage["field"][0]
    pilot_lab = "../cyclic/impulses/pilots"
    pilot_controls = reader(pilot_lab)["verify"]()
    pilot_transfer = reader(pilot_lab, "transfer.py")
    pilot_counts = pilot_transfer["check"]()
    trials = sum(pilot_counts[level, "correct"] for level in (1, 2))
    arms = pilot_transfer["TRIALS"]
    assert arms == ("direct", "return", "dark") and trials % len(arms) == 0
    per_arm = trials // len(arms)
    pump_blanks = sum(pilot_controls["S", "dark", decision]
                      for decision in ("direct", "return", "dark", "silent"))

    def return_count(guide, setting, source):
        arm = settings["cases"][f"{guide}/{setting}/{source}"]
        hit = field["tickets"](arm["steps"][-1]["books"], settings["roster"])
        return hit[settings["ring"][source + 2], settings["ring"][source + 1]]

    def contrasts(positive_guide, negative_guide, setting):
        readings = []
        for i in (0, 3):
            change = (return_count(positive_guide, setting + "+", i)
                      - return_count(negative_guide, setting + "-", i))
            readings.append(f"+{change}" if change > 0 else str(change))
        return ", ".join(readings)

    return {
        "id": "signed-release",
        "title": "Can two opposite launch signs be distinguished at the receiver?",
        "rows": ["OW-01", "OW-02", "OW-03", "OW-12", "OW-20", "OW-26"],
        "preparation": "Fund one of two sources on a six-station ring. Compare the dated payments and the cost of the same test jobs on copies of each release.",
        "scope": "The signs are measured in units of the prepared task meter. The clock bracket and current reversal test premises for an electric response, a recoil measurement and a range measurement.",
        "frames": [
            {
                "label": "Change the launch sign",
                "evidence": "../sign_preparation/README.md",
                "substrate": "Fund the near positive source or the distant negative source with the same guide and initially empty catchers. Repeat on the reflected guide.",
                "observer": f"{positive} records the same two receipts and two payments in both trials. The distant launch leaves −⅔ at its earlier payer.",
                "clock": "The middle observer receives the first payment on credit 1 and the return on credit 2.",
                "reading": "The two launch signs give the same signed reading when they reach the same station.",
                "values": [value(f"At {positive}, near / distant", "+⅓ / +⅓"),
                           value(f"At {negative}, near / distant", "−⅓ / −⅓")],
            },
            {
                "label": "Predict the crossings on a continuing run",
                "evidence": "../continuing_calibration/README.md",
                "substrate": "Keep the ring running. Fit the six entry gains and ready-door offsets on 48 grants. Allow payments back from the catchers.",
                "observer": "Before each launch, use the known source and doors inferred from earlier payments to predict its first catcher. Add the observed inward tickets and door changes to predict the weighted outward count.",
                "clock": "Match each outward or returning issue to the receiving station’s entry before the next grant.",
                "reading": "The first catcher is predictable before the launch. Each later weighted outward total is recovered, while the change in the catchers’ signed job prices agrees on none of the held grants.",
                "values": [value("First catcher, retained / reset doors", "24 of 24 / 8 of 24"),
                           value("Held outward totals, given inward records", f"{len(rows[48:])} of 24")],
            },
            {
                "label": "Put clock marks around the forwarding event",
                "evidence": "../delay_bracket/README.md",
                "substrate": "A neighbouring pilot pays two marks. After the first three science tickets, the middle sends a paid acknowledgment. Compare both routes and the source-off controls.",
                "observer": "The three science tickets and their signed prices match without the pilot. Even with the source off, both acknowledgments arrive.",
                "clock": "At the middle, read opening mark, science receipt, science issue and closing mark. The pilot dates its own mark and acknowledgment separately.",
                "reading": "The science receipt and issue lie inside the first pilot round trip. With a common stationary clock rate, its duration bounds the forwarding wait from above. The physical duration of that round trip remains uncalibrated.",
                "values": [value("Return, four local readings", " → ".join(map(str, returned))),
                           value("Diversion, four local readings", " → ".join(map(str, diverted))),
                           value("Pilot credits, mark → acknowledgment", "1 → 2 and 3 → 4")],
            },
            {
                "label": "Reverse a paid current after launch",
                "evidence": "../field_reversal/README.md",
                "substrate": "Use the launcher’s next payment to enable two choice gates. Reverse the paid contact at the turnaround. Compare a remote drive with the same two measured face readings.",
                "observer": "Each middle observer counts returns with each orientation. With the source marker withheld, neither gate acts. A marker by itself gives no science return.",
                "clock": "The paid relay tickets order the launcher’s issue, the gate’s receipt and the later turnaround payment.",
                "reading": "At fixed guidance the local reversal changes both signs’ returns equally. Correlating the guide with the remote drive can imitate opposite deflections. An independent electric response remains open.",
                "values": [value("Tip reversal, return changes for the two signs", contrasts("out", "out", "seam")),
                           value("Remote reversal, same guide", contrasts("out", "out", "remote")),
                           value("Remote reversal, correlated guides", contrasts("turn2", "turn5", "remote"))],
            },
            {
                "label": "Send both releases through the same receiver",
                "evidence": "../field_reversal/common_receiver/README.md",
                "substrate": f"Match the paid task prices after both launches. Reverse the exterior current, let a pilot clear, then release station {sender} to pay {receiver}.",
                "observer": f"Across the two stations the signed totals stay +⅓ and −⅓ relative to their own openings. On both launches {receiver} receives −⅓ at the shared crossing.",
                "clock": "Match the science issue and receipt after the pilot clears. The receiver’s earlier entries still distinguish the two launches.",
                "reading": "Reversing the current changes the receiver’s next payee identically for both regional signs. Quiet controls with preset doors reproduce each route. The sign of the regional total does not distinguish the response.",
                "values": [value("Next payee, inward current, either sign", ring_exit),
                           value("Next payee, outward current, either sign", outside),
                           value("Signed change at the shared receiver", "−⅓ / −⅓")],
            },
            {
                "label": "Read the branch from a paid packet",
                "evidence": "../field_reversal/common_receiver/packet/README.md",
                "substrate": "Fund both branches in either order. Their first arrival fills a vacancy at 33363969. The second pays for the common crossing to 33360896. Put a distinct mark at the vacancy and on each incoming path.",
                "observer": "33360896 compares its earlier receipt with the newly delivered page recording which two marks first met. This identifies the second branch with every assignment of the three marks.",
                "clock": "The common payment reaches 33360896 on its credit 2, or on credit 3 when the field pilot visits it first.",
                "reading": "The page distinguishes the branch while the receiver gains −⅓ on both orders. Funding a fresh turn repeats the page after the original payment has left.",
                "values": [value("Second branch decoded", "36 of 36"),
                           value("Assignments × field settings × orders", "6 × 3 × 2"),
                           value("Reference removed, incident packets", "identical")],
            },
            {
                "label": "Exchange the pilot and receiver clock roles",
                "evidence": "../delay_bracket/reciprocal/README.md",
                "substrate": "Keep the original three paid science tickets and signed prices. The pilot encloses the middle’s reply, then the middle encloses the pilot’s return. Move three driver receipts from before that return to after it.",
                "observer": "On either signed return, one pilot interval encloses two middle intervals. In the reverse inquiry one middle interval encloses three pilot intervals. The diverted science path leaves just one enclosed middle interval.",
                "clock": "Both initiators read one receipt interval between issue and reply. Each counts the other station’s enclosed intervals from matched tickets.",
                "reading": "At least one station’s receipt periods must vary on the early-receipt trials. Moving the same driver receipts after the reply permits constant periods. An absolute duration still needs a physical standard.",
                "values": [value("Minimum longest/shortest period ratio, returned", "√6"),
                           value("Minimum ratio, diverted", "√3"),
                           value("Wrong-payer gate, reverse answers", "0")],
            },
            {
                "label": "Read both turnaround waits on one watch",
                "evidence": "../delay_bracket/reciprocal/turnaround/README.md",
                "substrate": "After the three priced science payments, each responder asks the same outside station for a mark. Move two donor pulses inside each wait or after the final receipt.",
                "observer": "Watch 33363974 on the positive guide, or 32676871 on the negative guide, decodes all four settings from its own notebook. The two endpoints record identical door sequences across the settings.",
                "clock": "The watch counts complete receipt intervals from each inquiry to its returned mark. Each initiator receives its reply one credit after sending.",
                "reading": "Timing the work inside the reply can bound the time spent in transit. Even with exact watch dates and total trip times, the final issue can move within its receipt interval and change the inferred transit time.",
                "values": [value("Watch intervals, first / reverse",
                                 ", ".join(f"{first}/{second}" for first, second in watch_settings)),
                           value("Initiator gaps, first / reverse", f"{gaps[0]} / {gaps[1]}"),
                           value("Answering trials checked", sum(timings.values()))],
            },
            {
                "label": "[OW-03] Identify a return on the catcher's first exchange",
                "evidence": "../../cyclic/impulses/pilots/README.md",
                "substrate": "Separate preparation on complete Levels 1 and 2. Start the catcher empty. Two funded neighbours send clock marks. Compare a direct flight, one extra round trip and a source-off blank.",
                "observer": "If the catcher pays the middle station first, it records a blank. If the middle pays first, an earlier payment by the catcher identifies a return. With no earlier payment it records a direct flight. Silence leaves the window open.",
                "clock": "On active flights both clocks give zero corrected marks for direct and one for return. Both follow the repair service rhythm. The proper time per mark remains unmeasured.",
                "reading": "The catcher identifies the extra trip from its own payment order. In a separate control with only the pump-fed clock, the pumps can power the entire return while the launch grant is off.",
                "values": [value("Correct direct / return / blank", " / ".join([f"{per_arm:,}"] * len(arms))),
                           value("Correct first exchanges, complete spheres", f"{trials:,} of {trials:,}"),
                           value("Pump-only control, blanks read as returns",
                                 f"{pilot_controls['S', 'dark', 'return']} of {pump_blanks}")],
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the source records.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate replay.json.")
    args = parser.parse_args()
    body = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    archive = HERE / "replay.json"
    if args.write:
        archive.write_text(body)
    elif body != archive.read_text():
        raise SystemExit("The replay differs from the evidence.")

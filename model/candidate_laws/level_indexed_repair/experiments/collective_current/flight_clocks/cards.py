"""Build the replay from held route predictions, local clock comparisons and the reporter."""

import argparse
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from predict import closing_counts, digest  # noqa: E402


def card(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def stamp(pair):
    return f"entry {pair[0]}, credit {pair[1]}"


def port_track_cards():
    folder = HERE.parents[2] / "openwave/recoil_comparison/port_tracks"
    result = runpy.run_path(str(folder / "read.py"))["audit"]()
    assert result == json.loads((folder / "readings.json").read_bytes())
    tracks = result["tracks"]
    cases = ("p-low", "p-high", "n-low", "n-high")
    turns = " / ".join(str(tracks[key]["different"] + tracks[key]["returns"]) for key in cases)
    thresholds = [f"{float(tracks[key]['idealThresholdMeV']):.3f}" for key in cases]
    payer, catcher, witness = result["referencePayer"], result["end"], result["witness"]
    cut = card(
        "[OW-02] [OW-15] Test five flights at one catcher",
        f"On a complete Level 4 sphere, release a unit on four long prepared paths or a two-payment reference. All five finish with {payer} paying {catcher}.",
        f"Observer {catcher} tries to pay {witness} after capture",
        f"{catcher} receives on credit 1. With one follow-up grant, {witness} confirms on its own credit 1.",
        "Zero follow-up grants yield no task on any route. One grant yields a task on all five, or none with the source dark. With one marker at the last payer, each detector records identical compact words across routes. Elastic scattering and particle identification remain open.",
        [
            ("Recorded interior turns on the four long routes", turns),
            ("Thresholds assuming elastic kinematics and the electron anchor (MeV)", " / ".join(thresholds)),
            ("Reference turns", tracks["reference"]["different"] + tracks["reference"]["returns"]),
            ("One grant after direct placement at the catcher", "1 task"),
        ],
    )
    cut["evidence"] = "../../../openwave/recoil_comparison/port_tracks/README.md"
    short = folder / "short_control"
    result = runpy.run_path(str(short / "check.py"))["check"]()
    assert result == json.loads((short / "readings.json").read_bytes())
    route_a, route_b = (result["routes"][key] for key in ("A", "B"))
    assert route_a[-2:] == route_b[-2:] == [payer, catcher]
    comparison = card(
        "[OW-02] [OW-15] Which route should deliver softer photons?",
        "One grant sends route A through three different-door turns. Route B makes one same-door return and one different-door turn. Both finish at the same catcher.",
        f"Catcher {catcher} and witness {witness}",
        f"{catcher} receives on credit 1 on either route. One extra grant pays {witness} on its first credit.",
        "A sensitive soft-photon counter could distinguish the two angle choices with matched incident spectra and elastic scattering on resting targets of the same species. The installed work detector ties even with the marker removed. The soft-photon rate remains unmeasured.",
        [
            ("Recorded path A", " → ".join(map(str, route_a))),
            ("Recorded path B", " → ".join(map(str, route_b))),
            ("Higher predicted soft count · icosahedral bearings", "A"),
            ("Higher predicted soft count · bearings 120° apart", "B"),
        ],
    )
    comparison["evidence"] = "../../../openwave/recoil_comparison/port_tracks/short_control/README.md"
    return [cut, comparison]


def recoil_and_quadrupole_cards():
    root = HERE.parents[2] / "openwave/recoil_comparison"
    recoil_dir = root / "port_tracks/short_control/recoil"
    recoil = json.loads((recoil_dir / "readings.json").read_bytes())
    marked = json.loads((recoil_dir / "marked/readings.json").read_bytes())
    settings = ("ordered", "swapped", "same")
    unmarked = [recoil[name]["paidProbes"]["4159"]["taskAt4141"] for name in "ABC"]
    def task_pair(setting):
        return " / ".join(str(marked[f"{setting}/{arm}"]["selectedTaskAt4687"]) for arm in "BC")

    assert unmarked == [0, 1, 1]
    tagged = card(
        "[OW-02] [OW-15] Read the order carried from a turn",
        "On one complete Level 4 opening, one unit passes through 4159 on B and C. It returns toward its payer on B and exits a different door on C.",
        "4141 records the unmarked work test. On marked routes 4684 reads an original and can pay 4687.",
        "4159 signs the distinct-label pair at credit 1. Each paid task reaches 4687 on its first credit.",
        "The unmarked probe detects passage on both B and C. Swapping the donors’ tags reverses which route pays 4687. With identical tags 4684 signs its own page and neither route pays. The probe and tag controls leave the recoil energy open.",
        [("Unmarked task at 4141 · A / B / C", " / ".join(map(str, unmarked)))]
        + [(f"Tasks at 4687 · B / C · {setting} tags", task_pair(setting)) for setting in settings],
    )
    tagged["evidence"] = "../../../openwave/recoil_comparison/port_tracks/short_control/recoil/marked/README.md"

    radar = json.loads((root / "radar_mass/native/readings.json").read_bytes())
    immediate = radar["matched/standard"]["callerDates"]["0"]
    assert radar["matched/reversed"]["callerDates"]["0"] == immediate
    counts = [sum(v["exposures"] for k, v in radar.items() if k.startswith(group + "/"))
              for group in ("primary", "matched")]
    echoes = card(
        "[OW-02] [OW-15] Ask two questions on one clock",
        "On a complete Level 4 sphere, let one surplus move between answering sites. In the equal-funding control, load both sites independently. Caller 4684 questions them in succession.",
        "4684 dates each issue and reply. After both replies, observer 4680 checks a further payment from 4687.",
        "With prompt replies the four dates on 4684’s receipt clock are " + " → ".join(map(str, immediate)) + ".",
        "The complete compact caller notebooks agree through the second reply on both matched preparations. Only the two independently loaded sites pay the extra task. A changing reply interval alone therefore leaves the moving target’s identity and recoil open.",
        [("Primary / matched exposures", " / ".join(map(str, counts))),
         ("Extra task at 4680 · moving / two loaded sites", "0 / 1"),
         ("Final reply credit with three additional clock arrivals", radar["matched/standard"]["callerDates"]["3"][-1])],
    )
    echoes["evidence"] = "../../../openwave/recoil_comparison/radar_mass/README.md"

    survey = json.loads((root / "quadrupole/readings.json").read_bytes())
    table = survey["heldHitsOutOfTwo"]
    destinations = survey["heldDestination"]
    successes = sum(n == (2 if j == destinations[i] else 0)
                    for i, row in enumerate(table) for j, n in enumerate(row))
    assert successes == 36 and survey["level"] == 3
    angles = card(
        "[OW-16] Turn a six-axis shutter",
        "On a complete Level 3 sphere, release signals from opposite ends of one of six axes. Open one axis at a time and repeat after a registered 72° turn.",
        f"Observer {survey['catcher']} compares the science payment from {survey['sciencePayer']} with the closing payment from {survey['closingPayer']}.",
        "On a hit 2181 receives the signal at credit 1 and closure at credit 2. A miss gives only the closing credit.",
        "The six shutters select the predicted axes. An axial quadrupole and a fourth-order angular response agree on all six directions. A perpendicular electric gradient on an identified bound target would distinguish their energy shifts.",
        [("New native source windows", survey["sourceWindows"]),
         ("Held shutter forecasts correct", f"{successes} of 36"),
         ("Perpendicular shift relative to pole · quadrupole / fourth order",
          f"{survey['perpendicularP2']} / {survey['perpendicularP4']}")],
    )
    angles["evidence"] = "../../../openwave/recoil_comparison/quadrupole/README.md"
    serial = json.loads(gzip.decompress((root / "radar_mass/serial_tracks/books.json.gz").read_bytes()))
    bank = serial["modes"]["standard"]
    follow = runpy.run_path(str(root / "port_tracks/read.py"))["follow"]
    route, _ = follow(bank["books"]["whole"]["flight"], bank["roster"])
    returns = [(b, a) for a, b, c in zip(route, route[1:], route[2:]) if a == c]
    assert returns == [(5, 16), (0, 3), (5, 8), (0, 11)]
    track = card(
        "[OW-02] [OW-15] Follow one release through four reversals",
        "On a complete Level 0 sphere, release one unit at 27 into a prepared guide. At each encounter the target pays the station that just paid it.",
        "Observers 5 and 0 compare both ends of the return tickets. Catcher 14 can fund a final task at 13.",
        "Each target dates its first and second encounters on local credits 1 and 2. The task reaches 13 on its first credit.",
        "One release completes all four reversals. An empty station at 25 stops it before the fourth encounter. One grant there resumes the remaining flight. The directions are measured. Momentum transfer and physical target recoils still need independent readings.",
        [("Paid contacts from launch to catcher", len(route) - 1),
         ("Targets in order", " → ".join(str(b) for b, _ in returns)),
         ("Return payees in order", " → ".join(str(a) for _, a in returns))],
    )
    track["evidence"] = "../../../openwave/recoil_comparison/radar_mass/serial_tracks/README.md"
    return [tagged, echoes, angles, track]


def storage_clock_card():
    folder = HERE.parents[1] / "particle_identification/energy/storage_clock"
    data = runpy.run_path(str(folder / "check.py"))["check"]()
    assert data == json.loads((folder / "readings.json").read_text())
    late, prompt = data["examples"]
    return card(
        "Time the work stored at station 7",
        "Source 18 fills a vacant trap twice. Station 7 pays an acknowledgement and retains one source unit while 3 supplies independent ticks to 0.",
        "Observer 5 hears first from 0 and then from 14 after 7 pays 16",
        "5 reads 0’s clock on its own first and second receipts.",
        "Sending the first report on acknowledgement lets 5 time the stored occupation. Delaying that report until closure gives all fourteen intervals the same exterior books. The work paid at 16 is the same.",
        [
            ("Clock reports · prompt", prompt["reports"]),
            ("Ticks while the unit was stored", prompt["enclosed"]),
            ("Clock reports · delayed", late["reports"]),
            ("Task enabled by the occupied trap", prompt["trapTask"]),
        ],
    )


def storage_period_card():
    folder = HERE.parents[1] / "particle_identification/energy/storage_clock/phase_choice"
    data = runpy.run_path(str(folder / "check.py"))["check"]()
    assert data == json.loads((folder / "readings.json").read_text())
    direct, fast = (data["settings"][k] for k in ("1", "3"))
    return card(
        "Change the period after the work report arrives",
        "Station 7 holds one unit from 18 and later pays 16. After the two reports arrive at 5, the detector samples one or three ordinary pulses per reported tick.",
        "Observers 5 and 12 each issue a sample payment. Their payees confirm the two doors.",
        "0 counts receipts from 3 between its acknowledgment from 7 and its payment back to 7.",
        "Five held intervals follow either period. Both settings use the same source, reports and total detector work. Delaying the first report makes both settings read zero at every interval. A source-sensitive phase measurement remains open.",
        [
            ("Period · one pulse / three pulses per tick", f"{direct['period']} / {fast['period']} ticks"),
            ("Positions at 9–13 ticks · one pulse", ", ".join(map(str, direct["held"]))),
            ("Positions at 9–13 ticks · three pulses", ", ".join(map(str, fast["held"]))),
            ("Detector issues at 5 / at 12", f"{data['observer5Issues']} / {data['observer12Issues']}"),
        ],
    )


def occupied_probe_card():
    folder = HERE.parents[1] / "particle_identification/energy/storage_clock/contact_probe"
    data = runpy.run_path(str(folder / "check.py"))["check"]()
    assert data == json.loads((folder / "readings.json").read_text())
    science = data["examples"]["science"]
    muted = data["examples"]["muted"]["0-first"]
    double = data["examples"]["double"]["0-first"]
    return card(
        "Probe station 7 while it still holds the source unit",
        "18 fills 7 twice. After 7 acknowledges 0, it keeps one scientific unit. Two marked inputs reach 7 in either order after 0 sends its timed return.",
        "7 writes the first pair. Observer 16 receives the same original when 7 next pays.",
        "0 counts 0–13 reference receipts during the hold. Station 7 dates the probe on its own receipt clock.",
        "Reversing the probe order changes 7’s page while the original source unit remains there. Within each order every wait gives the same page and notebook. Muting the source changes the page without changing the work.",
        [
            ("First pair at 7 · direct from 16 first", f"18 and 16, credit {science['16-first']['writerCredit']}"),
            ("First pair at 7 · via 0 first", f"18 and 5, credit {science['0-first']['writerCredit']}"),
            ("Muted source · both orders", f"5 and 16, credit {muted['writerCredit']}"),
            ("Two stored originals · guaranteed to leave on withdrawal", f"at least {double['guaranteedExtracted']}"),
        ],
    )


def detour_card():
    flight = HERE.parents[1] / "particle_identification/energy/flight"
    runpy.run_path(str(flight / "path_phase/check.py"))["run"]()
    measured = json.loads(
        gzip.decompress((flight / "quadratures.json.gz").read_bytes())
    )["report"]
    words = measured["decoded"]["short/locked4"]
    shift = measured["localDwellPhaseChangeRadians"]
    return card(
        "Compare a detour with one extra dwell in the receiver",
        "On a separate bounded Level 202 opening, launch from 3108. The longer flight adds two payments, from 3289 to 3472 and back. Both flights trigger the same phase meter at 2766.",
        "Observer 2603 reads which of two payers arrives first",
        "2603’s credits 1 and 2 encode one bit per exposure. Credit 3 closes the reading.",
        "At the same receiver dwell, the three- and five-payment routes give identical coordinates. The meter resolves a change in its own dwell. A reciprocal phase cancels on the retraced edge. Between fixed endpoints every paid route has the same length parity, leaving a common phase per payment ambiguous by π.",
        [
            (
                "Sine / cosine at dwell 4, both routes",
                f"{words['sine']:,} / {words['cosine']:,}",
            ),
            ("One extra receiver dwell, same short route", f"{shift:.6f} rad"),
            ("Separate exposures", measured["independentExposures"]),
        ],
    )


def arm_clock_cards():
    folder = (
        HERE.parents[1]
        / "particle_identification/energy/flight/path_phase/return_clocks"
    )
    verified = runpy.run_path(str(folder / "read.py"))["run"]()
    raw = (folder / "readings.json").read_text()
    assert json.dumps(verified, indent=2) + "\n" == raw
    result = json.loads(raw)
    assert result["legsToCapture"] == [7, 13] and result["ticketOrdinal"] == 1
    assert result["firstReceiptClock"] == result["workReceiptClock"] == 1
    reports = {tuple(r["offsets"]): r for r in result["workClockReports"]}
    assert reports[1, 0]["bothArms"] == [3, 2] and reports[0, 1]["bothArms"] == [2, 3]
    assert reports[1, 1]["bothArms"] == [3, 3] and reports[0, 0]["bothArms"] == [2, 2]
    return [
        card(
            "Send one flight past two independently set clocks",
            "On a separate prepared Level 202 ring, give each arm clock H2 and H5 a paid offset of zero or one receipt. Enroll all four offset pairs equally. Launch through either arm to B and let B pay back into the ring.",
            "B reads the first pass. W reads the reports delivered after capture at D.",
            "B’s first receipt from H3 is on B’s credit 1. After capture and a fixed grant to D, W receives its task payment on W’s credit 1.",
            "B hears the clock on the first arm. The seven-payment flight visits that clock again. The thirteen-payment flight visits both and brings both reports to D. Both routes finish on ticket 1 through H2’s door to D.",
            [
                (
                    "Best fraction correct for “offsets equal?” at B",
                    result["firstPassBest"],
                ),
                ("Best at W after 7 payments", result["repeatedArmBest"]),
                ("Best at W after 13 payments", result["bothArmsBest"]),
            ],
        ),
        card(
            "Read both settings on one task receipt",
            "Repeat the thirteen-payment flight at each offset pair. Move either clock reporter to an untouched register. Calibrate the same task with a direct fill at D and with a blank.",
            "W reads the two reported clocks on its payment from D",
            "W’s first credit is the work receipt after either flight or a direct fill. On the blank its first receipt is the closing payment.",
            "With both reporters in place, equal reports identify equal offsets in all four preparations. Moving either reporter leaves W right on at most half. This reads the two prepared clocks through an ordinary paid return. The phase of the moving excitation remains open.",
            [
                (
                    "W’s reports, offsets 00 / 01 / 10 / 11",
                    " · ".join(
                        ",".join(map(str, reports[x, y]["bothArms"]))
                        for x, y in ((0, 0), (0, 1), (1, 0), (1, 1))
                    ),
                ),
                ("Best with either reporter moved", result["eitherReporterSilentBest"]),
                (
                    "Work receipts, flight / direct fill / blank",
                    f"{result['taskTicketsPerFlight']} / {result['directDepositTasks']} / {result['blankTasks']}",
                ),
            ],
        ),
    ]


def guide_recoil_card():
    guide = HERE.parents[1] / "particle_identification/energy/guide_balance"
    reactions = guide / "reactions"
    relay = runpy.run_path(str(reactions / "relay.py"))
    checked = relay["run"]()
    assert (
        json.dumps(checked, indent=2) + "\n"
        == (reactions / "relay-readings.json").read_text()
    )
    runpy.run_path(str(reactions / "check.py"))["run"]()
    example = checked["shortGuideDonors2027and1835"]
    joint, serial = example["joint"], example["1835First"]
    assert joint["bareAt1841"] == serial["bareAt1841"] == "0304"
    assert (joint["payload"], serial["payload"]) == (1, 2)
    return card(
        "Read the guide before inferring mass from the arrivals",
        "On a separate prepared Level 202 guide, release donors 2027 and 1835 together, then test 1835 first. Fit fixed passive tags at three inlets. Repeat with silent tags and with the tag assignments rotated.",
        "Observer 1896 reads the tagged guide. Receiver 1841 counts both arrivals.",
        f"On credit {joint['credit']}, 1896 hears tag {joint['payload']} from {joint['payer']} for joint release or tag {serial['payload']} for serial release. Both events precede 1841’s second receipt.",
        "1841’s two contacts agree. With distinct calibrated door velocities and additive local guide reactions, momentum balance gives equal mass coefficients. Masses 1, 2 and 4 also fit if impulses are freely assigned across two contacts. The relay measures the bits those assignments would use. An independent recoil measurement remains open.",
        [
            (
                "Joint contrasts flagged on the fixed tagged guide",
                checked["affirmativeReads"]["gates"],
            ),
            (
                "Contrasts flagged with silent inlet tags",
                checked["affirmativeReads"]["blank"],
            ),
            (
                "Incorrect scores after rotating tags and keeping the old decoder",
                checked["wrongWithUnchangedDecoderAfterRotation"],
            ),
        ],
    )


def in_flight_probe_card():
    folder = (
        HERE.parents[1]
        / "particle_identification/energy/guide_balance/reactions/in_flight"
    )
    result = runpy.run_path(str(folder / "check.py"))["run"]()
    assert (
        json.dumps(result, indent=2, sort_keys=True) + "\n"
        == (folder / "readings.json").read_text()
    )
    joint = result["examples"]["short/joint"]
    serial = result["examples"]["short/ji"]
    gate, alternate = (
        case["marginalPayersAndWitnesses"]["2000"] for case in (joint, serial)
    )
    assert gate == [2007, 1, 2] and alternate == [2025, 1, 2]
    assert all(joint["acknowledgementsBeforeSecondCapture"].values())
    (original,) = joint["ordinaryFunding"]
    assert tuple(original) == (2027, 1835)
    assert original not in joint["instrumentedFunding"]
    return card(
        "Fund the probe while the flight is passing",
        "Release 2027 and 1835 together, then repeat with 1835 first. On each fork’s first receipt from its gate, add one grant. Switch each probe off separately to identify the extra payment.",
        "Forks 2000 and 1896 spend the grants. Their neighbours acknowledge each payment. Receiver 1841 records the two arrivals.",
        f"On joint release, the extra payment from 2000 reaches {gate[0]} on its credit {gate[2]}. With 1835 first, {alternate[0]} receives it on its credit {alternate[2]}. In both cases 1896’s extra payment reaches 1903.",
        "On the short guide, 1841 hears from the same two payers as with the probes off. Tracing the joint release rules out the original order of the two funding sources. On the long guide, 1841 can often see the disturbance itself. The extra payments measure the response to added funding. Mechanical impulse remains open.",
        [
            (
                "Matched single-probe switches on paired releases",
                result["counterfactualSwitches"],
            ),
            (
                "Possible funding orders for the two short-guide joint receipts",
                len(joint["instrumentedFunding"]),
            ),
            (
                "Long-guide pairs with a new payer, 328, at 1841",
                f"{result['longThirdSide']} of 12",
            ),
        ],
    )


def donor_readout_card():
    folder = (
        HERE.parents[1]
        / "particle_identification/energy/guide_balance/reactions/in_flight/donor_readout"
    )
    result = runpy.run_path(str(folder / "check.py"))["run"]()
    assert (
        json.dumps(result, indent=2, sort_keys=True) + "\n"
        == (folder / "readings.json").read_text()
    )
    joint, serial = (result["examples"][f"0,2/00/{mode}"] for mode in ("joint", "ji"))
    (payer1, both), (payer2, last) = joint["receipts"]
    (same1, first), (same2, end) = serial["receipts"]
    assert (payer1, payer2, last) == (same1, same2, end) and both == last != first
    _, joint_first, joint_second = joint["result"]
    assert serial["result"][1:] == (joint_second, joint_first)
    wrong = result["examples"]["disturbance"]["result"][2]
    return card(
        "Identify both donors on two receipts",
        "Give six donor stations fixed provenance marks. Calibrate them on six solo flights. Test paired releases on both guide lengths using the previously measured exchange of destinations on joint release.",
        "Receiver 1841 reads the payer and mark on each incoming ticket.",
        f"On credits 1 and 2, {payer1} then {payer2} pay in both trials. Joint release gives marks {both} then {last}. Releasing {joint_second} first gives {first} then {end}.",
        f"1841 identifies {joint_first} then {joint_second} on joint release and the reverse order on serial release. The passive marks preserve which grants can pay and what the arrivals can buy. When the in-flight probes spend extra grants, the same decoder can name an unfunded donor, {wrong}.",
        [
            (
                "Paired flights with both donors identified in order",
                result["pairedCorrect"],
            ),
            ("Matched work payments after capture", result["workTickets"]),
            (
                "Impossible donor orders with the funded probes",
                f"{result['disturbance']['funding impossible']} of {sum(result['disturbance'].values())}",
            ),
        ],
    )


def pooled_work_card():
    folder = HERE.parents[1] / "particle_identification/energy/pooled_work"
    result = runpy.run_path(str(folder / "readout.py"))["analyze"]()
    assert json.dumps(result, indent=2) + "\n" == (folder / "readings.json").read_text()
    paid = result["firstBatchExamples"]["1833"]["clearancePayments"][-1]
    payee, _, issue, receipt = paid
    return card(
        "Price the third payment after two arrivals",
        "On the long guide release 2027, then 1835. Compare a silent bridge with one grant admitted at 1833 on its first receipt from 2000. Repeat at four receiver doses.",
        f"Observer 1841 pays its neighbours. Observer {payee} acknowledges the third task.",
        f"With the bridge funded, 1841 pays {payee} on its credit {issue}. The task arrives on {payee}’s credit {receipt} without adding funds at 1841.",
        "Both arrivals together could draw on 2027 and 1835, or on 1833 and 1835. Even the complete paid records permit both accounts. The task price measures the added work. A separate energy calibration is needed to identify a rest energy.",
        [
            (
                "Third-door price, bridge off / on",
                f"{result['thirdPriceWithoutBridge']} / {result['thirdPriceWithBridge']} grants",
            ),
            ("Work challenges across both guides", result["workChallenges"]),
            (
                "Observers needed to name both possible pairs on the long guide",
                result["minimalReporters"],
            ),
        ],
    )


def release_cards():
    records = json.loads((HERE / "release_window/held-readings.json").read_bytes())
    grid = json.loads((HERE / "release_window/grid.json").read_bytes())
    totals = grid["totals"]
    assert totals == {"correct": 36, "unreached": 4}
    assert len(grid["cases"]) == sum(totals.values())
    assert all(
        row["observer34"]["correct"] for row in grid["cases"] if "observer34" in row
    )
    assert [r["referenceRelease"] for r in records] == [[3484, 1741], [3486, 1742]]
    for pair in records:
        immediate, cleared = pair["cases"]
        assert pair["sameDepartures"] == 142
        assert immediate["release"] == cleared["release"] == [3483, 1740]
        assert immediate["serialLocalBooksAndArrivals"] == {
            "0": True,
            "51": True,
            "72": True,
        }
        assert immediate["deliveredClockMarks"] == cleared["deliveredClockMarks"]
        assert immediate["deliveredClockMarks"][-1] == [1956, 1934]
        assert (
            immediate["clocks"]["receipt"]["credits"]
            == cleared["clocks"]["receipt"]["credits"]
            == [1744, 1747, 1750]
        )
        assert immediate["work"] == cleared["work"] == [[1, 0]] * 3
        assert immediate["clocks"]["receipt"]["adaIntervals"] == [[0, 3]]
        placements = cleared["clocks"]["receipt"]["adaIntervals"]
        assert len(placements) == 10 and [0, 0] in placements
        for row, expected in ((immediate, [53, 1, 642]), (cleared, [57, 1, 645])):
            report = row["observer34"]
            assert (
                report["correct"]
                and report["entry"] == [34, 3872]
                and report["credit"] == 1935
            )
            assert report["ticket"] == expected
    trials = json.loads((HERE / "release_window/reporter.json").read_bytes())
    fifth = {}
    for trial in trials:
        event = trial["event"]
        assert (event["readerEntry"], event["readerCredit"]) == (3872, 1935)
        returns = trial["returns"]
        assert [p["ticket"] for p in returns] == [[51, 2, j] for j in (582, 583, 584)]
        assert [p["receiptEntry"] for p in returns] == [3491, 3497, 3503]
        assert all(p["transmittedMask"] == p["receivedMask"] for p in returns)
        masks = [p["receivedMask"] for p in returns]
        assert masks[:2] == [15, 15] and masks[2] in (15, 31)
        fifth[trial["gate"], trial["reportWhenPayer"]] = masks[2] >> 4
    assert [
        fifth[gate, source] for gate in (3483, "cleared") for source in (53, 57, None)
    ] == [1, 0, 0, 0, 1, 0]
    return [
        card(
            "Release at the same entry before or after clearance",
            "Move the reference grant at 72 to its first or second fresh receipt. In each setting, let 51 release immediately or after the reference has cleared.",
            "51 issues, 72 receives and observer 0 (Ada) counts her receipts",
            "51 releases at entry 3483, credit 1740 in both arms. 72’s receipt credits are 1744, 1747 and 1750.",
            "The complete local books and delivered signals of these three observers agree across arms. Pooling the other stations’ payments forces zero then three Ada ticks in the immediate arm. After clearance, ten count pairs fit the paid order, including zero then zero.",
            [
                ("Matching departure stamps per flight", records[0]["sameDepartures"]),
                ("Spendable units before / after each selected issue", "1 / 0"),
                ("Clock marks at 72 on the last receipt", "1956 and 1934"),
            ],
        ),
        card(
            "Let observer 34 predict what the shared records allow",
            "Keep the rule from the earlier release experiment. Test it without changing the rule at either new reference-grant date.",
            "Observer 34 reads the payer on one local receipt",
            "34’s entry 3872, credit 1935",
            "An arrival from 53 forecasts that the pooled records force zero then three Ada ticks. An arrival from 57 forecasts that zero then zero is possible. All four held comparisons agree. The same forecast passed across the full tested range wherever both local release conditions were reached.",
            [
                ("Ticket from 53 · side / ordinal", "1 / 642"),
                ("Ticket from 57 · side / ordinal", "1 / 645"),
                ("Held comparisons", sum(len(r["cases"]) for r in records)),
                (
                    "Full range, including the held comparisons",
                    f"{totals['correct']} correct · {totals['unreached']} unreached",
                ),
            ],
        ),
        card(
            "Send 34’s forecast to 72 on the returning payment",
            "Mute the fifth source and fit 34 with a switch that sets the fifth message bit when its payer is 53. Repeat with the switch set for payer 57 and with the switch silent.",
            "Observer 34 reports its payer. Station 72 reads the bit from 51.",
            "34 reads on credit 1935. At credit 1750, entry 3503, 72 receives ticket 584 on 51’s door 2.",
            "The first two returns carry a clear fifth bit. On the third, the switch for 53 distinguishes immediate release from clearance. Reversing the switch reverses the answer. The report delivers a forecast whose timing interpretation was checked against the pooled journals.",
            [
                (
                    "Bit at 72, immediate / cleared",
                    f"{fifth[3483, 53]} / {fifth['cleared', 53]}",
                ),
                ("Reversed switch", f"{fifth[3483, 57]} / {fifth['cleared', 57]}"),
                ("Silent switch", f"{fifth[3483, None]} / {fifth['cleared', None]}"),
            ],
        ),
    ]


def deck():
    checked = json.loads(gzip.decompress((HERE / "results.json.gz").read_bytes()))
    frozen = json.loads(gzip.decompress((HERE / "held-forecast.json.gz").read_bytes()))
    reporter = json.loads((HERE / "reporter.json").read_bytes())
    load = json.loads((HERE / "load/readings.json").read_bytes())
    assert [len(t) for t in load["calibration"]] == [0, 1, 2]
    selected = {
        t["gate"]: t["cuts"] for t in load["readings"] if t["background"] == "L"
    }
    service = selected["v241"]
    assert [t["entry"] for t in service] == [232, 233, 234, 235]
    paid = [[len(t["paid"][k]) for t in service] for k in range(2)]
    assert paid == [[1, 0, 1, 0], [2, 1, 2, 1]]
    assert [len(t["paid"][0]) for t in selected["cleared"]] == [1, 0]
    matched = service[2]["paid"][0][0]
    assert matched["ticket"] == [7, 0, 40] and matched["payee"] == 8
    assert frozen["seed"] == 2713 and frozen["base"] == [0, 1, 8]
    closed = closing_counts(frozen["opening"], frozen["reference"])[3]
    path = frozen["paths"]["0"]
    held = next(t for t in checked["comparisons"]["heldLevel0"] if t["donor"] == 0)
    assert held["seed"] == frozen["seed"] and held["issuesSHA256"] == digest(path)
    wait = next(d for d in held["delays"] if d["site"] == 3)
    assert path[:2] == [[0, 0, 37, 215, 105], [3, 1, 36, 209, 103]]
    assert (
        path[0][:3] == wait["arrival"] and path[1] == wait["departure"] + wait["issue"]
    )
    assert closed["next"] == 1 and closed["sent"][1] == 35 and closed["near"][1] == 12
    patch = next(
        r
        for r in checked["comparisons"]["bounded202"]
        if r["reference"] == "original-shut" and r["joint"] == "reference-shut"
    )
    repeat = next(d for d in patch["delays"] if d["site"] == 49)
    assert repeat["arrival"] == [72, 2, 582] and repeat["departure"] == [49, 0, 606]
    local = {t["background"]: t for t in reporter["trials"] if t["gate"] == "v240"}
    assert (
        set(local) == {"L", "R"}
        and reporter["seed"] == 1901
        and reporter["reporter"] == 7
    )
    for name, t in local.items():
        lights = next(c for c in t["controls"] if c["mode"] == "positive")
        idx = next(
            i
            for i, e in enumerate(t["terminals"])
            if e["site"] == t["excessExit"]["site"]
            and e["ordinal"] == t["excessExit"]["ordinal"]
        )
        ticks = int(name == "L")
        assert t["sourceCut"]["version"] == 240 and t["ticks"] == ticks
        assert sum(t["arrival"]["missingBySlot"]) == ticks
        assert lights["departure"] == lights["terminalLamps"][idx] == [ticks, ticks]
        assert t["excessExit"]["credit"] == 67
    g = checked["groups"]
    counts = [g[k]["issues"] for k in ("archivedLevel0", "heldLevel0", "bounded202")]
    waits = sum(v["arrivalsEarlierByCredit"] for v in g.values())
    early = sum(v["arrivalsEarlierByEntry"] for v in g.values())
    assert (counts, waits, early) == ([698, 3000, 4944], 158, 166)
    frames = [
        card(
            "Forecast the departure at observer 3",
            "On a fresh settled sphere, clear the three background grants. Before any joint exposure, follow the next doors for an extra grant at 0.",
            "Observers 0 and 3 · held seed 2713",
            f"3’s cleared reference: {stamp([closed['credit'] + closed['debit'], closed['credit']])}",
            "The first additional payment from 0 reaches 3. Its next departure should use door 1, ordinal 36, when its own credit reads 103.",
            [
                ("First ticket from 0", "Door 0 · ordinal 37"),
                ("Predicted recipient of 3’s payment", closed["near"][1]),
                ("Predicted departure at 3", stamp(path[1][3:])),
            ],
        ),
        card(
            "Receive the same ticket during the background",
            "In one fork, admit the extra unit with the three background grants. In the other, release it after all three have cleared.",
            "Observer 3 · first extra intake",
            f"Joint: {stamp(wait['jointArrival'])} · after clearance: {stamp(wait['serialArrival'])}",
            "In both runs 3 receives the payment issued by 0 through door 0, ordinal 37. With the background active, the payment arrives one receipt credit earlier at 3.",
            [
                ("Joint arrival credit", wait["jointArrival"][1]),
                ("After-clearance arrival credit", wait["serialArrival"][1]),
            ],
        ),
        card(
            "Send the excess on to observer 12",
            "Observer 3 records an ordinary intake before forwarding the excess in the joint exposure. In the after-clearance control its excess intake is immediately followed by its debit.",
            "Observer 3 · outgoing door 1, ordinal 36",
            f"Both departures: {stamp(wait['issue'])}",
            "Both issuance stamps match the frozen forecast. The intervening wait at the same station is one receipt in the joint run and zero in the control.",
            [
                (
                    "Joint wait in 3’s receipts",
                    wait["issue"][1] - wait["jointArrival"][1],
                ),
                ("After-clearance wait", wait["issue"][1] - wait["serialArrival"][1]),
                ("Departures in donor 0’s held flight", held["issues"]),
            ],
        ),
        card(
            "Check a measured wait on the Level 202 flight",
            "The original unit is at 49. Admit a further grant at 72 and use the separately measured original-only flight to identify the additional paid tickets.",
            "Observer 49 · bounded Level 202, seed 1499",
            f"Joint receipt: {stamp(repeat['jointArrival'])} · departure: {stamp(repeat['issue'])}",
            "49 receives 72’s ticket and waits one of its own receipt credits before issuing its forecast departure. The bounded trial uses the previously enrolled ticket route.",
            [
                ("Incoming at 49", "From 72 · door 2 · ordinal 582"),
                ("Outgoing at 49", "Door 0 · ordinal 606"),
                ("Departures in this comparison", patch["issues"]),
            ],
        ),
        card(
            "Read observer 7’s forecast at the collector",
            "On seed 1901, admit the extra unit when 8’s own book reaches entry 240. A calibrated observer 7 marks its expected wait and then its measured wait on two reserved report bits.",
            "Observer 7 and collectors 36 and 32",
            f"7’s intake → debit credits: L {local['L']['arrival']['credit']} → {local['L']['departure']['credit']} · R {local['R']['arrival']['credit']} → {local['R']['departure']['credit']}",
            "In background L one ordinary receipt is still due. In R none is due. The terminal payment in each trial carries the two corresponding readings.",
            [
                ("36 in L at own credit 67", "1 forecast · 1 observed"),
                ("32 in R at own credit 67", "0 forecast · 0 observed"),
            ],
        ),
        card(
            "Test what observer 7 can pay during the wait",
            "On a separate copy at each local entry, stop incoming transfers and let 7 pay ordinary tickets. Repeat with one calibration unit added.",
            "Observer 7 and receiving observer 8 · seed 1901, L",
            f"7’s entries 232–235; 8 matches the return at {stamp([matched['payeeEntry'], matched['payeeCredit']])}",
            "At entry 233 the excess is at 7, yet 7 can make zero fresh payments. An ordinary arrival at 234 restores one payment, ticket (7, 0, 40) to 8. This detector measures available transfers.",
            [
                ("Payments without preload", " → ".join(map(str, paid[0]))),
                ("With one extra unit", " → ".join(map(str, paid[1]))),
                ("After-clearance control, entries 234–235", "1 → 0"),
                ("Prepared calibration counts", "0, 1, 2"),
            ],
        ),
        card(
            "Compare all registered departures",
            "Count each additional issue once, including the terminal issue. Each forecast uses its issuer’s reference clearance and visits by the single excess.",
            "Issuing and receiving observers on three sets of flights",
            f"{sum(v['comparisons'] for v in g.values())} paired exposures · each station’s own notebook",
            "All 8,642 departures have the predicted local credit and entry. An arrival can move earlier. Measuring a material phase, frequency, wavelength or rest energy requires an independent instrument.",
            [
                ("Archived whole-sphere departures", counts[0]),
                ("Held whole-sphere departures", counts[1]),
                ("Bounded Level 202 departures", counts[2]),
                ("Earlier arrivals by credit / entry", f"{waits} / {early}"),
            ],
        ),
    ]
    brackets = json.loads((HERE / "bracketed_ticks/results.json").read_bytes())
    selected = [
        r
        for r in brackets["bounded202"]["trains"]
        if r["setting"]["joint"] == "reference-51" and r["events"][0][0] == 51
    ]
    assert len(selected) == 2
    for r in selected:
        assert [e[:3] for e in r["events"]] == [
            [51, 2, 582],
            [51, 2, 583],
            [51, 2, 584],
        ]
        assert r["clock0"]["possibilities"] == [[0, 3]]
    issue, receipt = sorted(selected, key=lambda r: r["events"][0][3])
    issuer_ticks = [s[2] for s in issue["siteStamps"]]
    receiver_ticks = [s[2] for s in receipt["siteStamps"]]
    assert issuer_ticks == [1740, 1743, 1746] and receiver_ticks == [1744, 1747, 1750]
    ada = brackets["bounded202"]["bestNamed"]
    ada_ticks = [t["stamp"][2] for t in ada["ticks"]]
    assert ada["clock"] == 0 and ada_ticks == [1954, 1955, 1956]
    full = json.loads((HERE / "bracketed_ticks/native.json").read_bytes())
    dark = full["bounded"]
    assert dark["owner"] == 0 and dark["final"][0] == dark["final"][1]
    assert dark["final"][0]["finalJournalLength"] == 3931
    assert dark["receivedDark"] == dark["receivedJoint"]
    assert all(
        len(t["pages"]) == 10 and len(t["marks"]) == 2 for t in dark["receivedJoint"]
    )
    flights = [
        r
        for group in brackets.values()
        for r in group["trains"]
        if r["events"][0][3] == 0
    ]
    returning = next(
        r
        for r in flights
        if r["setting"].get("donor") == 19 and r["events"][0][0] == 19
    )
    bea = next(b for b in returning["best"] if b["clock"] == 11)
    assert bea["possibilities"] == [[3, 0]]
    home11 = next(t for t in full["whole"] if t["donor"] == 19 and t["owner"] == 11)
    assert home11["expandedBooksMatch"] and home11["receivedPagesAndMarksMatch"]
    assert home11["lastTestedCredit"] == 100
    funding = json.loads((HERE / "bracketed_ticks/witness.json").read_bytes())
    for name, allowed, counts in [
        ("patch", [49], [0, 3]),
        ("whole", [0, 1, 19], [3, 0]),
    ]:
        for comparison in funding[name]["readings"].values():
            assert comparison["possibleMatchedTickCounts"] == [counts]
            ticks = [t for c in comparison["causalCertificates"] for t in c["ticks"]]
            assert len(ticks) == 3 and all(
                t["possibleGrantSites"] == allowed for t in ticks
            )
    quiet = next(r for r in flights if r["setting"].get("donor") == 12)
    assert quiet["qualifyingClocks"] == 0
    separated = sum(bool(r["disjoint"]) for r in flights)
    assert (separated, len(flights)) == (8, 9)
    panel = json.loads((HERE / "bracketed_ticks/panel/certificate.json").read_bytes())
    sizes = {kind: len(roster) for kind, roster in panel["minimumRosters"].items()}
    assert sizes == {
        "receiverClocks": 18,
        "bilateralReturns": 19,
        "bilateralReturnsAndTicks": 21,
    }
    assert all(panel["clockIntervals"][kind] == [[0, 3]] for kind in sizes)
    assert len(panel["clockIntervals"]["fourObservers"]) == 10
    frames.extend(
        [
            card(
                "Compare three departures with observer 0’s independent receipts",
                "On the bounded Level 202 flight, 51 pays 72 three times through door 2. Match ordinary intakes at outside observer 0 with the reference that withholds the extra grant.",
                "Observer 0 (Ada), issuer 51, receiver 72 and the stations that link their records",
                f"51’s credits at issue {' → '.join(map(str, issuer_ticks))} · 72’s at receipt {' → '.join(map(str, receiver_ticks))}",
                "51 counts three credits in each gap. The pooled payment chains place zero of Ada’s receipts in the first gap and three in the second, whether measured between issues or between arrivals. Only the original unit at 49 can fund her three tickets here.",
                [
                    ("Issue ordinals", "582 → 583 → 584"),
                    ("Ada’s intervening credits", ", ".join(map(str, ada_ticks))),
                    ("Counts on Ada’s clock", "0 then 3"),
                    ("Ada’s matching journal at clearance", "3,931 entries"),
                    (
                        "Journals needed for the receipt-clock count",
                        sizes["receiverClocks"],
                    ),
                    (
                        "Also match both ends of every return / every return and Ada tick",
                        f"{sizes['bilateralReturns']} / {sizes['bilateralReturnsAndTicks']}",
                    ),
                ],
            ),
            card(
                "Try the same clock comparison on the held sphere",
                "On held seed 2713, donor 19 pays 10 three times. Count ordinary receipts at observer 11 whose local paid history through the receipt matches the reference.",
                "Observer 11 (Bea) and issuer 19 · donor 12 as control",
                "19’s credits 93 → 96 → 99 · in the control, 12’s credits 95 → 98 → 101",
                "Bea’s receipts through credit 100 match the reference, including their signals. The pooled payment chains place three in the first gap and zero in the second. Donor 19 could fund them. In the donor-12 control neither gap forces a matching outside tick.",
                [
                    ("Bea’s matching ticks, donor 19", "3 then 0"),
                    (
                        "Trains distinguished by some outside clock",
                        f"{separated} of {len(flights)}",
                    ),
                    ("Donor 12’s receiving station", "23"),
                ],
            ),
        ]
    )
    frames.extend(release_cards())
    frames.append(detour_card())
    frames.extend(arm_clock_cards())
    frames.append(guide_recoil_card())
    frames.append(in_flight_probe_card())
    frames.append(donor_readout_card())
    frames.append(pooled_work_card())
    frames.append(storage_clock_card())
    frames.append(storage_period_card())
    frames.append(occupied_probe_card())
    mixture = HERE.parents[1] / "particle_identification/photon/angular_aperture/work/pulse_mixture"
    samples = json.loads((mixture / "readings.json").read_bytes())
    assert samples["8"] == samples["20"]
    singles, mixed = samples["8"]["twoSingles"], samples["8"]["blankAndDouble"]
    assert len(singles) == len(mixed) == 3
    pulse = card(
        "[OW-02] [OW-15] Compare two pulse mixtures",
        "On a separate bounded Level 202 guide, 1940 sends one pulse on each of two trials, or stays dark once and sends two on the other. Choose zero, one or two challenge grants at 160.",
        "Receiver 162 dates the paid task from 167 against an independent closing payment from 185",
        "Success gives 167 at credit 1 and 185 at credit 2. On failure 162 receives only the closing payment.",
        "With the same two emitted pulses in each pair of trials, the ordering of the task frequencies reverses when one challenge grant is added. Both preparations pass the two-grant challenge.",
        [(f"{k} challenge grants · two singles / dark plus double", f"{singles[k]}/2 · {mixed[k]}/2")
         for k in range(3)],
    )
    pulse["evidence"] = "../../particle_identification/photon/angular_aperture/work/pulse_mixture/README.md"
    frames.append(pulse)
    frames.extend(port_track_cards())
    frames.extend(recoil_and_quadrupole_cards())
    return dict(
        id="flight-clocks",
        title="Can a station forecast when the moving excess leaves?",
        rows=["OW-02", "OW-03", "OW-15", "OW-16", "OW-30"],
        preparation="Compare one extra grant during a finite background with a separate cleared reference. The excess is identified by outgoing door ordinals and matched receipts. Separate preparations compare pulse mixtures at 162 on Level 202 and routes and echoes on a complete Level 4 sphere. A separate Level 3 preparation tests six directional shutters.",
        scope="Predicts local notebook credits and entries of the moving excess under fixed background grants, cyclic doors and full clearance. The clock measures its station’s receipts. A calibrated phase or energy of the excitation remains open.",
        frames=frames,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    replay = deck()
    text = json.dumps(replay, ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(text)
    assert text == path.read_text()
    print(
        f"{len(replay['frames'])} flight-clock cards match the checked local readings."
    )

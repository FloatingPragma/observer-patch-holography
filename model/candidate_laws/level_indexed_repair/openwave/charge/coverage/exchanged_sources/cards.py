"""Build the exchanged-source replay from the checked Level 0 outlet records."""
import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def collector_debits(trial):
    return [sum((word & 7) == 1 for word in bytes.fromhex(page))
            for page in trial["words"][32:38]]


def dated_frame():
    directory = HERE / "mixed/dated"
    tables, observations = run_path(str(directory / "read.py"))["measure"]()
    panel = next(row for row in tables if len(row["panel"]) == 3)
    packets = run_path(str(directory / "packets.py"))
    with gzip.open(directory.parent / "books.json.gz", "rt") as stream:
        rows = json.load(stream)
    with gzip.open(packets["ARCHIVE"], "rt") as stream:
        n, dim, classes, _, _, entries = packets["check"](rows, json.load(stream))
    assert dim == panel["dimension"] == 7 and list(range(32)) in classes
    assert entries[(1,)] != entries[(4,)] or entries[(4, 0)] != entries[(4, 4)]
    dates = [observations[word][1][2] for word in [(0, 0, 0), (3, 11, 5)]]
    return {
        "label": "Keep the dates delivered to the outlets",
        "substrate": "Collect the clock marks at 33, 35 and 37 on matched copies. Separately check how much a hypothetical reader could learn from every incident packet’s ten original pages and two clock marks.",
        "observer": "37 reads two dates from observer 0 on a held triple. Replacing the three sources preserves the compact outlet entries and changes the second date.",
        "clock": "Keep each date in its position on the receiving outlet’s own clock.",
        "reading": "The extra information separates more histories and breaks a tie in the earlier proof. Other matching programs still force one additive value for all 32 interior sources. Each outlet-local deposit can carry its own value.",
        "values": [{"label": "37’s dates on the two triples", "value": " versus ".join(", ".join(map(str, pair)) for pair in dates)},
                   {"label": "Distinct records with the three clock mounts", "value": str(panel["observations"])},
                   {"label": "Distinct full-packet records", "value": str(n)},
                   {"label": "Independent additive values on this menu", "value": str(dim)}],
        "evidence": "mixed/dated/README.md",
    }


def central_frame(cycles):
    central = run_path(str(HERE.parent / "central/check.py"))
    meters = central["native_meters"]()
    for counts, label in zip(cycles, ("cycle0", "cycle1"), strict=True):
        assert (sum(counts[::2]), sum(counts[1::2])) == meters[label][0]
    outlets, charges = meters["cycle1"]
    bright = []
    for charge in charges:
        sixths = 6 * charge
        assert sixths.denominator == 1
        bright.append(central["bright"]([int(sixths)], 3))
    assert bright == [1, 0]
    return {
        "label": "Distinguish a sharp half from a whole charge",
        "substrate": "Give 162 cleared grants at source 1. Compare its restored cycle to the source-0 standard on the seven-grant cut and on the original opening.",
        "observer": "Outlets 32–37 count debits to collector 40. In the proposed phase test Ada addresses one separately prepared product on one arm.",
        "clock": "Compare debit totals at the marked end of each cycle. Count the proposed three electric turns against a separately calibrated electron standard.",
        "reading": "Both outlet calibrations agree at source 0. If their source-1 assignments are sharp electric charges, three turns give opposite predictions. A mixture of whole charges with mean ½ stays bright. No electric fringe was acquired.",
        "values": [
            {"label": "Measured alternating outlet totals at source 1", "value": ", ".join(map(str, outlets))},
            {"label": "Candidate charges in the source-0 unit", "value": " and ".join(map(str, charges))},
            {"label": "Predicted bright probabilities after three turns", "value": " and ".join(map(str, bright))},
        ],
        "evidence": "../central/README.md",
    }


def addressed_pair_frame():
    evidence = HERE.parent / "central/addressed_pair"
    answers, _ = run_path(str(evidence / "check.py"))["measure"]()
    return {
        "label": "Address the two captures independently",
        "substrate": "On a physical Level 202 ring, payer 33363969 releases two deposits. At each catcher, independently apply one of three paid gate settings after capture.",
        "observer": "Six fixed payees each check for their own gate’s payment between two local markers. An occupied catcher can pay the second task that reaches its gate.",
        "clock": "At settings (0,0), 33358361 and 32674328 each record a marker at credit one, the gate at two and the closer at three.",
        "reading": "The two occupied catchers distinguish all nine settings. Two direct deposits and preset doors reproduce every later word. The finite phase bound assumes one scalar two-path phase on each sharp product, used once with fixed preparation and detector.",
        "values": [
            {"label": "Measured distinct answers with both captures", "value": str(answers["pair"])},
            {"label": "With one / neither catcher filled", "value": f"{answers['left']} / {answers['blank']}"},
            {"label": "Ideal setting identification under the scalar-phase hypothesis", "value": "at most 4/9"},
        ],
        "evidence": "../central/addressed_pair/README.md",
    }


def origin_probe_frame():
    directory = HERE.parent / "central/addressed_pair/origin_probe"
    openings, runs = run_path(str(directory / "check.py"))["measure"]()
    # The second catcher is 33363974. Each verified suffix starts with the
    # funded probe, then the catcher's reply, and ends with the closing mark.
    def suffix(arm, coding):
        return runs[0, arm, coding, 1][3]

    reporter = [suffix(arm, "clear")[-1][5] for arm in ("AB", "BA", "directAB")]
    assert reporter[0] == reporter[1]
    codes = [
        " / ".join(str(suffix(arm, coding)[1][-1]) for arm in ("AB", "BA"))
        for coding in ("marked", "swapped")
    ]
    return {
        "label": "Exchange which branch reaches one catcher",
        "substrate": "On one physical Level 202 opening, 33363969 pays both children before either spends. Serving the separated deposits in opposite orders exchanges their final catchers with all initial doors fixed.",
        "observer": "The parent knows which child returned first. At either catcher the same fresh unmarked probe gives identical dated records across the two origins. A separate observer, 32670726, distinguishes emission from direct deposits.",
        "clock": "After emission, 32670726 receives the probe at credit one and the closing marker at two. After direct filling it receives only the marker at one.",
        "reading": "One addressed catcher can report the original branch when it is marked. Swapping the marks reverses its answer, and matching marks on direct deposits reproduce the immediate reply. The comparison identifies production history and reporter bits.",
        "values": [
            {"label": "Fixed openings permitting exchanged origins (of 243)", "value": str(sum(openings.values()))},
            {"label": "Closing credit after emission / direct deposits", "value": f"{reporter[0]} / {reporter[2]}"},
            {"label": "Payload at 33363974 for A first / B first", "value": f"{codes[0]} initially, {codes[1]} after swap"},
        ],
        "evidence": "../central/addressed_pair/origin_probe/README.md",
    }


def product_circuit_frame():
    origin = HERE.parent / "central/addressed_pair/origin_probe"
    reader = run_path(str(origin / "product_circuit/read.py"))
    bills = reader["read"](origin, verbose=False)
    forward, reverse = bills["matched"]
    extra, held = bills["extra"]
    assert extra == held
    return {
        "label": "Reverse the current through both separated catches",
        "substrate": "On the intact two-branch opening, pay for a six-contact circuit through the same two catchers. Reverse its signed payments on every measured edge. Each catcher then buys one job on each of its three doors.",
        "observer": "33358343 and 33363974",
        "clock": "Each catcher counts its own next three paid issues. The drive buyers account separately for all work before the assay.",
        "reading": "Both catchers’ bills change with drive direction. Withhold both original products and the same change survives. One extra complete turn at each station preserves every net edge current and removes the directional bill difference. Each retained product saves one grant of the drive in either direction.",
        "values": [
            {
                "label": "Two bills, forward and reversed",
                "value": f"{forward} and {reverse} grants"
            },
            {
                "label": "With extra turns at the same two currents",
                "value": f"{extra} both ways"
            }
        ],
        "evidence": "../central/addressed_pair/origin_probe/product_circuit/README.md"
    }


def build():
    run_path(str(HERE / "check.py"))["analyze"]()
    mixed = run_path(str(HERE / "mixed/check.py"))["analyze"]()
    assert mixed == json.loads((HERE / "mixed/readings.json").read_text())
    detailed = mixed["readings"]["compact words and local grants"]
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        data = json.load(stream)
    trials = {tuple(row["grants"]): row for row in data["common"]["probes"]}
    singles = [32 + collector_debits(trials[(u,)]).index(1) for u in (0, 1)]
    doubles = [collector_debits(trials[(u, u)]) for u in (0, 1)]
    assert doubles[0] == doubles[1]
    cycles = [collector_debits(trials[(u,) * 162]) for u in (0, 1)]
    pairs = [(0, 1), (20, 33), (21, 32), (26, 37), (27, 36)]
    links = []
    for left, right in pairs:
        a, b = [32 + collector_debits(trials[(u,)]).index(1) for u in (left, right)]
        assert collector_debits(trials[(left, left)]) == collector_debits(trials[(right, right)])
        links.append(f"{a}–{b}")
    return {
        "id": "exchanged-sources",
        "title": "What can the outlets tell when two sources are exchanged?",
        "rows": ["OW-01", "OW-12"],
        "preparation": "On whole Level 0 opening 5007, start each trial from the same seven-grant preparation. Swap the source of the next grant between paired working stations.",
        "scope": "These observations test how outlet readings compose on a specified population and detector. Assigning them electric charges requires a separate physical assay.",
        "frames": [
            {
                "label": "Exchange the sources after seven grants",
                "substrate": "Clear the sphere after each of seven preparation grants. Then test one grant at each of the 38 working stations on separate copies.",
                "observer": "At every paired station, exchanging the source exchanges the new issue and receipt records. The two source stations retain their distinct earlier books.",
                "clock": "At either 0 or 1, its single-grant challenge spans local credits 109 to 112.",
                "reading": "Each source reaches a different outlet in 117 payments. Omitting the last preparation grant makes both reach 32, in 99 and 92 payments.",
                "values": [{"label": "Least grants to achieve paired ready doors", "value": str(len(data["common"]["grants"]))},
                           {"label": "Collection sites for sources 0 and 1", "value": ", ".join(map(str, singles))}],
            },
            {
                "label": "Give the same source two pulses",
                "substrate": "Admit two grants at 0 or two at 1, clearing between grants. Read the six outlets on the same prepared cut.",
                "observer": "Each outlet sees the same ordered debit doors and receipt positions across the two trials. At 34 the first payer enters through different inlets.",
                "clock": "Keep the ordinal of each receipt in each outlet’s own book.",
                "reading": "A meter assigning one unit to a debit at 34 and half at 35 gives 1 and ½ on the single pulses, then 1½ on both doubles. Measuring the payer distinguishes the doubles.",
                "values": [{"label": "Double-pulse debits at 32 through 37", "value": ", ".join(map(str, doubles[0]))},
                           {"label": "First inlet at 34 for the doubles", "value": "0 versus 1"}],
            },
            {
                "label": "Compare the doubles across all six outlets",
                "substrate": "Repeat each of ten source programs from the common cut. On each of five pairs the singles hit different outlets and the two repeated-source programs give identical counts.",
                "observer": "The six outlets count their own collection debits. Compare all six counts together at the end of each program.",
                "clock": "Keep both grants in each enrolled double and wait for collection before comparing.",
                "reading": "If one fixed real-valued meter reads only these counts and adds on repetition, each equal double forces equal readings on its two singles. The five links then force the same single-pulse reading on all 38 sources.",
                "values": [{"label": "Outlet pairs linked by equal doubles", "value": ", ".join(links)},
                           {"label": "Sources tested with a single grant", "value": str(sum(len(key) == 1 for key in trials))}],
            },
            {
                "label": "Restore the doors after a full cycle",
                "substrate": "Give 162 individually cleared grants at the same source and check the ready doors after the last issue.",
                "observer": "All six outlets count their own collection debits. Exchanging the source exchanges their alternating totals.",
                "clock": "Count the full enrolled cycle before comparing the two trials.",
                "reading": "The earlier meter again gives 1 and ½ per restored cycle. A physical charge measurement must establish which preparation gives its unit.",
                "values": [{"label": "Outlet counts after 162 grants at 0", "value": ", ".join(map(str, cycles[0]))},
                           {"label": "Outlet counts after 162 grants at 1", "value": ", ".join(map(str, cycles[1]))}],
            },
            {
                "label": "Keep each payer and the local grants",
                "substrate": "Enroll every empty, single and ordered two-grant program on the same cut. After a first grant at 4, a second at 0 or 4 gives the six outlets identical books. A single at 4 also matches a single at 1.",
                "observer": "All six outlets retain their payer identities, payloads and local grants. On a held triple, station 32 can tell when it received a local grant even though the collection totals agree.",
                "clock": "Compare each outlet’s complete ordered entries through its local closing mark.",
                "reading": "Any additive reading from these six records gives one common value for all 32 interior sources. The six outlets can independently distinguish deposits made at their own stations. A physical charge reading still needs an independent calibration.",
                "values": [{"label": "Programs through two grants", "value": str(mixed["programs"])},
                           {"label": "Distinct six-outlet records", "value": str(detailed["observations"])},
                           {"label": "Independent equalities", "value": str(detailed["rank"])}],
                "evidence": "mixed/README.md",
            },
            dated_frame(),
            central_frame(cycles),
            addressed_pair_frame(),
            origin_probe_frame(),
            product_circuit_frame(),
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the source records.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate the archived viewer data.")
    body = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if parser.parse_args().write:
        path.write_text(body)
    elif path.read_text() != body:
        raise SystemExit(f"{path.name} differs from the verified evidence.")

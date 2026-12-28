"""Find every stable response distinguishable on a fixed menu of actual one-unit flights."""

import argparse
from collections import defaultdict, deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
ARCHIVE = LAW / "experiments/downstream"
CHARGE = LAW / "openwave/charge"


def frozen(obj):
    if isinstance(obj, list):
        return tuple(map(frozen, obj))
    if isinstance(obj, dict):
        return tuple((key, frozen(value)) for key, value in sorted(obj.items()))
    return obj


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def read_encounters(cold, source, records):
    # Every run begins with the same local cold books. The local suffix up to
    # this encounter thus specifies the full book for equality comparisons.
    pages = {u: [] for u in range(len(cold))}
    for hop, event in enumerate(records, 1):
        u, v = event["sender"], event["peer"]
        ticket = event["door"], event["sent"]
        delivered = frozen(event["packet"])
        direct = frozen(event.get("direct"))
        pages[u].append(("issue", v, ticket, event["outWord"], delivered, frozen(event["issue"]), direct))
        if v not in pages:
            continue
        stamp = (v, u, ticket[0], ticket[1], event["receipt"]["credit"], event["receipt"]["entry"])
        pages[v].append(("receipt", u, ticket, event["inWord"], delivered,
                         frozen(event["before"]), frozen(event["receipt"]), direct))
        if v != source:
            receiver_reading = v, tuple(pages[v])
            yield "receiver", receiver_reading, source, hop, stamp
            if u != source:
                joined = u, tuple(pages[u]), receiver_reading
                yield "both_endpoints", joined, source, hop, stamp


def selective(first, target):
    """Count what one complete reading determines when the receiver may abstain."""
    totals = defaultdict(int)
    cross_check = defaultdict(int)
    matching_stamps = defaultdict(dict)
    for view, members in first.items():
        outcomes = {target[s] for s in members}
        totals["ambiguous" if len(outcomes) > 1 else "determined"] += len(members)
        if len(members) > 1 and len(outcomes) == 1:
            totals["determinedWithMultiplePossibleDonors"] += len(members)
        for s, (hop, stamp) in members.items():
            held = {target[a] for a in members if a != s}
            if len(held) != 1:
                verdict = "mixedCalibration" if held else "unseen"
            else:
                verdict = "correct" if target[s] in held else "wrong"
            cross_check[verdict] += 1
            if len(outcomes) == 1 and target[s] not in matching_stamps[stamp]:
                matching_stamps[stamp][target[s]] = (s, hop, view)
    control = None
    for stamp, readings in sorted(matching_stamps.items()):
        if len(readings) != 2:
            continue
        a, b = (readings[i] for i in (0, 1))
        assert a[2] != b[2]
        control = dict(stamp=stamp, donors=[a[0],b[0]], hops=[a[1],b[1]])
        break
    return dict(coveredMenu=dict(totals), leaveOneDonorOut=dict(cross_check),
                equalTicketAndClockWithDistinctDecodableBooks=control)


def finite_partitions(encounters, sources, labels, scalar):
    counts = defaultdict(int)
    overlaps = defaultdict(dict)
    first = {}
    for view, donor, step, stamp in encounters:
        counts[donor] += 1
        votes = first.setdefault(view, {})
        assert donor not in votes
        votes[donor] = (step, stamp)
    for group in first.values():
        for a, (i, stamp) in group.items():
            for b, (j, other) in group.items():
                if a >= b:
                    continue
                assert stamp == other
                if b not in overlaps[a]:
                    overlaps[a][b] = [i, j, list(stamp)]
                    overlaps[b][a] = [j, i, list(stamp)]

    groups, trees, chains = [], [], []
    longest = []
    no_reading = sorted(sources - counts.keys())
    visited = set()
    for u in sorted(counts):
        if u in visited:
            continue
        tree = []
        group = set([u])
        pending = deque([u])
        while pending:
            a = pending.popleft()
            for b in sorted(overlaps[a]):
                if b not in group:
                    group.add(b)
                    pending.append(b)
                    tree.append([a, b, *overlaps[a][b]])
        groups.append(sorted(group))
        trees.append(tree)
        visited.update(group)
        for a in sorted(group):
            paths = {a: [a]}
            queue = deque([a])
            while queue:
                current = queue.popleft()
                for b in sorted(overlaps[current]):
                    if b not in paths:
                        paths[b] = paths[current] + [b]
                        queue.append(b)
            for b, path in paths.items():
                if len(path) > len(longest):
                    longest = path
    if longest:
        chains = [[a, b, *overlaps[a][b]] for a, b in zip(longest, longest[1:])]

    width = max(labels).bit_length()
    allowed = [mask for mask in range(1 << width)
               if all(len({(mask & labels[s]).bit_count() % 2 for s in group}) == 1 for group in groups)]
    assert len(allowed).bit_count() == 1
    cross_class = [mask for mask in allowed if len({(mask & labels[s]).bit_count()%2 for s in counts})>1]
    detectable = [sorted({donor for donor in group}) for group in first.values() if len(group) > 1]
    return dict(
        receipts=sum(counts.values()), distinctReadingWords=len(first), sourcesWithNoEligibleReceipt=no_reading,
        distinctSharedReadingWords=len(detectable), directlyTiedSourcePairs=sum(map(len, overlaps.values()))//2,
        maximalDistinguishableClasses=groups, equalityForests=trees, longestShortestEqualityChain=chains,
        selectiveScalar=selective(first, scalar),
        independentParkedParityCombinations=len(allowed).bit_length()-1, survivingParityMasks=allowed,
        nonconstantSurvivingParityMasks=cross_class,
    )


def shared_ticket_control(rays, pointwise):
    # Last link of the measured four-edge chain. At the *same* receipt
    # 31's book agrees, while the paying neighbour can tell these trials apart.
    sources = (11, 30)
    cutoff = (2, 17)
    common, prior = [], []
    for source, end in zip(sources, cutoff):
        payment = rays[source][end-1]
        incoming, = [e for e in rays[source][:end-1] if e["peer"] == 18]
        common.append([payment["sender"], payment["peer"], payment["door"], payment["sent"],
                       payment["receipt"]["credit"], payment["receipt"]["entry"], payment["packet"][1]])
        prior.append([incoming["sender"], incoming["door"], incoming["sent"], incoming["receipt"]["credit"]])
    assert common[0] == common[1] and prior[0] != prior[1]
    for kind, encounters in pointwise.items():
        views = {donor: view for view, donor, step, _ in encounters
                 if (donor, step) in zip(sources, cutoff)}
        assert (views[11] == views[30]) == (kind == "receiver")
    return dict(donors=sources, sharedPayment=common[0], immediatelyPriorReceiptsAt18=prior)


def run():
    cold_archive = load(ARCHIVE/"opening.json.gz")
    archive = load(ARCHIVE/"flights.json.gz")
    assert cold_archive["seed"] == archive["seed"] == 1597
    assert cold_archive["fingerprint"] == archive["opening"]
    assert sha256((ARCHIVE/"opening.json.gz").read_bytes()).hexdigest() == archive["parentSHA256"]
    cold = cold_archive["coldBooks"]
    rays = {int(k): v for k,v in archive["rays"].items()}
    sources = set(rays)
    graph = [cold[str(u)]["neighbours"] for u in range(len(cold))]
    cold_words = [bytes.fromhex(cold[str(u)]["words"]) for u in range(len(cold))]
    registered = json.loads((CHARGE/"certificate.json").read_bytes())
    # Re-evaluate the calibrated measurement with this opening's physical
    # port order. Permuting the three local ports preserves their parity equations.
    reader = runpy.run_path(str(CHARGE/"check_halves.py"))
    chart = reader["next_sides"](cold_words, [b""] * len(cold))
    assert chart == [cold[str(u)]["state"]["hand"] for u in range(len(cold))]
    certificate = reader["parity_basis"](graph)
    labels, basis = certificate["siteSignatures"], certificate["basisSupports"]
    assert certificate == registered["certificate"] and len(set(labels)) == len(cold)
    initial = reader["signature"](graph, basis, chart)
    receipt_reader = runpy.run_path(str(ARCHIVE/"check.py"))["ordinary"]
    pointwise = defaultdict(list)
    for source, records in sorted(rays.items()):
        receipt_reader(cold,source,records)
        hands = list(chart)
        for event in records:
            side = event["outWord"] & 7
            assert side == event["door"] < 3 and event["issue"]["hand"] == (side+1) % 3
            hands[event["sender"]] = (side+1) % 3
        assert reader["signature"](graph, basis, hands) ^ initial == labels[source]
        for kind, view, donor, step, stamp in read_encounters(cold, source, records):
            pointwise[kind].append((view, donor, step, stamp))

    # Receiver-only and paired classifications are conditional on a same-label
    # answer at every eligible receipt. The calibration is common to all sources.
    scalar = [cold[str(s)]["parity"] for s in range(len(cold))]
    masks = [m for m in range(1 << len(basis))
             if all((m & labels[s]).bit_count() % 2 == scalar[s] for s in range(len(cold)))]
    assert len(masks) == 1
    outcomes = {k: finite_partitions(v, sources, labels, scalar) for k,v in sorted(pointwise.items())}
    diagnostic = outcomes["receiver"]["selectiveScalar"]["equalTicketAndClockWithDistinctDecodableBooks"]
    diagnostic["incomingClockPairs"] = [
        rays[donor][step-1]["packet"][1] for donor,step in zip(diagnostic["donors"], diagnostic["hops"])
    ]
    return dict(opening=archive["opening"], sources=sorted(sources),
                singleReleasesMissingFromArchive=sorted(set(range(len(cold)))-sources),
                uniqueHandoffs=sum(map(len, rays.values())), calibratedScalarMask=masks[0],
                parkedReadings={str(s): labels[s] for s in sorted(sources)},
                inputSHA256={p.name: sha256(p.read_bytes()).hexdigest() for p in
                             [ARCHIVE/"opening.json.gz", ARCHIVE/"flights.json.gz", CHARGE/"certificate.json"]},
                classifications=outcomes, independentSenderControl=shared_ticket_control(rays,pointwise))


def replay(results):
    def event(label, substrate, observer, clock, reading, *values):
        return dict(label=label, substrate=substrate, observer=observer, clock=clock,
                    reading=reading, values=[dict(label=k,value=str(v)) for k,v in values])

    labels = results["parkedReadings"]
    receivers = results["classifications"]["receiver"]
    joined = results["classifications"]["both_endpoints"]
    a, b, _, _, stamp = receivers["longestShortestEqualityChain"][0]
    v, u, side, ticket, clock, entry = stamp
    control = results["independentSenderControl"]
    payer, peer, door, ordinal, at, _, reports = control["sharedPayment"]
    last_donors = control["donors"]
    prior_a, prior_b = control["immediatelyPriorReceiptsAt18"]
    assert prior_a[3] == prior_b[3]
    positive = receivers["selectiveScalar"]["equalTicketAndClockWithDistinctDecodableBooks"]
    detector, other, gateway, issue, time, _ = positive["stamp"]
    donor_a, donor_b = positive["donors"]
    first_clock, second_clock = positive["incomingClockPairs"]
    sizes = sorted(map(len, joined["maximalDistinguishableClasses"]), reverse=True)
    def pair(value):
        return " / ".join(map(str,value))
    record = dict(
        id="moving-response", title="Which charge reading could travel with a single unit?",
        rows=["OW-01", "OW-04"],
        preparation="On a settled whole Level 0 opening, release one unit from each of 37 donors in separate trials and follow its paired payments to collection. The fresh-resident and source-original comparisons at station 7 each use a separate prepared Level 0 opening.",
        scope="Tests whether a reproducible source-dependent label is readable at every neutral handoff. The stationary ten-bit responses and individual flights are measured. A mobile electric charge common to every release and the physical identity of the moving excitation remain open.",
        frames=[
            event("Calibrate the parked readings",
                  "Pool the working stations’ closing paid directions and subtract those of their common opening.",
                  "The 38 working stations", "After the final collector payment in each trial",
                  "Each source gave a distinct ten-bit response after collection. The ordinary flights contain exactly one released unit each.",
                  ("Enrolled single releases", len(results["sources"])), ("Paid handoffs, including collection", results["uniqueHandoffs"]),
                  (f"Donor {a} · parked bits as integer", labels[str(a)]), (f"Donor {b} · parked bits as integer", labels[str(b)])),
            event("Find an identical receipt",
                  f"After releases at {a} or {b}, station {u} sends through side {side}, ticket {ticket}, to {v}.",
                  f"Station {v}", f"Credit {clock} · entry {entry}",
                  "Its complete local history and received packet agree. Any stable response available at every receiver must give the same answer on these two flights.",
                  ("First source", a), ("Second source", b)),
            event("Ask the paying neighbour",
                  f"After releases at {last_donors[0]} or {last_donors[1]}, {payer} sends side {door}, ticket {ordinal}, to {peer}.",
                  f"Stations {peer} and {payer}", f"{peer} credit {at} · preceding receipt at {payer} credit {prior_a[3]}",
                  f"{peer} receives identical clocks and has the same full book. Its payer can distinguish which neighbour sent the immediately preceding payment.",
                  ("Received clock pair", pair(reports)), (f"Payer’s earlier peer · donor {last_donors[0]}", prior_a[0]),
                  (f"Payer’s earlier peer · donor {last_donors[1]}", prior_b[0])),
            event("Read a difference at a fixed ticket",
                  f"{other} sends side {gateway}, ticket {issue}, to {detector} on two other one-unit flights.",
                  f"Station {detector}", f"Credit {time} in both trials",
                  "The received clock reports differ. The two complete books select opposite parked scalar values on the enumerated menu.",
                  (f"Clock pair · donor {donor_a}", pair(first_clock)), (f"Clock pair · donor {donor_b}", pair(second_clock))),
            event("Check every eligible handoff",
                  "Chain equal local books across all enrolled releases. Each equal pair constrains the same proposed carried label.",
                  "Each receiver, then both endpoints together", "From each local opening through its last eligible receipt",
                  "All single-receiver cases join. Paired books distinguish one donor from the others on this menu. Every nonzero additive combination of parked bits still fails somewhere.",
                  ("Single-receiver receipts", receivers["receipts"]), ("Two-endpoint receipts", joined["receipts"]),
                  ("Paired class sizes", " and ".join(map(str,sizes))), ("Nonzero parked bit combinations surviving", len(joined["nonconstantSurvivingParityMasks"]))),
        ],
    )
    returns = json.loads((HERE / "returns/readings.json").read_bytes())
    archive = returns["archive"]
    echo = archive["witnesses"]["bond"]
    assert (echo["donor"], echo["outwardPayment"], echo["stations"]) == (0, 25, [26, 37, 26])
    assert echo["offsetChanges"] == [5, 1]
    held = [v for k, v in returns["held"].items() if k.endswith("/standard")]
    odd = sum(v["calibrationsWithOddTransfer"]["64"] for v in held)
    total = sum(v["eligibleReturns"] for v in held)
    first, back = echo["tickets"]
    cut = event(
        "Return the unit across the same bond",
        "On opening 1597, one surplus released at 0 passes from 26 to 37 and immediately back. Both stations recover their earlier holdings.",
        "Stations 26 and 37",
        f"26 issues at credit {first['issue'][1]} and receives at {back['receipt'][1]} · 37 receives and issues at credit {first['receipt'][1]}",
        "The paid doors retain opposite unit changes in the calibrated meter. All 64 calibrations that read the four reference donors as odd give an odd change at both ends.",
        ("Signed change at 26", "−1"), ("Signed change at 37", "+1"),
        ("Control return with zero change", "16 → 27 → 16"),
        ("Odd under every calibration · four fresh openings", f"{odd} of {total:,} returns"),
    )
    assert archive["witnesses"]["zeroControl"]["stations"] == [16, 27, 16]
    cut["evidence"] = "returns/README.md"
    record["frames"].append(cut)
    capture_dir = HERE.parent / "particle_identification/fresh_capture"
    capture = json.loads((capture_dir / "readings.json").read_bytes())["observers"]["standard/33"]
    for name, sign in (("positive", {"8": 1}), ("negative", {"2": 2}), ("replacement", {})):
        for stage, station in (("capture", 7), ("release", 20), ("task", 33)):
            assert capture[name][stage]["holding"] == station
            assert capture[name][stage]["selectedTernary"] == sign
    cut = event(
        "Compare capture with a fresh resident",
        "On a separate Level 0 opening, 7 receives from donor 8 or 2, or starts with a freshly supplied unit. Each trial receives one release grant at 7 and one task grant at 20.",
        "Station 20 and its payee 33",
        "20 pays at its first credit · 33 confirms at its first credit",
        "20 receives the same ticket in all three trials, and 33 confirms the same task. The selected sign remains at its donor. A separate message bit at 8 reaches 33.",
        ("Extra holding relative to the blank", "7 → 20 → 33"),
        ("Ternary change after the task", "+1 at 8 or −1 at 2"),
        ("Fresh resident’s ternary change", "0"),
        ("7’s issue credit after capture / fresh supply", "1 / 0"),
        ("Task grants for the same payment", "1 with a resident · 2 in the blank"),
    )
    cut["evidence"] = "../particle_identification/fresh_capture/README.md"
    record["frames"].append(cut)

    exterior = HERE / "returns/exterior"
    matches = json.loads((exterior / "matches.json").read_bytes())["cases"]
    case = next(c for c in matches if c["center"] == 24)
    witness = case["witness"]
    mask = json.loads((exterior / "readings.json").read_bytes())["archive"]["calibration"]["24"]["mask"]
    assert mask == case["mask"] and case["commonInteriorStockCoefficient"] == 0
    assert [row["donor"] for row in witness["compared"]] == [12, 35]
    at_12, at_35 = witness["compared"]
    withheld = case["thirdPartyComparison"]
    assert withheld["complete"] and withheld["donors"] == [12, 35]
    first_count, second_count = (row["count"] for row in withheld["arms"])
    assert (first_count % 2, second_count % 2) == (at_12["exteriorXor"], at_35["exteriorXor"])
    cut = event(
        "Pool the nine notebooks around 24",
        f"On opening 1597, {witness['payer']} pays 24 on side {witness['side']}, ticket {witness['ordinal']}, after a release at either 12 or 35.",
        "Station 24, its neighbours within two contacts, and the exterior reporters",
        f"24 receives at credit {witness['receiverCredit']} · entry {witness['receiverEntry']} in both trials",
        "All nine nearby notebooks agree, including the carried clocks and pages. Observers at least three contacts away recover opposite source parities even with both donors’ books withheld.",
        ("Identical notebooks", len(case["ball"])),
        ("Counted exterior tickets after release at 12 / 35", f"{first_count} / {second_count}"),
        ("Exterior parity after release at 12 / 35", f"{at_12['exteriorXor']} / {at_35['exteriorXor']}"),
        ("Parity calibration", f"Mask {mask} · one of 64"),
    )
    cut["evidence"] = "returns/exterior/README.md"
    record["frames"].append(cut)

    originals = json.loads((capture_dir / "original/readings.json").read_bytes())
    sources = ("22", "24", "28")
    for opening in originals.values():
        signs = [opening["sourceReadings"][u][0] for u in sources]
        assert signs == [-1, 0, 1]
        assert ["common/" + u for u in sources] in opening["completePanelClasses"]
        assert ["branch/22", "branch/24"] in opening["completePanelClasses"]
        for observed in opening["blinded"].values():
            author, tasks = observed["author"], observed["tasks"]
            assert tasks["one"] == ([8] if author is not None else [])
            assert tasks["two"] == ([8, 20] if author is not None else [8])
            assert tasks["adaptive"] == tasks["two" if author == 15 else "one"]
    cut = event(
        "Can 7 distinguish the sources after capture?",
        "On a fresh Level 0 bank, release one unit at 22, 24 or 28. Relay 2 pays 7 on side 0, ticket 1. All three funded packets carry the same three label bits.",
        "Station 7 and its two task detectors, 8 and 20",
        "7 receives on credit 1 · the merger stamps the original on its own credit 1",
        "When the original record is made at the common merger, all three sources leave identical complete panel books. Their independently measured source signs differ.",
        ("Source 22 / 24 / 28", "−1 / 0 / +1"), ("Original author in all three trials", "1"),
        ("Receiver's label mask", "7"), ("Adaptive task, all three trials", "7 pays 8"),
    )
    cut["evidence"] = "../particle_identification/fresh_capture/original/README.md"
    record["frames"].append(cut)
    cut = event(
        "Change where the original is written",
        "Prepare the same three labels so the original is stamped before the merger. The supplied detector at 7 requests a second grant only when that stamp names 15.",
        "Station 7 and its payees 8 and 20",
        "The branch author stamps on credit 1 · each paid detector confirms on its own first credit",
        "7 now pays both detectors after a release at 28. Fixing the grants makes all funded sources pay the same detectors. This measures the packet’s recorded origin. Its physical electric response remains open.",
        ("Original author · source 22 / 24 / 28", "9 / 9 / 15"),
        ("Adaptive payees · author 9 / 15", "8 only / 8 and 20"),
        ("Fixed one / two grants · funded", "8 only / 8 and 20"),
        ("Fixed one / two grants · blank", "none / 8 only"),
    )
    cut["evidence"] = "../particle_identification/fresh_capture/original/README.md"
    record["frames"].append(cut)
    record["paymentsLabel"] = "Opening 1597, donor 0 · two paid contacts on the same free flight"
    record["payments"] = [
        {"from": p["issuer"], "to": p["payee"], "door": p["side"], "ordinal": p["ordinal"],
         "sendEntry": p["issue"][0], "sendCredit": p["issue"][1],
         "receiveEntry": p["receipt"][0], "receiveCredit": p["receipt"][1]}
        for p in echo["tickets"]
    ]
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Write the full equality certificate")
    args = parser.parse_args()
    results = run()
    for name, data in (("results.json", results), ("replay.json", replay(results))):
        text = json.dumps(data, ensure_ascii=False, indent=2) + "\n"
        out = HERE / name
        if args.write:
            out.write_text(text)
        else:
            assert out.read_text() == text
    for kind, row in results["classifications"].items():
        print(kind, row["receipts"], row["maximalDistinguishableClasses"], row["independentParkedParityCombinations"])

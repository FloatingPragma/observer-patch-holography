"""Reacquire the sharp flight pairs and compare each station's local history at Ada's handoff."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path.insert(0, str(LAW / "experiments/downstream"))
from native_readings import grant
from continuation import reserve
from engine import prepare, Settlement

MOUNT = LAW / "experiments/port_memory"
GRANTS = (0, 4, 11)
SEED = 1777


def project(record):
    u, v = record["sender"], record["peer"]
    shared = dict(payer=u, payee=v, side=record["door"], ordinal=record["sent"],
                  packet=record["packet"], direct=record.get("direct"))
    issue = dict(shared, kind="issue", word=record["outWord"], own=record["issue"])
    receipt = dict(shared, kind="receipt", word=record["inWord"], own=record["receipt"],
                   prior=record["before"]) if "receipt" in record else None
    return issue, receipt


def observation(prefix):
    local = defaultdict(list)
    for record in prefix:
        issue, receipt = project(record)
        local[record["sender"]].append(issue)
        if receipt is not None:
            local[record["peer"]].append(receipt)
    # Equality uses the actual serialized fields. The common cold books cancel.
    return {u: json.dumps(events, sort_keys=True) for u, events in local.items()}


def compact(event):
    return [1, event["sender"], event["issue"]["entry"], event["issue"]["credit"], event["door"],
            event["peer"], event.get("receipt",{}).get("entry",-1),
            event.get("receipt",{}).get("credit",-1), event["outWord"] >> 3]


def acquire():
    original = json.loads((MOUNT/"readings.json").read_bytes())["heldExchange"]
    basic = runpy.run_path(str(MOUNT/"experiment.py"))["read_flight"]
    apparatus = prepare(0,seed=SEED,reverse_priority=False)
    parent = Settlement(apparatus).advance()
    assert original["seed"] == SEED and parent.fingerprint() == original["parentFingerprint"]
    result = []
    for n in range(max(GRANTS)+1):
        if n in GRANTS:
            menu, = [m for m in original["menus"] if m["priorGrants"] == n]
            assert parent.settled and (parent.stock[apparatus.active] == 1).all()
            incident = parent.near[0].tolist()
            arm = dict(prior=n, ready=int(parent.hand[0]), neighbours=incident,
                       opening=parent.fingerprint(), paths={})
            assert arm["ready"] == menu["readySide"]
            for source in range(38):
                end, expected = basic(parent,source)
                bank = reserve(parent,[source])
                events = grant(bank,source)
                assert list(map(compact,events)) == expected and bank.fingerprint() == end.fingerprint()
                hit = next((i for i,e in enumerate(events) if e["peer"] == 0),None)
                if source == 0 or hit is None:
                    arm["paths"][str(source)] = dict(side=None, cause="launched at Ada" if source == 0 else "collected before Ada")
                    continue
                prefix = events[:hit+2]
                assert prefix[-1]["sender"] == 0 and prefix[-1]["door"] == arm["ready"]
                assert prefix[0]["sender"] == source
                assert all(a["peer"] == b["sender"] for a,b in zip(prefix,prefix[1:]))
                side = incident.index(prefix[-2]["sender"])
                arm["paths"][str(source)] = dict(side=side, events=prefix)
            hits = [row["side"] for row in arm["paths"].values() if row["side"] is not None]
            assert len(hits) == menu["arrivals"] and sorted(set(hits)) == menu["observedSides"]
            result.append(arm)
        if n < max(GRANTS):
            parent, _ = basic(parent,0)
    return result


def brief(e):
    return dict(home=e["sender"], peer=e["peer"], side=e["door"], ticket=e["sent"],
                issueEntry=e["issue"]["entry"], issueCredit=e["issue"]["credit"],
                receiptEntry=e["receipt"]["entry"], receiptCredit=e["receipt"]["credit"],
                mask=e["outWord"]>>3, reportedClocks=e["packet"][1])


def analyze(arm):
    rooms = range(38)
    neighbours = arm["neighbours"]
    count = Counter(row.get("cause",str(row["side"])) for row in arm["paths"].values())
    paths = {int(s): v["events"] for s,v in arm["paths"].items() if v["side"] in (0,1)}
    side = {s: arm["paths"][str(s)]["side"] for s in paths}
    prefix = {s: observation(v) for s,v in paths.items()}
    outgoing = neighbours[arm["ready"]]
    # Can the named recipient infer the input on its own cut? It knows the
    # handoff arrival from Ada and whether it has already issued to her.
    receiver_reports = []
    for s, events in paths.items():
        already = [e for e in events[:-1] if e["sender"] == outgoing and e["peer"] == 0]
        if arm["ready"] in (0,1):
            assert bool(already) == (side[s] == arm["ready"])
        receiver_reports.append(dict(source=s, side=side[s], earlierIssuesToAda=len(already),
                                     receivedAt=events[-1]["receipt"]["credit"],
                                     entry=events[-1]["receipt"]["entry"]))

    footprints = []
    for a,b in product([s for s in paths if side[s]==0], [s for s in paths if side[s]==1]):
        left, right = paths[a], paths[b]
        x,y = left[-1],right[-1]
        assert x["sender"]==y["sender"]==0 and x["peer"]==y["peer"]==outgoing
        changed = [s for s in rooms if prefix[a].get(s) != prefix[b].get(s)]
        assert set([0,neighbours[0],neighbours[1]]) <= set(changed)
        _,rb = project(x)
        _,rc = project(y)
        # A received packet includes its source-provided clocks and all pages;
        # a single ticket comparison includes its observer's actual local time.
        compact_same = compact(x) == compact(y)
        own_stamp = (x["door"], x["sent"], x["issue"]["credit"], x["issue"]["entry"], x["outWord"])
        alt_stamp = (y["door"], y["sent"], y["issue"]["credit"], y["issue"]["entry"], y["outWord"])
        assert own_stamp == alt_stamp
        footprints.append(dict(sources=[a,b], differing=changed, sameCompactBothEnds=compact_same,
                               sameOutgoingPacket=x["packet"]==y["packet"], sameRecipientEntry=rb==rc,
                               sameEntirePayee=outgoing not in changed))
    def description(row):
        return dict(**row, lastTwoPayments=[[brief(e) for e in paths[s][-2:]] for s in row["sources"]])
    minimum = min(len(row["differing"]) for row in footprints)
    smallest = [r for r in footprints if len(r["differing"])==minimum]
    # Prefer direct admissions at both doors for the stated shortest example.
    chosen = min(smallest, key=lambda r:(sum(len(paths[s]) for s in r["sources"]),r["sources"]))
    equal_receivers = [r for r in footprints if r["sameEntirePayee"]]
    delivered = {str(i): sorted({tuple(path[-1]["packet"][1]) for s,path in paths.items() if side[s]==i}) for i in (0,1)}
    return dict(prior=arm["prior"],ready=arm["ready"],payee=outgoing,sourceCounts=dict(count),
                crossInputPairs=len(footprints),sameOutgoingCompactStamp=len(footprints),
                sameCompactBothEnds=sum(r["sameCompactBothEnds"] for r in footprints),
                sameOutgoingPacket=sum(r["sameOutgoingPacket"] for r in footprints),
                sameRecipientEntry=sum(r["sameRecipientEntry"] for r in footprints),
                sameFullReceiver=len(equal_receivers), minimumChangedSites=minimum,
                minimumPair=description(chosen), selectedReceiverMatch=description(equal_receivers[0]) if equal_receivers else None,
                changeHistogram=dict(sorted(Counter(len(r["differing"]) for r in footprints).items())),
                allFootprints=footprints, receiverLocalTests=receiver_reports, deliveredClockPairs=delivered)


def sharp_record_check(openings):
    held, = [m for m in openings if m["ready"] == 1]
    sites = held["minimumPair"]["differing"]
    assert sites == [0,3,11] and held["minimumPair"]["sameOutgoingPacket"]
    assert all({0,3,11} <= set(row["differing"]) for m in openings for row in m["allFootprints"])
    # Use one sharp bit per *whole distinguishable local history*. No
    # state preparation, superposition or reversible decoder is native here.
    far = (1 << len(sites))-1
    def reduced(mask, sign):
        rho = Counter()
        for left,right in product((0,far),repeat=2):
            if (left ^ right) & (far ^ mask):
                continue
            rho[left & mask,right & mask] += Fraction(sign if left!=right else 1, 2)
        return rho
    supports = []
    for mask in range(far+1):
        plus, minus = reduced(mask,1), reduced(mask,-1)
        assert (plus != minus) == (mask == far)
        supports.append(dict(access=[s for i,s in enumerate(sites) if mask & (1<<i)],
                             reducedStatesDiffer=plus!=minus))
    outcome = {}
    for label, sign in (("positive",1),("negative",-1),("unreadWhichPath",0)):
        rho = reduced(far,sign)
        mean = sum(weight for (left,right),weight in rho.items() if left ^ right == far)
        outcome[label] = str((1+mean)/2)
    assert outcome == {"positive":"1", "negative":"0", "unreadWhichPath":"1/2"}
    return dict(assumption="Orthogonal product records, equal coherent branch amplitudes, arbitrary local basis control and no opposite-arm record outside the included stations or preparation apparatus.",
                sites=sites, allSubsystems=supports, positiveJointParity=outcome)


def replay(result):
    held, indirect, baseline = result["openings"]
    assert [r["ready"] for r in (held,indirect,baseline)] == [1,2,0]
    sides = held["minimumPair"]["sources"]
    early, late = held["minimumPair"]["lastTwoPayments"]
    other = indirect["minimumPair"]["lastTwoPayments"]
    probs = result["sharpRecordComparison"]["positiveJointParity"]
    isolated = HERE.parent / "particle_identification/photon/gateways/isolated_receiver"
    witness = runpy.run_path(str(isolated / "read.py"))["run"]()
    assert witness == json.loads((isolated / "readings.json").read_text())
    prompt = witness["examples"]["silent/prompt"]
    delayed = witness["examples"]["silent/delayed"]
    pairs = witness["crossInputOverlapsOnWitnessAndClockBooks"]
    size = len(pairs["silent"])
    settings = len(witness["physicalGatewayLabels"]) * len(witness["totalPromptPaymentsByArm"])
    reported = witness["completePromptScoresOutOfSix"]["input"]
    mouths = HERE.parent / "particle_identification/photon/three_apertures"
    aperture = runpy.run_path(str(mouths / "read.py"))["run"]()
    assert aperture == json.loads((mouths / "readings.json").read_text())
    hits = aperture["hits"]
    enroll = aperture["fundedPerSetting"]
    scalar = " or ".join(map(str, aperture["scalarForecast"]))
    turns_folder = HERE.parent / "particle_identification/matter/spin/turn_aperture"
    turns = runpy.run_path(str(turns_folder / "read.py"))["run"]()
    assert turns == json.loads((turns_folder / "readings.json").read_text())
    pole_size, opposite_hits = turns["calibration"]
    def frame(label, substrate, observer, clock, reading, *v):
        return dict(label=label,substrate=substrate,observer=observer,clock=clock,reading=reading,
                    values=[dict(label=k,value=str(value)) for k,value in v])
    return dict(id="path-witness",title="Who remembers which door the unit came through?",rows=["OW-06","OW-07","OW-29"],
                preparation="The first five frames follow single releases on the same settled Level 0 opening, seed 1777. Two separate Level 202 preparations test timing and aperture counts. A complete Level 3 sphere supplies the held turn comparison.",
                scope="The records identify who can read a route, when a signal arrived and whether the aperture counts fit one fixed complex amplitude per mouth. The coherent source, spin and electromagnetic wave interpretations remain open.",
                frames=[
                    frame("Compare two arrivals at Ada",
                          f"Fund station {sides[0]} or {sides[1]} separately. Each pays Ada directly through its own side 2.",
                          "Ada (0)",f"Credit {early[0]['receiptCredit']} · entry {early[0]['receiptEntry']} in both runs",
                          "Ada receives side 0 in one trial and side 1 in the other. The incoming tickets establish a distinguishable incident record.",
                          ("First payer",sides[0]),("Other payer",sides[1]),("Issue ordinal at each payer",early[0]["ticket"])),
                    frame("Read the identical outgoing packet",
                          "Ada pays Bea from her first ready door. The packet carries all the same pages and reported clocks.",
                          "Ada (0)",f"Credit {early[1]['issueCredit']} · entry {early[1]['issueEntry']}",
                          "Both launches produce the same side, ordinal and outgoing packet. The signed and ordinary exchanges agree on this measurement.",
                          ("Side",early[1]["side"]),("Ticket",early[1]["ticket"]),("Reported clock pair"," / ".join(map(str,early[1]["reportedClocks"])))),
                    frame("Ask Bea about her own book","Bea now holds the unit. She can check whether she has already paid Ada since opening.",
                          "Bea (11)",f"Credit {early[1]['receiptCredit']} in both runs",
                          "For every arrival on these two input doors, Bea’s earlier issue to Ada identifies input 1. Its absence identifies input 0 at this marked receipt.",
                          (f"Receipt entry · launch {sides[0]}",early[1]["receiptEntry"]),
                          (f"Receipt entry · launch {sides[1]}",late[1]["receiptEntry"]),
                          ("Eligible launches",held["sourceCounts"]["0"]+held["sourceCounts"]["1"])),
                    frame("Use an independent output door","After four cleared grants at Ada, repeat the two donor trials. This time Ada pays station 5.",
                          "Station 5",f"Credit {other[0][1]['receiptCredit']} · entry {other[0][1]['receiptEntry']} on both selected trials",
                          "The compact stamps match. The reported Bea clock carried to station 5 reveals the difference.",
                          ("Launch 3"," / ".join(map(str,other[0][1]["reportedClocks"]))),
                          ("Launch 11"," / ".join(map(str,other[1][1]["reportedClocks"]))),
                          ("Matching endpoint stamps",f"{indirect['sameCompactBothEnds']} of {indirect['crossInputPairs']} pairs")),
                    frame("What a phase test must control","In the shortest pair, only three working stations have different histories at the cut. Each holds a sharp record distinguishing the branches.",
                          "Ada, station 3 and Bea","At Bea’s receipt on credit 99 · original opening",
                          "With ideal coherent preparation and control of all three records, their joint parity can test the relative sign. An uncontrolled orthogonal path record removes that contrast.",
                          ("Stations holding marks",", ".join(map(str,held["minimumPair"]["differing"]))),
                          ("Positive phase, predicted P(+)",probs["positive"]),("Negative phase",probs["negative"]),
                          ("Paths dephased",probs["unreadWhichPath"])),
                    frame("Time an arrival with the route hidden",
                          f"Cross input gateways {', '.join(map(str, witness['physicalGatewayLabels']))} with both routes. The same payer, {witness['sciencePayer']}, sends the signal to W.",
                          f"W ({witness['witness']}) and its clock observers",
                          f"Prompt signal on W’s credit {prompt['scienceCredit']}, shutter on {prompt['shutterCredit']}. Delayed signal on credit {delayed['scienceCredit']}, after the shutter on {delayed['shutterCredit']}.",
                          "Across different inputs on opposite routes, W and its clocks have identical unmarked books. A source mark identifies the input while the route stays hidden.",
                          ("Matching input pairs · silent", f"{sum(pairs['silent'].values())} of {size}"),
                          ("Matching pairs · source marked", f"{sum(pairs['input'].values())} of {size}"),
                          ("Inputs identified · source marked", f"{reported['input']} of {settings}"),
                          ("Best route score · source marked", f"{reported['arm']} of {settings}")),
                    frame("Test the held aperture pair",
                          f"Enroll {enroll} funded routes per shutter setting. Each single mouth passed {hits['1']} route. A+B and B+C passed {hits['3']} each.",
                          f"Observer {aperture['receiver']}",
                          f"A paid arrival from {aperture['sciencePayer']} precedes the closing receipt from {aperture['closingPayer']}.",
                          "The two calibration pairs force the held amplitudes to add or cancel if all three are fixed complex scalars. A mixture of prepared routes fits the measured fractions.",
                          ("A+C · fixed-amplitude forecast", f"{scalar} of {enroll}"),
                          ("A+C · measured", f"{hits['5']} of {enroll}"),
                          ("All mouths closed", f"{hits['0']} of {enroll}"),
                          ("A+C · separate obstruction lifted", f"{hits['released']} of {enroll}")),
                    frame("Turn a calibrated pole through four angles",
                          f"Enroll {pole_size} sectors for each pole. Four guides implement the distinct nonidentity powers of the same proper 72° turn.",
                          f"Observer {turns['detector']}",
                          f"The signal from {turns['sciencePayer']} precedes the closing receipt from {turns['clockPayer']} when the aperture passes it.",
                          "The spatial sectors predict the held counts. A single fixed qubit axis frame misses at least one probability. Two shared random frames fit the pooled rates.",
                          ("Direct and opposite · arrivals", f"{pole_size} and {opposite_hits} of {pole_size}"),
                          ("72°, 144°, 216°, 288°", f"{', '.join(map(str, turns['heldHitsOfSix']))} of {pole_size}"),
                          ("Fixed qubit · gap with exact pole standards", f"≥ {100 * turns['fixedQubitMinimumMaximumProbabilityError']:.2f} percentage points"),
                          ("Matched collection records", turns["matchedDirectSuffixes"])),
                ])


def collect(write):
    archive = acquire()
    tape = (json.dumps(archive,separators=(",",":"))+"\n").encode()
    path=HERE/"tickets.json.gz"
    if write:
        path.write_bytes(gzip.compress(tape,mtime=0))
    else:
        assert gzip.decompress(path.read_bytes())==tape
    results = dict(seed=SEED, parentsSHA256=sha256((MOUNT/"readings.json").read_bytes()).hexdigest(),
                   rawSHA256=sha256(tape).hexdigest(), openings=[analyze(a) for a in archive])
    results["sharpRecordComparison"] = sharp_record_check(results["openings"])
    for name, material in (("results.json",results),("replay.json",replay(results))):
        data = json.dumps(material,indent=2,ensure_ascii=False)+"\n"
        out=HERE/name
        if write:
            out.write_text(data)
        else:
            assert out.read_text()==data
    for row in results["openings"]:
        keys=("prior","ready","sourceCounts","crossInputPairs","sameCompactBothEnds","sameOutgoingPacket",
              "sameRecipientEntry","sameFullReceiver","minimumChangedSites")
        print({k:row[k] for k in keys},row["minimumPair"]["sources"], row["minimumPair"]["differing"])
    return results


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="Store the reacquired evidence")
    collect(parser.parse_args().write)

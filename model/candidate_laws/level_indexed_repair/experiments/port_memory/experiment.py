"""Test a complete local outgoing-port description of an identified free flight."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from continuation import advance_reserved, reserve
from engine import Settlement, prepare
from ports import GATEWAYS, gateway


def last_sides(bank, active):
    sides = np.zeros(len(active), dtype=np.int8)
    for u in np.flatnonzero(active):
        start = bank.start[u]
        ops = bank.tape[start : start + bank.credit[u] + bank.debit[u]] & 7
        sides[u] = ops[ops < 3][-1]
    return sides


def read_flight(parent, source):
    """Follow the only surplus through the newly written endpoints."""
    bank = reserve(parent, [source])
    advance_reserved(bank, [source])
    cursor = parent.credit + parent.debit
    credit = parent.credit.copy()
    rows = []
    u = source
    while u != bank.a.sink:
        word = int(bank.tape[bank.start[u] + cursor[u]])
        side = word & 7
        assert side < 3
        v = int(bank.near[u, side])
        cursor[u] += 1
        row = [1, u, int(cursor[u]), int(credit[u]), side, v, -1, -1, word >> 3]
        if v != bank.a.sink:
            receipt = int(bank.tape[bank.start[v] + cursor[v]])
            slot = (receipt & 7) - 3
            assert 0 <= slot < 3 and bank.priority[v, slot] == u
            assert receipt >> 3 == word >> 3
            cursor[v] += 1
            credit[v] += 1
            row[6:8] = [int(cursor[v]), int(credit[v])]
        rows.append(row)
        u = v
    assert np.array_equal(cursor, bank.credit + bank.debit)
    assert np.array_equal(credit, bank.credit)
    return bank, rows

def first_pairs(a, bank, source, rows, previous_sides):
    seen = {source}
    pairs = []
    for index, (receipt, issue) in enumerate(zip(rows, rows[1:])):
        station = receipt[5]
        if station in seen:
            continue
        seen.add(station)
        assert issue[1] == station
        # Only complete working neighbourhoods can send and receive in all doors.
        if any(v == a.sink for v in a.near[station]):
            continue
        incoming_side, = np.flatnonzero(a.near[station] == receipt[1])
        version = int(bank.debit[station] + bank.credit[station])
        credit = int(bank.credit[station])
        assert receipt[6:8] == [version + 1, credit + 1]
        assert issue[2:4] == [version + 2, credit + 1]
        expected = (int(previous_sides[station]) + 1) % 3
        assert issue[4] == expected
        pairs.append(dict(station=station, source=source, issueOffset=index+1, incomingSide=int(incoming_side),
                          outgoingSide=issue[4], receipt=receipt, issue=issue))
    return pairs


def instrument_key(pair):
    # The receiving neighbour sees the issue in the second row. Drop the
    # receiving station's *previous* neighbour, the very input to be inferred.
    return tuple(pair["receipt"][6:9] + pair["issue"][1:])


def diverse_witnesses(pairs):
    choices = {}
    for pair in pairs:
        choices.setdefault(pair["incomingSide"], pair)
    return [choices[side] for side in sorted(choices)]


def measure(seed, rev):
    a = prepare(0, seed=seed, reverse_priority=rev)
    z = Settlement(a).advance()
    assert z.settled and (z.stock[a.active] == 1).all()
    bank = z
    previous = last_sides(bank, a.active)
    sources = [int(s) for s in np.flatnonzero(a.active)]
    by_station = defaultdict(list)
    flights = {}
    total = 0
    for source in sources:
        final, rows = read_flight(bank, source)
        flights[source] = rows
        assert (final.stock[a.active] == 1).all()
        total += len(rows)
        for pair in first_pairs(a, bank, source, rows, previous):
            by_station[pair["station"]].append(pair)
    stations = {}
    richest_match = []
    richest_match_station = None
    longest_suffix = None
    common_full_suffix_pairs = 0
    for station, pairs in sorted(by_station.items()):
        sides = sorted({pair["incomingSide"] for pair in pairs})
        out, = {pair["outgoingSide"] for pair in pairs}
        masked = defaultdict(list)
        for pair in pairs:
            masked[instrument_key(pair)].append(pair)
        best = max((diverse_witnesses(group) for group in masked.values()), key=len)
        for j, left in enumerate(pairs):
            for right in pairs[j+1:]:
                if left["incomingSide"] == right["incomingSide"] or instrument_key(left) != instrument_key(right):
                    continue
                ltail = flights[left["source"]][left["issueOffset"]:]
                rtail = flights[right["source"]][right["issueOffset"]:]
                if ltail == rtail:
                    common_full_suffix_pairs += 1
                    if longest_suffix is None or len(ltail) > longest_suffix["legCount"]:
                        longest_suffix = dict(station=station, legCount=len(ltail),
                                              firstArrivals=[left,right], remainingReceipts=ltail)
        if len(best) > len(richest_match):
            richest_match = best
            richest_match_station = station
        stations[str(station)] = dict(firstArrivals=len(pairs), inputSides=sides,
            outputSide=out, outputGateway=gateway(out),
            matchedInputCount=len(best), countedByInput=dict(sorted(Counter(
                pair["incomingSide"] for pair in pairs).items())))
    fullest = max(by_station, key=lambda s:(len(stations[str(s)]["inputSides"]), -s))
    return dict(seed=seed, reversedPriority=rev, openingFingerprint=z.fingerprint(),
        grants=len(sources), pairedLegs=total, inputOutputPairs=sum(map(len, by_station.values())),
        stations=stations, firstWitness=diverse_witnesses(by_station[fullest]),
        adaWitness=diverse_witnesses(by_station[0]), matchedStation=richest_match_station,
        matchedWitness=richest_match, commonFullSuffixPairs=common_full_suffix_pairs,
        longestCommonFullSuffix=longest_suffix), flights


def held_exchange():
    seed = 1777
    a = prepare(0, seed=seed)
    z = Settlement(a).advance()
    assert z.settled
    bank = z
    openings = {}
    all_pairs = {}
    menus = []
    for n in range(65):
        prev = last_sides(bank, a.active)
        h = (int(prev[0]) + 1) % 3
        if any((i,h) not in all_pairs for i in range(3)):
            pairs = []
            for source in map(int, np.flatnonzero(a.active)):
                final, rows = read_flight(bank, source)
                assert (final.stock[a.active] == 1).all()
                pairs.extend(p for p in first_pairs(a, bank, source, rows, prev) if p["station"] == 0)
            assert pairs and all(p["outgoingSide"] == h for p in pairs)
            observed = diverse_witnesses(pairs)
            menu = dict(commonPriorAdaGrants=n, openingVersion=int(bank.debit[0]+bank.credit[0]),
                          openingCredit=int(bank.credit[0]), lastIssueSide=int(prev[0]),
                          firstReceipts=len(pairs), witnesses=observed)
            openings.setdefault(h, menu)
            menus.append(dict(priorGrants=n, readySide=h, arrivals=len(pairs),
                              observedSides=[p["incomingSide"] for p in observed]))
            for p in observed:
                all_pairs.setdefault((p["incomingSide"],h), dict(priorGrants=n, pair=p))
        if len(all_pairs) == 9 or n == 64:
            break
        bank, _ = read_flight(bank, 0)
    return dict(seed=seed, parentFingerprint=z.fingerprint(), settings=sorted(openings),
                firstEnrollments={str(h):v for h,v in sorted(openings.items())},
                menus=menus, cumulativeWitnesses=[all_pairs[k] for k in sorted(all_pairs)])


def phase_challenge():
    # The reference's memory modes are the three distinguishable input records.
    # The fourth input on the ordered 0,1 square has a minus sign in challenger 2.
    joint = np.zeros((9,9), dtype=int)
    signed = joint.copy()
    for i in range(3):
        for h in range(3):
            joint[3*h+i,3*i+h] = 1
            signed[3*h+i,3*i+h] = -1 if i==h==1 else 1
    for candidate in (joint, signed):
        assert np.array_equal(candidate.T @ candidate, np.eye(9, dtype=int))
    assert np.array_equal(joint**2, signed**2)
    # Double both the normalization of the equal incoming sum and the matching
    # analyzer; the resulting integer score in {0,4} is four times probability.
    outcomes = {}
    for name, candidate in (("exchange",joint),("signedExchange",signed)):
        readings = []
        for h in (0,1):
            source = np.zeros(9, dtype=int)
            source[h] = source[3+h] = 1
            output = (candidate @ source).reshape(3,3)
            assert sum(output[h]**2) == 2
            readings.append(int((output[h,0]+output[h,1])**2) // 4)
        outcomes[name] = readings
    assert outcomes == dict(exchange=[1,1], signedExchange=[1,0])
    return outcomes


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    options = ap.parse_args()
    assert __debug__
    assert len(set(GATEWAYS)) == 3
    all_runs = []
    all_flights = {}
    for seed, reverse_priority in [(1477, False), (1723, True)]:
        run, flights = measure(seed, reverse_priority)
        all_runs.append(run)
        all_flights[str(seed)] = flights
    same = sorted(set(all_runs[0]["stations"]) & set(all_runs[1]["stations"]), key=int)
    changes = [s for s in same if all_runs[0]["stations"][s]["outputSide"] !=
               all_runs[1]["stations"][s]["outputSide"]]
    input_counts = [len(run["firstWitness"]) for run in all_runs]
    bounds = [str(1 - Fraction(1, x)) for x in input_counts]
    extension = held_exchange()
    result = dict(gateways=list(GATEWAYS), changedOutputStations=list(map(int, changes)),
                  heldExchange=extension, suppliedCoherentComparison=phase_challenge(),
                  minWorstCaseProbabilityError=bounds, runs=all_runs)
    dest = HERE / "readings.json"
    serialized = json.dumps(result, indent=2) + "\n"
    raw = json.dumps(all_flights, separators=(",",":")).encode()
    archive = HERE / "tickets.json.gz"
    if options.write:
        dest.write_text(serialized)
        archive.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert dest.read_text() == serialized
        assert gzip.decompress(archive.read_bytes()) == raw
    for run in all_runs:
        print(run["seed"], run["grants"], run["pairedLegs"], run["inputOutputPairs"],
              Counter(len(x["inputSides"]) for x in run["stations"].values()),
              "Ada", [(v["source"], v["incomingSide"], v["outgoingSide"]) for v in run["adaWitness"]],
              "matched", run["matchedStation"], [(v["source"], v["incomingSide"], v["outgoingSide"])
                  for v in run["matchedWitness"]])
    print("changed", changes, "error bounds", bounds)
    for run in all_runs:
        x = run["longestCommonFullSuffix"]
        print("Matched whole suffix:", run["seed"], run["commonFullSuffixPairs"],
              None if x is None else (x["station"], x["legCount"], [p["source"] for p in x["firstArrivals"]]))
    for h, v in extension["firstEnrollments"].items():
        print("held Ada", h, v["commonPriorAdaGrants"], v["openingCredit"],
              [(p["source"],p["incomingSide"]) for p in v["witnesses"]])
    print("continued", len(extension["cumulativeWitnesses"]), extension["menus"][-1])


if __name__ == "__main__":
    main()

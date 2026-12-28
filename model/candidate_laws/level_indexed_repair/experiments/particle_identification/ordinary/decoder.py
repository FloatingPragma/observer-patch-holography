"""Predict the receiver's local books using just three physical registers."""

from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import measure


READ_CREDIT = ((18, 21, 21), (20, 20, 23), (15, 18, 18))
# Addresses are (home, lane). The two ends are lane 0, and the common relay
# is lane 1. The lateral neighbours are proven to pay every visit in this window.
DOORS = {651: (649, 650, 648), 650: (697, 651, 653), 697: (702, 699, 650)}
LATERAL = {651: (648, 649), 697: (699, 702)}


def predict(source, relay, receiver, relay_delta=0):
    hands = {651: source, 650: relay, 697: receiver}
    stock = dict.fromkeys(hands, 4)
    stock[650] += relay_delta
    read = []
    payer = []
    # Each cycle starts with the two lane-0 stations' opportunity. At the
    # receipt end of the second half, local incoming priority is ascending.
    for _ in range(9):
        for senders in ((651, 697), (650,)):
            arrivals = {v: [] for v in hands}
            for u in senders:
                count = min(3, stock[u] - 1)
                for _ in range(count):
                    side = hands[u]
                    if u == 697:
                        read.append(side)
                    v = DOORS[u][side]
                    if v in arrivals:
                        arrivals[v].append(u)
                    hands[u] = (side + 1) % 3
                    stock[u] -= 1
            if senders == (650,):
                for v, outside in LATERAL.items():
                    arrivals[v].extend(outside)
            for v, incoming in arrivals.items():
                stock[v] += len(incoming)
                if v == 697:
                    roster = sorted(DOORS[v])
                    for u in sorted(incoming):
                        read.append(3 + roster.index(u))
                        payer.append(u)
    return tuple(payer[i - 1] for i in (15, 23)), bytes(read).hex()


def prefix(words, credit):
    book = bytes.fromhex(words)
    end = [i + 1 for i, word in enumerate(book) if word >= 3][credit - 1]
    return book[:end].hex()


def analyze():
    held = json.loads((HERE / "records.json").read_text())
    templates = {}
    candidates = {}
    for relay, receiver in product(range(3), repeat=2):
        codes = []
        for source in range(3):
            expected, words = predict(source, relay, receiver)
            check = measure.take(10007, source, apparatus=(relay, receiver), trace=True)
            assert check["code"] == expected and check["books"]["697,0"] == words
            codes.append(expected)
            candidates[relay, receiver, source] = words
        templates[f"{relay},{receiver}"] = codes
    for seed, case in held["held"].items():
        mesh = measure.initial(int(seed), 22, False)
        ix = measure.collar(22, False)[1]
        pair = [int(mesh.hand[2 * ix[650] + 1]), int(mesh.hand[2 * ix[697]])]
        assert [list(predict(s, *pair)[0]) for s in range(3)] == case["codes"]
    assert templates["2,0"] == list(measure.EXPECTED)
    by_clock = {}
    for (relay, receiver, source), words in candidates.items():
        book = bytes.fromhex(words)
        payers = [sorted(DOORS[697])[word - 3] for word in book if word >= 3]
        observed_relay = 1 if payers[9] == 699 else (0 if payers[12] == 650 else 2)
        assert observed_relay == relay and book[0] == receiver
        inquiry = READ_CREDIT[observed_relay][book[0]]
        assert payers[inquiry - 1] == (699 if source == 2 else 650)
    for credit in (12, 13, 14, 22, 23):
        readings = defaultdict(list)
        for setting, words in candidates.items():
            readings[prefix(words, credit)].append(setting)
        by_clock[credit] = readings

    def gates(cases):
        return {case[:2] for case in cases}

    def settings(cases):
        return {case[2] for case in cases}

    assert any(len(gates(v)) > 1 for v in by_clock[12].values())
    assert len(by_clock[13]) == 9
    assert all(
        len(gates(v)) == 1 and settings(v) == {0, 1, 2} for v in by_clock[13].values()
    )
    assert any(2 in settings(v) and len(settings(v)) > 1 for v in by_clock[22].values())
    assert all(settings(v) in ({2}, {0}, {1}, {0, 1}) for v in by_clock[23].values())
    assert sum(len(v) for v in by_clock[23].values() if len(settings(v)) == 1) == 13
    natural = {}
    for seed, rows in held["calibration"].items():
        actual = rows[0]["actualOpeningHand"]
        book = rows[actual]["books"]["697,0"]
        seen = by_clock[23][prefix(book, 23)]
        assert settings(seen) == {actual}
        natural[seed] = dict(
            source=actual,
            apparatus=next(iter(gates(seen))),
            receiverCredit=23,
            payers=rows[actual]["code"],
        )

    def catalogue(credit):
        return {
            word: dict(apparatus=sorted(gates(v)), sourceSettings=sorted(settings(v)))
            for word, v in sorted(by_clock[credit].items())
        }

    return dict(
        nextCreditByRelayAndReceiver=READ_CREDIT,
        twoPayerTables=templates,
        atCredit13=catalogue(13),
        atCredit23=catalogue(23),
        unmodifiedOpenings=natural,
    )


if __name__ == "__main__":
    target = HERE / "decoder.json"
    data = json.dumps(analyze(), indent=2) + "\n"
    if sys.argv[1:] == ["--write"]:
        target.write_text(data)
    else:
        assert target.read_text() == data
    print(
        "All 192 held pairs and all 27 fully specified local receiver books verified."
    )

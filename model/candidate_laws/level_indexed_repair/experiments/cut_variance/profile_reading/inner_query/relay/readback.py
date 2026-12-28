"""Decode the two paid symbols using only home 0's first 160 query entries."""

import argparse
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[2]
sys.path.insert(0, str(CUT.parent / "source_cone_geometry/pulse_diamond"))
from read import after_source, book, incidence, load  # noqa: E402

MASKS = (0, 4, 8, 12)


def door_word(w):
    return bytes(v & 7 for v in w)


def learn(queries):
    lookup = {}
    for m in MASKS:
        local = book(queries["1501"][str(m)]["32"])
        word = door_word(local[0][:130])
        symbol = {2: 1, 5: 2}.get(local[19][29] & 7, 3)
        assert len(word) == 130 and symbol in (1, 2) and (word, symbol) not in lookup
        lookup[word, symbol] = m
    return lookup


def classify(local, lookup):
    if len(local) < 160:
        return None, None, "short stop"
    window = local[:160]
    reached = [
        (i, (w >> 3) & 3) for i, w in enumerate(window) if (w & 7) >= 3 and (w >> 3) & 3
    ]
    if not reached:
        return None, None, "no positive code"
    i, symbol = reached[0]
    assert all(w == symbol for _, w in reached)
    value = lookup.get((door_word(window[:130]), symbol)) if symbol in (1, 2) else None
    return value, i, "decoded" if value is not None else "unknown reading"


def paid_route(records, issued, received, local_receipt):
    # Trace each contributing payer's first receipt of the same positive
    # symbol. Only home 19 can originate either reserved bit.
    first = {}
    for h, entry, credit, op, t, payload in records:
        if op >= 3 and payload & 3:
            first.setdefault(h, (entry, t))
    chain = []
    current = local_receipt
    while True:
        h, entry, credit, op, ticket, code = current
        payer = ticket[0]
        outgoing = records[issued[ticket]]
        assert op >= 3 and outgoing[0] == payer and outgoing[5] == code
        chain.append((ticket, h, outgoing[1], outgoing[2], entry, credit))
        if payer == 19:
            break
        at, incoming = first[payer]
        assert at < outgoing[1]
        current = records[received[incoming]]
        assert current[5] & 3 == code & 3
    return list(reversed(chain))


def run():
    queries = load(HERE.parent / "questions.json.gz")
    tags = load(HERE / "native.json.gz")
    lookup = learn(queries)
    report = {}
    for label, arm in tags.items():
        seed, mask, mode = label.split("/")
        parent = CUT / "nested_sources" if seed == "1501" else CUT
        raw = load(parent / f"books-202-{seed}.json.gz")
        sites = {int(h): v for h, v in raw["sites"].items()}
        st = after_source(sites, book(raw["modes"]["location"]["runs"][mask]["words"]))
        ordinary = book(queries[seed][mask]["32"])
        measured = book(arm["words"])
        assert ordinary.keys() == measured.keys()
        assert all(
            bytes(w & ~24 for w in wr) == bytes(w & ~24 for w in ordinary[h])
            for h, wr in measured.items()
        )
        records, _, _, issued, received, _, _ = incidence(st, measured)
        local = measured[0]
        value, i, reason = classify(local, lookup)
        at0 = [r for r in records if r[0] == 0]
        stop = at0[159][1:3] if len(at0) >= 160 else None
        switched = arm["armed"]
        if switched:
            n = switched["freshEntries"]
            assert n >= 30 and len(measured[19]) >= n
            assert switched["entry"] == st[19]["debit"] + st[19]["credit"] + n
            assert switched["credit"] == st[19]["credit"] + sum(
                (w & 7) >= 3 for w in measured[19][:n]
            )
            assert not any((w >> 3) & 3 for w in measured[19][:n])
        emitted = None if not switched else {2: 1, 5: 2}.get(measured[19][29] & 7, 3)
        if emitted and mode == "swap" and emitted != 3:
            emitted = 3 - emitted
        if mode == "disabled":
            assert not any((w >> 3) & 3 for word in measured.values() for w in word)
        chain = [] if i is None else paid_route(records, issued, received, at0[i])
        if chain:
            assert emitted == at0[i][5] & 3 and chain[0][2] > switched["entry"]
        report[label] = {
            "symbol": at0[i][5] & 3 if i is not None else None,
            "firstReceiptRank": None if i is None else i + 1,
            "closedAt": stop,
            "prediction": value,
            "outcome": reason,
            "route": chain,
        }
    assert all(report[f"1501/{m}/on"]["prediction"] == m for m in MASKS)
    assert all(
        report[f"1501/{m}/disabled"]["outcome"] == "no positive code" for m in MASKS
    )
    assert [report[f"1501/{m}/swap"]["prediction"] for m in (8, 12)] == [12, 8]
    assert len(report) == 18
    assert all(tuple(report[f"1501/{m}/on"]["closedAt"]) == (3994, 1979) for m in MASKS)
    assert all(
        report[f"{seed}/{m}/on"]["outcome"] == "unknown reading"
        and report[f"{seed}/{m}/on"]["symbol"] is not None
        for seed in (1499, 1500)
        for m in MASKS
    )
    return report


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    dest = HERE / "receipts.json"
    if a.record:
        dest.write_text(data)
    else:
        assert data == dest.read_text()

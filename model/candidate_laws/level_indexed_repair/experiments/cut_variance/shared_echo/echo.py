"""Run a locally triggered and independently funded direct acknowledgment at 66."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent / "shared"
sys.path.insert(0, str(SHARED))
from relay import (  # noqa: E402
    NO,
    RELAY,
    YES,
    Settlement,
    advance_reserved,
    grants,
    np,
    observations,
    prepare,
    reserve,
    switches,
)  # noqa: E402

HOME, END = 45, 66


def cleared_source(root, setting, mode, perimeter):
    """Recreate the relay experiment; compare all perimeter words to the frozen study."""
    deposits = grants(setting, switches(root), "location")
    bank = reserve(root, deposits)
    advance_reserved(bank, deposits, limit=1)
    while bank.credit[RELAY] == root.credit[RELAY]:
        assert not bank.settled
        advance_reserved(bank, limit=1)
    word = next(w for w in observations(bank, root, RELAY) if w % 8 >= 3)
    origin = bank.priority[RELAY, word % 8 - 3]
    assert origin == 235
    if mode != "disabled":
        bank.mask[RELAY] |= YES if (origin == 151) != (mode == "inverted") else NO
    advance_reserved(bank)
    assert bank.settled
    assert {h: observations(bank, root, h).hex() for h in perimeter} == perimeter
    return bank


def events(bank, base, h):
    """Include original absolutes and ordinals of both ends of each selected transfer."""
    credit = int(base.credit[h])
    tx = base.sent[h].tolist()
    issued = {}
    rows = []
    for entry, w in enumerate(
        observations(bank, base, h), start=int(base.credit[h] + base.debit[h]) + 1
    ):
        op = w % 8
        if op < 3:
            peer = int(bank.near[h, op])
            tx[op] += 1
            t = [h, op, tx[op]]
            action = "send"
        else:
            credit += 1
            peer = int(bank.priority[h, op - 3])
            k = bank.near[peer].tolist().index(h)
            issued[peer] = issued.get(peer, int(base.sent[peer, k])) + 1
            t = [peer, k, issued[peer]]
            action = "receive"
        rows.append([entry, credit, action, peer, t, int(w >> 3)])
    return rows


def exposure(base, extra, held):
    bank = reserve(base, [HOME] + [END] * extra)
    advance_reserved(bank, [HOME], limit=1)
    while bank.credit[END] == base.credit[END]:
        assert not bank.settled
        advance_reserved(bank, limit=1)
    request = events(bank, base, END)
    assert len(request) == 1 and request[0][2:5] == ["receive", HOME, [HOME, 0, 639]]
    assert bank.hand[END] == 0 and bank.near[END].tolist() == [43, 95, 45]
    issue = events(bank, base, HOME)
    assert issue[0][0:2] == [held["entry"], held["credit"]]
    assert request[0][0:2] == [held["receipt"][2], held["receipt"][1]]
    assert held["word"] >> 3 == request[0][5]
    advance_reserved(bank, [END] * extra, limit=1)
    first = [e for e in events(bank, base, END) if e[2] == "send"]
    assert [e[3] for e in first] == [43, 95, 45][: 1 + extra]
    # Entries after this cut distinguish immediate and later causal responses.
    end_first_batch = {h: int(bank.credit[h] + bank.debit[h]) for h in (HOME, END)}
    advance_reserved(bank)
    assert bank.settled and bank.stock[-1] - base.stock[-1] == 1 + extra
    return dict(
        gateReceipt=request[0],
        firstResponse=first,
        firstCut=end_first_batch,
        home=events(bank, base, HOME),
        end=events(bank, base, END),
        sinkAdmissions=1 + extra,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled")
    old = json.loads(gzip.decompress((SHARED / "relay-books.json.gz").read_bytes()))
    summary = json.loads((SHARED / "relay.json").read_bytes())
    graph = prepare(202, seed=1500, stock=4, reverse_priority=True)
    root = Settlement(replace(graph, mask=graph.mask & np.uint8(7))).advance()
    arms = {}
    bounds = json.loads((SHARED / "readings.json").read_bytes())["202/1500"][
        "location"
    ][8]
    perimeter = bounds["insideHomes"] + bounds["outsideHomes"]
    for mode, settings in old.items():
        for setting in (2, 11):
            prior = {h: settings[setting].get(str(h), "") for h in perimeter}
            base = cleared_source(root, setting, mode, prior)
            target = summary[mode]["arms"][setting]["nextProbe"]
            arms[f"{mode}/{setting}"] = {
                str(extra): exposure(base, extra, target) for extra in (0, 1, 2)
            }
    data = json.dumps(arms, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if args.record:
        p.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert gzip.decompress(p.read_bytes()) == data
    print(
        "18 exposures; six replayed perimeter preparations and six original held contacts"
    )


if __name__ == "__main__":
    main()

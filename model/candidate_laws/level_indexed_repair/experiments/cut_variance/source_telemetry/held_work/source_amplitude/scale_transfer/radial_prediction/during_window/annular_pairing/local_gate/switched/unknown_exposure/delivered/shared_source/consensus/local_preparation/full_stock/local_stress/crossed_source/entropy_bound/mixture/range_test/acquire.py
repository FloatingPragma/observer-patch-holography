"""Reinstall 45's eighth direct request at the annular cut surveyed by 229."""

from argparse import ArgumentParser
from collections import Counter
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


def study(law):
    cut = law / "experiments/cut_variance"
    survey = Path(__file__).resolve().parents[1] / "relay.py"
    relay = run_path(str(survey))
    setup, rig = relay["mount"], relay["rig"]
    sys.path.insert(0, str(law))
    from engine import FIELDS, View, native

    return cut, relay, setup, rig, FIELDS, View, native


def origin(bank, h):
    return dict(
        credit=int(bank.credit[h]),
        version=int(bank.credit[h] + bank.debit[h]),
        near=bank.near[h].tolist(),
        priority=bank.priority[h].tolist(),
        sent=bank.sent[h].tolist(),
        peerSent={
            int(v): int(bank.sent[v, bank.near[v].tolist().index(h)])
            for v in bank.priority[h]
        },
    )


def events(bank, start, h):
    # All named tickets include their original sender, their door and its local ordinal.
    credit = int(start.credit[h])
    out = start.sent[h].astype(int).tolist()
    incoming = {}
    first = int(start.credit[h] + start.debit[h])
    records = []
    for version, byte in enumerate(bank.words(h)[first:], first + 1):
        op = int(byte) & 7
        if op < 3:
            peer = int(bank.near[h, op])
            out[op] += 1
            direction, who, port, n = "send", h, op, out[op]
        else:
            credit += 1
            peer = int(bank.priority[h, op - 3])
            k = start.near[peer].tolist().index(h)
            incoming[peer] = incoming.get(peer, int(start.sent[peer, k])) + 1
            direction, who, port, n = "receive", peer, k, incoming[peer]
        records.append(
            [version, credit, direction, peer, [who, port, n], int(byte) >> 3]
        )
    return records


def run_probe(start, funded, amount, tools, *, rank=8):
    _, _, setup, rig, fields, view_class, native = tools
    grants = {26: 11, 144: 10} if amount else {}
    extras = Counter(grants)
    if funded:
        extras[66] += 3
    bank = setup["radial"]["reserve"](start, extras)
    own = int(start.near[45].tolist().index(66))
    enrollment = [45, own, int(start.sent[45, own]) + rank]
    # All original standing funds are parked. The mobile account exposes the resident
    # one plus only fresh probe units to the same ordinary native half-service.
    # Each service changes the original clock, door and paid journal in place.
    mobile = np.ones_like(bank.stock)
    mobile[bank.a.sink] = 0
    parked = bank.stock.copy() - mobile

    def admit(grants):
        if grants:
            rig["take"](bank, grants, limit=0)
            for h, n in grants.items():
                mobile[h] += n

    def advance(limit):
        view = view_class(
            *(
                mobile.ctypes.data if k == "stock" else getattr(bank, k).ctypes.data
                for k in fields
            )
        )
        rc = native().advance(
            ctypes.byref(view),
            bank.a.sink,
            bank.a.bea,
            bank.front.shape[1],
            False,
            limit,
        )
        if rc:
            raise RuntimeError(f"Native service returned {rc}")
        bank.stock[:] = mobile + parked

    first = rig["point"](bank)
    admit(grants)
    gate = None
    while not bank.settled:
        advance(1)
        replies = events(bank, start, 66)
        if any(e[2] == "receive" and e[4] == enrollment for e in replies):
            gate = [int(bank.credit[66]), int(bank.credit[66] + bank.debit[66])]
            break
    if funded and gate:
        admit({66: 3})
    advance(-1)
    assert bank.settled and all(mobile[bank.a.active] == 1)
    in_sink = int(mobile[bank.a.sink])
    assert in_sink == sum(grants.values()) + int(bool(funded and gate)) * 3
    assert np.array_equal(bank.stock[:-1], start.stock[:-1])
    ledgers = {h: events(bank, start, h) for h in (45, 66)}
    caller, receiver = ledgers[45], ledgers[66]
    request = [x for x in caller if x[2] == "send" and x[4] == enrollment]
    trigger = [x for x in receiver if x[2] == "receive" and x[4] == enrollment]
    assert len(request) == len(trigger) == int(gate is not None)
    direct = None
    if trigger:
        assert request[0][4:] == trigger[0][4:]
        answers = [
            x for x in receiver if x[0] > trigger[0][0] and x[2:4] == ["send", 45]
        ]
        if answers:
            answer = answers[0]
            (reply,) = [x for x in caller if x[2] == "receive" and x[4:] == answer[4:]]
            assert reply[0] > request[0][0]
            direct = dict(
                requestTicket=request[0][4],
                replyTicket=answer[4],
                caller=[request[0][1], reply[1]],
                responder=[trigger[0][1], answer[1]],
                elapsed=reply[1] - request[0][1],
                turnaround=answer[1] - trigger[0][1],
            )
    fresh = rig["since"](bank, first)
    # A replay can recover all bilateral events from the frozen pre-cut and words.
    return dict(
        grants=grants,
        threeAt66=bool(funded and gate),
        gate=gate,
        requestedTicket=enrollment,
        issuedRequests=sum(x[2:4] == ["send", 66] for x in caller),
        direct=direct,
        firstPort=own,
        totalNewEntries=sum(len(bytes.fromhex(x)) for x in fresh.values()),
        absorbed=in_sink,
        words=fresh,
    )


def acquire(law):
    tools = study(law)
    cut, relay, setup, rig, *_ = tools
    prior = json.loads(
        (cut / "entropy_volume/clock_decision/return_probe/returns.json").read_text()
    )["1500"]
    radial = setup["radial"]
    old = radial["Settlement"](
        radial["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    regions = next(c for c in rig["cases"]() if c[0] == "1500/0/annulus")[2][8][0]
    with gzip.open(relay["SURVEY"] / "books.json.gz", "rt") as stream:
        archive = json.load(stream)
    result = {}
    for arm, placement, source, _, _, _, _, sites in setup["prefix"][
        "prepared_frames"
    ]():
        if arm != "annulus" or placement not in (10, 11):
            continue
        root = radial["settle"](
            old,
            [
                pair[(placement >> i) & 1]
                for i, pair in enumerate(radial["switches"](old))
            ],
        )
        trial = radial["reserve"](source, {229: 288})
        pre = rig["point"](trial)
        for j in range(2):
            start = relay["fund"](trial, {229: 144})
            setup["move"](trial, {229: 144}, ring=regions)
            assert (
                rig["since"](trial, start)
                == archive[f"1500/{placement}/annulus"]["calls"]["229/open"][j]
            )
        extras = {
            h: relay["receipts"](trial, h, pre, set(sites[h]["near"]) & regions, sites)
            for h in (51, 93, 103, 105, 153)
        }
        assert {h: v for h, v in extras.items() if v} == {
            153 if placement == 10 else 105: 1
        }
        arms = {}
        for name, base in (
            ("original", root),
            ("before229", source),
            ("after96", trial),
        ):
            arms[name] = {
                "parkedActive": int((base.stock[base.a.active] - 1).sum()),
                "endpointFlags": [int(base.mask[h]) for h in (45, 66)],
                "origins": {h: origin(base, h) for h in (45, 66)},
            }
            for mode, funded, amount in (
                ("silent", False, False),
                ("ordinary", False, True),
                ("immediate", True, True),
            ):
                out = run_probe(base, funded, amount, tools)
                if name == "original" and amount:
                    expected = prior[str(placement)]["funded" if funded else "passive"][
                        "8"
                    ]["direct"]
                    assert (
                        out["direct"]["caller"] == expected["caller"]
                        and out["direct"]["responder"] == expected["responder"]
                    )
                if mode == "silent":
                    assert not out["words"] and out["direct"] is None
                arms[name][mode] = out
        result[str(placement)] = dict(markerCounts=extras, stages=arms)
        if len(result) == 2:
            break
    return result


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("law", nargs="?", type=Path)
    ap.add_argument("--record", action="store_true")
    a = ap.parse_args()
    if not __debug__:
        ap.error("Enable assertions")
    law = a.law or next(
        p for p in Path(__file__).resolve().parents if p.name == "level_indexed_repair"
    )
    data = json.dumps(
        acquire(law.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    path = Path(__file__).with_name("range-books.json.gz")
    if a.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Verified the eighth exchange on three cuts in twelve probe arms and six zero-dose controls.")

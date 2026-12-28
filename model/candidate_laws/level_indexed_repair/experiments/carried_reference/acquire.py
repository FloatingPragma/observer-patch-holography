"""Replay the two source histories with physical 136 or 0 in the named clock slot."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path[:0] = [
    str(LAW / "experiments/matter_clock"),
    str(LAW / "observer_trials"),
    str(LAW),
]
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402
from reacquire import books, snapshot  # noqa: E402
from turn import BOOKS, digest  # noqa: E402

PAYERS = (49, 51, 103)
DATES = (1740, 1741, 1742)
SOURCES = (136, 0)


def placement(base, source, receiver):
    # This involution preserves each physical triangle address and lane.
    perm = np.arange(base.sink + 1, dtype=np.int32)
    names = base.names.copy()
    if source:
        perm[[0, 1, source, source + 1]] = [source, source + 1, 0, 1]
        names[0], names[source // 2] = names[source // 2], names[0]
    priority = base.priority[perm]
    mesh = replace(
        base,
        names=names,
        near=perm[base.near[perm]],
        priority=np.where(priority < 0, -1, perm[priority]),
        active=base.active[perm],
        hand=base.hand[perm],
        stock=base.stock[perm],
        mask=base.mask[perm],
        sources=perm[base.sources].tolist(),
        bea=int(perm[receiver]),
    )
    assert mesh.address(0) == base.address(source)
    assert mesh.address(mesh.bea) == base.address(receiver)
    return mesh, perm


def physical_books(bank, perm, start):
    raw = books(bank, start)
    for row in raw.values():
        row["near"] = [int(perm[x]) for x in row["near"]]
        row["priority"] = [int(perm[x]) if x >= 0 else -1 for x in row["priority"]]
    return {str(perm[int(k)]): row for k, row in raw.items()}


def events(bank, u):
    """Unpack role-own entries at the actual host, never reading another site's clock."""
    return list(bank.journal(u))


def trace_source(bank, mesh, perm, source):
    home = 0
    result = []
    for e in events(bank, home):
        cr = e["clock"]["credit"]
        if source == 136 and e["kind"] == "debit" and 1697 <= cr <= 1702:
            door, ordinal = e["contact"][1:]
            result.append(
                dict(
                    credit=cr,
                    entry=e["version"],
                    side=door,
                    ordinal=ordinal,
                    peer=int(perm[mesh.near[home, door]]),
                )
            )
    return result


def extract(bank, mesh, perm, trial, source, sender):
    # Collect the frontier at the time of the sender's last receipt, plus
    # the local debit it used to pay 72. Sender has kept the frontier by
    # max since this latest receipt. Source and observer are distinct.
    owner = mesh.bea
    by_credit = {}
    result = []
    for e in events(bank, owner):
        date = e["clock"]["credit"]
        if e["kind"] == "credit":
            by_credit[date] = (e["version"], e["latestForeignCredit"])
        if e["kind"] != "debit" or e["peer"] != mesh.address(int(perm[72])):
            continue
        _, side, ordinal = e["contact"]
        if (sender, side, ordinal) not in trial:
            continue
        _, at, entry = trial[sender, side, ordinal]
        stamp_entry, mark = by_credit[date]
        result.append(
            dict(
                at72=at,
                entry72=entry,
                payer=sender,
                side=side,
                ordinal=ordinal,
                payerCredit=date,
                payerEntry=e["version"],
                lastPayerReceiptEntry=stamp_entry,
                report=mark,
            )
        )
    echo = None
    if sender == 49:
        # The first source report at 72 is bracketed by this immediate
        # return on the same door. Receiver 49 has just sent its current max.
        echo_entry, echo_mark = by_credit[1811]
        assert echo_entry == 3624
        echo = dict(site=49, credit=1811, entry=echo_entry, retained=echo_mark)
    return result, echo


def incoming(record, name):
    rows = [record["prefix"]["72"], record[name]["72"]]
    matches = {}
    for r in rows:
        pos, cr = r["credit"] + r["debit"], r["credit"]
        for b in bytes.fromhex(r["words"]):
            pos += 1
            code = b & 7
            if code < 3:
                continue
            cr += 1
            if cr not in DATES:
                continue
            source = r["priority"][code - 3]
            part = record["prefix"] if r is rows[0] else record[name]
            s = part[str(source)]
            side = s["near"].index(72)
            # Ordinals are per directed contact. Count arrivals from the
            # same sender in the current local acquisition prefix.
            offset = sum(
                (x & 7) == code
                for x in bytes.fromhex(r["words"])[: pos - r["debit"] - r["credit"]]
            )
            key = (source, side, s["sent"][side] + offset)
            matches[key] = (72, cr, pos)
    assert len(matches) == 3
    return matches


def one(base, source, sender, previous):
    mesh, perm = placement(base, source, sender)
    root = Settlement(mesh).advance()
    shell = perm[[3, 5, 7, 9, 11, 1]].tolist()
    launch, gate = int(perm[0]), int(perm[72])
    bank = reserve(root, shell + [launch] * 15 + [gate])
    del root
    advance_reserved(bank, shell)
    for _ in range(14):
        advance_reserved(bank, [launch])
    start = snapshot(bank)
    advance_reserved(bank, [launch], limit=1)
    while bank.sent[gate, 2] < 581:
        assert not bank.settled
        advance_reserved(bank, limit=1)
    assert physical_books(bank, perm, start) == previous["prefix"]
    mid = snapshot(bank)
    result = {}
    for name in ("withheld", "localGrant"):
        arm = reserve(bank, []) if name == "withheld" else bank
        advance_reserved(arm, [] if name == "withheld" else [gate])
        assert arm.settled and np.all(arm.stock[mesh.active] == 1)
        comparable = physical_books(arm, perm, mid)
        assert comparable == previous[name]
        marks, echo = extract(arm, mesh, perm, incoming(previous, name), source, sender)
        result[name] = dict(
            source=source,
            payer=sender,
            contacts=marks,
            echo=echo,
            sourceDoors=trace_source(arm, mesh, perm, source),
            originalBooksSHA256=digest(comparable),
        )
    return result


def run():
    previous = json.loads(gzip.decompress(BOOKS.read_bytes()))
    base = prepare(level=202, stock=4, placement=1, reverse_priority=True, seed=1499)
    result = {
        str(source): {
            str(sender): one(base, source, sender, previous) for sender in PAYERS
        }
        for source in SOURCES
    }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "reports.json"
    if args.record:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(path.read_text())
    for source, pairs in result.items():
        for name in ("withheld", "localGrant"):
            print(
                source,
                name,
                sorted(
                    (e["at72"], e["report"])
                    for p in pairs.values()
                    for e in p[name]["contacts"]
                ),
            )

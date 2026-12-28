"""Send observer 34's selected receipt to 72 on the same native return."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import acquire, version, digest
from patch_probe import MARK, TURN
from engine import Settlement, prepare
from continuation import reserve, advance_reserved
from reacquire import books, snapshot

BIT = 16
DROP_FIFTH = bytes(n & 127 for n in range(256))


def muted_opening():
    mesh = prepare(
        202, placement=1, seed=1499, stock=4, reverse_priority=True, mute_fifth=True
    )
    root = Settlement(mesh).advance()
    report = json.loads(
        (HERE.parents[3] / "observer_trials/data/muted-readings.json").read_bytes()
    )
    assert root.fingerprint() == report["mutedOpening"]
    shell = [int(v) for u in (0, 2) for v in mesh.near[u]]
    bank = reserve(root, shell + [0] * 15)
    advance_reserved(bank, shell)
    for _ in range(14):
        advance_reserved(bank, [0])
    snap = snapshot(bank)
    advance_reserved(bank, [0], limit=1)
    while bank.sent[MARK[:2]] < MARK[2]:
        assert not bank.settled
        advance_reserved(bank, limit=1)
    archived = json.loads(gzip.decompress(TURN.read_bytes()))["prefix"]
    prefix = books(bank, snap)
    assert set(archived) == set(prefix)
    for u, row in prefix.items():
        expected = dict(
            archived[u],
            words=bytes.fromhex(archived[u]["words"]).translate(DROP_FIFTH).hex(),
        )
        assert row == expected
    assert not (bank.mask & BIT).any()
    return bank


def trial(opening, start, gate, target, raw):
    fired = {}

    def gate_reader(bank):
        if fired or version(bank, 34) < 3872:
            return
        recent = bank.words(34)[3871:]
        op = int(recent[0]) % 8
        assert op >= 3 and all(int(w) % 8 >= 3 for w in recent)
        credit = int(bank.credit[34]) - len(recent) + 1
        assert credit == 1935
        payer = int(bank.priority[34, op - 3])
        assert not int(bank.mask[34]) & BIT
        if payer == target:
            bank.mask[34] |= BIT
        fired.update(
            readerEntry=3872,
            readerCredit=credit,
            payer=payer,
            thresholdAfterEntry=version(bank, 34),
            emitted=payer == target,
        )

    row = acquire(opening, start, gate, 3483, after_batch=gate_reader)
    assert fired and fired["payer"] in (53, 57)
    assert set(raw) == set(row["books"])
    checked = 0
    words = {}
    for u, old in raw.items():
        old_bytes = bytes.fromhex(old)
        delivered = bytes.fromhex(row["books"][u]["words"])
        assert delivered.translate(DROP_FIFTH) == old_bytes.translate(DROP_FIFTH)
        checked += len(old_bytes)
        words[u] = delivered.hex()
    selected = []
    for p in row["receipts"][72]:
        if p["ticket"][0:2] != [51, 2] or p["ticket"][2] not in (582, 583, 584):
            continue
        index = p["ticket"][2] - 582
        side = p["ticket"][1]
        section = row["books"]["51"]
        prior = section["debit"] + section["credit"]
        selected_entry = (3484, 3490, 3496)[index]
        encoded = bytes.fromhex(section["words"])[selected_entry - prior - 1]
        assert encoded % 8 == side and encoded // 8 == p["word"] // 8
        sent = bytes.fromhex(section["words"])[: selected_entry - prior]
        assert (
            section["sent"][side] + sum(w % 8 == side for w in sent) == p["ticket"][2]
        )
        selected.append(
            dict(
                issueEntry=selected_entry,
                receiptEntry=p["entry"],
                ticket=p["ticket"],
                transmittedMask=encoded // 8,
                receivedMask=p["word"] // 8,
                marks=p["marks"],
            )
        )
    assert [bool(p["receivedMask"] & BIT) for p in selected] == [
        False,
        False,
        fired["emitted"],
    ]
    assert [p["receiptEntry"] for p in selected] == [3491, 3497, 3503]
    return dict(
        gate=gate,
        reportWhenPayer=target,
        event=fired,
        returns=selected,
        paidWordsChecked=checked,
        firstReceivedTag={
            u: next((p for p in packets if (p["word"] // 8) & BIT), None)
            for u, packets in row["receipts"].items()
        },
        paidWordDigest=digest(words),
    )


def run():
    usual = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    untagged = {row["gate"]: row["words"] for row in usual["cases"]}
    opening = muted_opening()
    start = snapshot(opening)
    return [
        trial(opening, start, gate, target, untagged[gate])
        for gate in (3483, "cleared")
        for target in (53, 57, None)
    ]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    result = run()
    path = HERE / "reporter.json"
    data = json.dumps(result, indent=2) + "\n"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    for row in result:
        print(
            row["gate"],
            row["reportWhenPayer"],
            [r["receivedMask"] for r in row["returns"]],
        )

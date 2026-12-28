"""Ask whether a missing distinction can be delivered by an existing boundary payment."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from acquire import Settlement, grants, prepare, release_probe, switches  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402
from measure import SETTINGS, classes, common, parity_reading, side_words  # noqa: E402

RELAY, WITNESS = 188, 235
YES, NO = 8, 16


def observations(bank, root, who):
    start = int(root.debit[who] + root.credit[who])
    return bank.words(who)[start:].tobytes()


def held_probe(bank, root, projected):
    home = 45
    words = bytes.fromhex(projected[str(home)])
    issued = [w & 7 for w in words if (w & 7) < 3]
    side = (int(root.hand[home]) + len(issued)) % 3
    peer = int(root.near[home, side])
    ordinal = int(root.sent[home, side]) + issued.count(side) + 1
    credit = int(root.credit[home]) + len(words) - len(issued)
    peer_words = bytes.fromhex(projected.get(str(peer), ""))
    received_at = int(root.credit[peer]) + sum((w & 7) >= 3 for w in peer_words) + 1
    actual = release_probe(bank, home)
    assert (actual["payee"], actual["side"], actual["ordinal"], actual["credit"]) == (
        peer,
        side,
        ordinal,
        credit,
    )
    assert actual["receipt"][:2] == [peer, received_at]
    return actual


def report(root, deposits, mode, expected, perimeter, probe):
    bank = reserve(root, deposits)
    advance_reserved(bank, deposits, limit=1)
    while bank.credit[RELAY] == root.credit[RELAY]:
        if bank.settled:
            raise AssertionError("Reporter received no trigger")
        advance_reserved(bank, limit=1)
    word = next(w for w in observations(bank, root, RELAY) if (w & 7) >= 3)
    trigger = int(bank.priority[RELAY, (word & 7) - 3])
    assert not np.any(bank.mask & (YES | NO))
    if mode != "disabled":
        bank.mask[RELAY] |= YES if (trigger == 151) != (mode == "inverted") else NO
    advance_reserved(bank)
    assert bank.settled
    changed = np.flatnonzero((bank.credit + bank.debit) != (root.credit + root.debit))
    assert {str(h) for h in changed} == set(expected)
    for h in changed:
        a = np.frombuffer(observations(bank, root, h), dtype=np.uint8)
        b = np.frombuffer(bytes.fromhex(expected[str(h)]), dtype=np.uint8)
        # Remove only the two reserved label bits. Both other masks and local order survive.
        assert np.array_equal(a & 63, b & 63)
    outgoing = []
    incoming = []
    side = root.near[RELAY].tolist().index(WITNESS)
    slot = root.priority[WITNESS].tolist().index(RELAY)
    first_ordinal = int(root.sent[RELAY, side]) + 1
    for who, opcode, ledger in [(RELAY, side, outgoing), (WITNESS, slot + 3, incoming)]:
        credit = int(root.credit[who])
        for w in observations(bank, root, who):
            if (w & 7) >= 3:
                credit += 1
            if (w & 7) == opcode:
                ledger.append([first_ordinal + len(ledger), credit, w >> 3])
    assert outgoing and [(v[0], v[2]) for v in outgoing] == [
        (v[0], v[2]) for v in incoming
    ]
    return {h: observations(bank, root, h) for h in perimeter}, dict(
        source=trigger,
        triggerCredit=int(root.credit[RELAY]) + 1,
        side=side,
        outgoing=outgoing,
        incoming=incoming,
        participantCount=len(changed),
        nextProbe=held_probe(bank, root, expected) if probe else None,
    )


def acquire():
    old = json.loads(
        gzip.decompress((HERE.parent / "books-202-1500.json.gz").read_bytes())
    )
    opening = prepare(202, seed=1500, stock=4, reverse_priority=True)
    root = Settlement(replace(opening, mask=opening.mask & np.uint8(7))).advance()
    for home, meta in old["sites"].items():
        h = int(home)
        assert (int(root.credit[h]), int(root.debit[h]), int(root.hand[h])) == (
            meta["credit"],
            meta["debit"],
            meta["hand"],
        )
    regional = json.loads((HERE / "readings.json").read_text())["202/1500"]["location"]
    coarse = regional[8]["common"]["classes"]
    fine = regional[7]["common"]["classes"]
    labels = {i: min(g) for g in coarse for i in g}
    cut = regional[8]
    perimeter = cut["insideHomes"] + cut["outsideHomes"]
    result, raw_books = {}, {}
    for mode in ("truthful", "inverted", "disabled"):
        arms, books = [], []
        for mask in SETTINGS:
            book, event = report(
                root,
                grants(mask, switches(root), "location"),
                mode,
                old["modes"]["location"]["runs"][str(mask)]["words"],
                perimeter,
                mask in (2, 11),
            )
            books.append(book)
            assert (event["source"] == 151) == (mask in (1, 5))
            read = event["incoming"][0][2] & (YES | NO)
            expected = (
                0
                if mode == "disabled"
                else YES
                if ((mask in (1, 5)) != (mode == "inverted"))
                else NO
            )
            assert read == expected
            arms.append(event)
        joined = classes(
            [(labels[i], v["incoming"][0][2] & (YES | NO)) for i, v in enumerate(arms)]
        )
        assert joined == (coarse if mode == "disabled" else fine)
        stripped = [
            {h: bytes(w & 63 for w in words) for h, words in book.items()}
            for book in books
        ]
        left = side_words(stripped, cut["insideHomes"])
        right = side_words(stripped, cut["outsideHomes"])
        assert (left, right) == (cut["insideClasses"], cut["outsideClasses"])
        raw_books[mode] = [
            {str(h): w.hex() for h, w in book.items() if w} for book in books
        ]
        all_common = common(
            side_words(books, cut["insideHomes"]),
            side_words(books, cut["outsideHomes"]),
        )
        assert all(any(set(g) <= set(j) for j in joined) for g in all_common)
        result[mode] = dict(
            arms=arms,
            augmented=parity_reading(joined),
            fullCompact=parity_reading(all_common),
        )
    return result, raw_books


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    result, books = acquire()
    raw = json.dumps(result, sort_keys=True, indent=2) + "\n"
    packed = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    receipt = HERE / "relay-books.json.gz"
    path = HERE / "relay.json"
    if args.record:
        path.write_text(raw)
        receipt.write_bytes(gzip.compress(packed, mtime=0))
    else:
        assert raw == path.read_text()
        assert gzip.decompress(receipt.read_bytes()) == packed
    print(
        "Verified direct local report, unchanged projected histories and entropy partitions for 48 native clearings."
    )

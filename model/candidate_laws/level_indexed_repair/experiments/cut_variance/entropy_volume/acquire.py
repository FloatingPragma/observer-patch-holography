"""Replay the one-label detector on the sixteen original four-deposit settings."""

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
    WITNESS,
    YES,
    Settlement,
    advance_reserved,
    grants,
    np,
    observations,
    prepare,
    reserve,
    switches,
)
from relay_check import ticket  # noqa: E402


def load_books(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire():
    previous = load_books(SHARED / "relay-books.json.gz")["truthful"]
    source = load_books(HERE.parent / "books-202-1500.json.gz")
    region = json.loads((SHARED / "readings.json").read_bytes())["202/1500"][
        "location"
    ][8]
    perimeter = region["insideHomes"] + region["outsideHomes"]
    metadata = {int(h): site for h, site in source["sites"].items()}
    opening = prepare(202, seed=1500, stock=4, reverse_priority=True)
    root = Settlement(replace(opening, mask=opening.mask & np.uint8(7))).advance()
    pairs = switches(root)
    entries = []
    for setting, forecast in enumerate(previous):
        deposits = grants(setting, pairs, "location")
        bank = reserve(root, deposits)
        advance_reserved(bank, deposits, limit=1)
        while bank.credit[RELAY] == root.credit[RELAY]:
            assert not bank.settled
            advance_reserved(bank, limit=1)
        first = next(w for w in observations(bank, root, RELAY) if w % 8 >= 3)
        payer = int(bank.priority[RELAY, first % 8 - 3])
        assert payer in (151, 235)
        if payer == 151:
            bank.mask[RELAY] |= YES
        advance_reserved(bank)
        assert bank.settled and not np.any(bank.mask & NO)
        baseline = source["modes"]["location"]["runs"][str(setting)]["words"]
        changed = np.flatnonzero(
            (bank.credit + bank.debit) != (root.credit + root.debit)
        )
        assert {str(h) for h in changed} == set(baseline)
        for h in changed:
            actual = observations(bank, root, h)
            assert bytes(w & 63 for w in actual) == bytes(
                w & 63 for w in bytes.fromhex(baseline[str(h)])
            )
        books = {h: observations(bank, root, h) for h in perimeter}
        for h, words in books.items():
            assert words == bytes(
                w & 127 for w in bytes.fromhex(forecast.get(str(h), ""))
            )
        outbound, inbound, bit = ticket(books, metadata, RELAY, WITNESS, 627)
        assert (outbound, inbound) == (1876, 1862)
        assert bit == (YES if payer == 151 else 0)
        entries.append(
            dict(
                setting=setting,
                payer=payer,
                triggerCredit=int(root.credit[RELAY]) + 1,
                issueCredit=outbound,
                receiptCredit=inbound,
                receivedLabel=bit,
                words={str(h): words.hex() for h, words in books.items() if words},
            )
        )
    return entries


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "one-label.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Verified 16 new clearings, every projected paid word and every monitored boundary word."
    )

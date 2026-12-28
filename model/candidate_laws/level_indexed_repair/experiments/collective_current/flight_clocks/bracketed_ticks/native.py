"""Check the full native journal and what each witness actually received."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[2] / "four_body_field")]
from patch_probe import common_cut
from read import data
from engine import prepare, Settlement
from continuation import reserve, advance_reserved
from reacquire import books, snapshot


def watch(opening, admissions, observer, *, delayed=None):
    bank = reserve(opening, admissions)
    start = snapshot(bank)
    initial = [u for u in admissions if u != delayed]
    advance_reserved(bank, initial, limit=0)
    monitor = [int(v) for v in bank.priority[observer] if int(v) >= 0]
    carried = []
    while not bank.settled:
        if delayed is not None:
            version = int(bank.credit[delayed] + bank.debit[delayed])
            if version == 3483:
                assert delayed == 51 and int(bank.credit[delayed]) == 1740
                advance_reserved(bank, [delayed], limit=0)
                delayed = None
        old_version = int(bank.credit[observer] + bank.debit[observer])
        packets = {
            u: dict(marks=bank.known[u].tolist(), pages=bank.page[u].tolist())
            for u in monitor
        }
        advance_reserved(bank, limit=1)
        for w in bank.words(observer)[old_version:]:
            op = int(w) & 7
            if op >= 3:
                u = int(bank.priority[observer, op - 3])
                carried.append(dict(payer=u, word=int(w), **packets[u]))
    assert delayed is None
    return bank, carried, books(bank, start)


def digest(x):
    return sha256(
        json.dumps(x, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def compare(opening, observer, dark, joint, end_credit):
    cut = int(opening.credit[observer])
    qualifying = end_credit - cut
    journals = []
    deliveries = []
    ends = []
    for bank, packets, _ in (dark, joint):
        # Compare all expanded pages, identities and clock entries, including
        # the common opening before the monitored experiment starts.
        pages = list(bank.journal(observer))
        end = next(
            i
            for i, p in enumerate(pages)
            if p["kind"] == "credit" and p["clock"]["credit"] == end_credit
        )
        journals.append(pages[: end + 1])
        deliveries.append(packets[:qualifying])
        ends.append(
            dict(
                finalCredit=int(bank.credit[observer]),
                finalJournalLength=len(pages),
                fullJournalHash=digest(pages),
            )
        )
    return dict(
        owner=observer,
        openingCredit=cut,
        lastTestedCredit=end_credit,
        viewThroughEntry=journals[0][-1]["version"],
        expandedBooksMatch=journals[0] == journals[1],
        bookHashes=list(map(digest, journals)),
        receivedPagesAndMarksMatch=deliveries[0] == deliveries[1],
        receivedDark=deliveries[0],
        receivedJoint=deliveries[1],
        final=ends,
    )


def run():
    f = data(HERE.parent / "held-forecast.json.gz")
    flights = data(HERE.parent / "held-flights.json.gz")
    opening = Settlement(
        prepare(0, seed=2713, stock=4, placement=1, reverse_priority=True)
    ).advance()
    whole = []
    for donor, observer, end in [(19, 11, 100), (10, 11, 100), (29, 5, 103)]:
        dark = watch(opening, [0, 1, 8], observer)
        joint = watch(opening, [0, 1, 8, donor], observer)
        expected = next(s for s in flights["scans"] if s["source"] == donor)
        for a, words in ((dark, f["reference"]), (joint, expected["joint"])):
            assert {u: b["words"] for u, b in a[2].items()} == words
        whole.append(dict(donor=donor, **compare(opening, observer, dark, joint, end)))
    patch = data(HERE.parents[2] / "flight_detection/books.json.gz")
    cut = common_cut(patch)
    dark = watch(cut, [72], 0)
    joint = watch(cut, [72, 51], 0, delayed=51)
    assert dark[2] == patch["arms"]["reference-shut"]["local"]
    assert joint[2] == patch["arms"]["reference-51"]["local"]
    return dict(whole=whole, bounded=compare(cut, 0, dark, joint, 1956))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    out = run()
    raw = json.dumps(out, indent=2) + "\n"
    path = HERE / "native.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        [
            (x["owner"], x["expandedBooksMatch"], x["receivedPagesAndMarksMatch"])
            for x in out["whole"] + [out["bounded"]]
        ]
    )

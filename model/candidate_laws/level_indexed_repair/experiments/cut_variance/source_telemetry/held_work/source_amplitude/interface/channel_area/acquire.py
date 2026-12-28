"""Send an enrolled prefix word as paid three-door turns, one turn per digit."""

import argparse
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "parity_report"))
from acquire_reports import (
    A,
    B,
    CUT,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
    transfers_at,
    tree,
)


def local_counts(bank, start):
    counts = {}
    for region, root in ((A, 15), (B, 30)):
        children, order = tree(bank.near, region, root)
        for h in order:
            count = 0
            if h in (0, 2, 4, 6):
                prefix = bank.words(h)[: start[h]] & 7
                count = len(prefix) - 2 * int((prefix >= 3).sum()) - 3
                assert count in (0, 1)
            for child in children[h]:
                _, incoming = transfers_at(bank, h, child, start[h])
                assert 1 <= incoming <= 3
                count += incoming - 1
            assert count in (0, 1, 2)
            if h == root:
                counts[root] = count
            else:
                pay(bank, array("i", [h]) * (3 * (1 + count)))
    assert transfers_at(bank, 15, 30, start[15]) == (0, 0)
    return counts


# A table indexed by the count parity favored at enrollment and the count X.
# Word lengths are ceil(-log2 P(X|hint)) at the reference exposure.
CODES = (("00", "01", "10"), ("100", "0", "101"))


def send(bank, sender, receiver, digits, width):
    markers = []
    for i in range(width):
        for position in "01":
            advance_reserved(bank, [receiver], limit=0)
            markers.append(int(bank.credit[receiver] + bank.debit[receiver]))
            if i < len(digits) and digits[i] == position:
                pay(bank, array("i", [sender]) * 3)
    advance_reserved(bank, [receiver], limit=0)
    markers.append(int(bank.credit[receiver] + bank.debit[receiver]))
    decoded = ""
    slot = 3 + list(bank.priority[receiver]).index(sender)
    words = bank.words(receiver) & 7
    for i in range(width):
        a, b, c = markers[2 * i : 2 * i + 3]
        hits = [
            int((words[first:last] == slot).sum()) for first, last in ((a, b), (b, c))
        ]
        if hits != [0, 0]:
            assert sum(hits) == 1
            assert len(decoded) == i
            decoded += str(hits.index(1))
    assert decoded == digits
    return decoded, markers


def collect(source, mode):
    budget = {h: 9 for h in A | B}
    budget[15] += 3
    budget[30] += 7
    bank = reserve(source, budget)
    start = checkpoint(bank)
    advance_reserved(bank, {h: 9 for h in A | B}, limit=0)
    counts = local_counts(bank, start)
    hint = counts[30] % 2 if mode != "blind" else 0
    arrived, left = send(bank, 30, 15, str(hint), 1)
    code = CODES[int(arrived) ^ (mode == "opposite")][counts[15]]
    returned, right = send(bank, 15, 30, code, 3)
    assert CODES[hint ^ (mode == "opposite")].index(returned) == counts[15]
    assert not bank.remaining
    # The marker order is recoverable from the amounts in the native local
    # admission ledger, including repeated grants at the same journal version.
    for h, marks in ((15, left), (30, right)):
        extra = []
        for (dest, version), amounts in sorted(bank.funding_log.items()):
            if dest == h:
                old = source.funding_log.get((dest, version), ())
                assert amounts[: len(old)] == old
                extra.extend((version, n) for n in amounts[len(old) :])
        assert extra == [(start[h], 9)] + [(m, 1) for m in marks]
    delta = bank.stock - source.stock
    assert int(delta.sum()) == sum(budget.values()) == 217
    return dict(
        words=since(bank, start),
        marks={"15": left, "30": right},
        holdings={str(int(h)): int(delta[h]) for h in delta.nonzero()[0]},
    )


def acquire():
    archive = json.loads(
        gzip.decompress((CUT / "nested_sources/books-202-1501.json.gz").read_bytes())
    )
    cold = Settlement(prepare(202, seed=1501, stock=4, reverse_priority=True)).advance()
    results = {}
    for m in range(16):
        source = settle(cold, grants(m, archive["sourcePairs"], "location"))
        assert (
            since(source, checkpoint(cold))
            == archive["modes"]["location"]["runs"][str(m)]["words"]
        )
        results[str(m)] = {
            mode: collect(source, mode) for mode in ("equal", "opposite", "blind")
        }
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(path.read_bytes())
    print("48 funded reports at the 15–30 door reproduced.")

"""Check whether the complete local intake reports split the compact-prefix ties."""

import argparse
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE)]
from record_scan import BASES, prepare_witness
from prefixes import ladders
from continuation import advance_reserved, reserve


def digest(value):
    return sha256(
        json.dumps(value, separators=(",", ":"), sort_keys=True).encode()
    ).hexdigest()


def read(opening, base, donor, n, home, expected):
    grants = base + [donor] * n
    bank = reserve(opening, grants)
    advance_reserved(bank, grants, limit=0)
    assert home not in (0, bank.a.bea)
    incoming = []
    peers = [int(u) for u in bank.priority[home] if u >= 0]
    previous = len(opening.words(home))
    while previous < len(expected):
        assert not bank.settled
        # The senders' lane cannot itself receive during the delivery half.
        messages = {
            u: dict(marks=bank.known[u].tolist(), pages=bank.page[u].tolist())
            for u in peers
        }
        advance_reserved(bank, limit=1)
        words = bank.words(home)
        for word in words[previous : len(expected)]:
            slot = int(word) & 7
            if slot >= 3:
                payer = int(bank.priority[home, slot - 3])
                incoming.append(dict(payer=payer, word=int(word), **messages[payer]))
        previous = len(words)
    assert bank.words(home)[: len(expected)].tobytes() == expected
    assert expected[-1] & 7 == bank.near[home].tolist().index(bank.a.sink)
    entries = list(islice(bank.journal(home), len(expected) + 1))
    assert entries[-1]["kind"] == "debit" and entries[-1]["peer"] is None
    fresh_receipts = sum((w & 7) >= 3 for w in expected) - int(opening.credit[home])
    carried = incoming[:fresh_receipts]
    assert len(carried) == fresh_receipts
    return entries, carried


def run():
    steps, signatures = ladders()
    by_number = {i: sig for sig, i in signatures.items()}
    history = []
    for seed in (1901, 1879):
        opening, _ = prepare_witness(seed)
        for donor in range(38):
            attempts = []
            for n, (left, right) in enumerate(steps[seed, donor], 1):
                if left != right:
                    continue
                key_seed, home, own_grants, words = by_number[left]
                assert key_seed == seed and own_grants == (n if home == donor else 0)
                lj, lm = read(opening, BASES["L"], donor, n, home, words)
                rj, rm = read(opening, BASES["R"], donor, n, home, words)
                assert lj == rj
                # Equality of byte-level journal entries is checked before hashing.
                item = dict(
                    dose=n,
                    site=home,
                    entry=lj[-1]["version"],
                    issueCredit=lj[-1]["clock"]["credit"],
                    journalSHA256=digest(lj),
                    deliveriesL=lm,
                    deliveriesR=rm,
                    identical=lm == rm,
                )
                attempts.append(item)
                if item["identical"]:
                    break
            assert attempts
            history.append(dict(seed=seed, donor=donor, attempts=attempts))
    return history


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    result = run()
    raw = json.dumps(result, separators=(",", ":")) + "\n"
    path = HERE / "local-messages.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw.encode(), mtime=0))
    assert raw == gzip.decompress(path.read_bytes()).decode()
    survivors = [
        (r["seed"], r["donor"]) for r in result if not r["attempts"][-1]["identical"]
    ]
    print(
        "complete local ties",
        len(result) - len(survivors),
        "of",
        len(result),
        "candidates without a sufficient tie",
        survivors,
        "native fork pairs",
        sum(len(r["attempts"]) for r in result),
    )

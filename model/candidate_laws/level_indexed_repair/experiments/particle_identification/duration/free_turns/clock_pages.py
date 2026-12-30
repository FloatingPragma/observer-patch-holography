"""Interrupt only to read the immutable pair pages after local intakes at 44."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "remote.py"))
S = R["S"]
A = S["A"]


def release(opening, row, reverse, reads, sample=None):
    grants = {}
    entries = row["grants"] if "grants" in row else [row["purchase"]]
    for u, cut, n in entries:
        assert int(opening.credit[u]+opening.debit[u]) == cut
        grants[u] = n
    bank = A["reserve"](opening, grants)
    start = opening.credit + opening.debit
    A["advance_reserved"](bank, grants, limit=0)
    assert bank.priority[44, 0] == 27
    while not bank.settled and len(reads) < 2:
        first = int(bank.credit[44] + bank.debit[44])
        bank.advance(limit=1, reverse=reverse)
        word = bank.words(44)
        for pos in range(first, len(word)):
            if word[pos] & 7 == 3:
                reads.append([pos+1, len(word), int(bank.page[44, 0])])
                if sample is not None:
                    sample(bank, pos)
    if not bank.settled:
        bank.advance(reverse=reverse)
    assert bank.settled and not bank.remaining
    books = S["Q"]["words"](bank, start)
    assert books.keys() == row["books"].keys()
    for k, raw in books.items():
        assert all((i & 7) == (j & 7) for i, j in zip(bytes.fromhex(raw),
                   bytes.fromhex(row["books"][k]), strict=True))
    return bank, books


def expose(start, case, reverse):
    reads = []
    cut, prior = release(start, case["prior"], reverse, reads)
    end, later = release(cut, case["trial"], reverse, reads)
    marks = [end.front[i, start.credit[u]:end.credit[u]].tolist() for i, u in enumerate((0, 5))]
    assert marks == case["marks"]
    pages = {str(u): int(end.page[u, 0]) for u in (5, 12, 27, 44)}
    return dict(prior=prior, later=later, reads=reads, pages=pages)


def acquire():
    peer = json.loads(gzip.decompress((HERE / "peer.json.gz").read_bytes()))
    source = json.loads(gzip.decompress((S["OLD"] / "books.json.gz").read_bytes()))["source"]
    cases = {}
    for bank, reverse in S["openings"]():
        post, row = R["purchase"](bank, 27, 1, reverse)
        assert row["books"] == source and not post.mask.any() and not post.page.any()
        for width in (2, 3):
            start = A["reserve"](post, {})
            start.mask[5] = 1
            start.mask[0] = 2
            if width == 3:
                start.mask[14] = 4
            panel = cases.setdefault(str(width), {})
            for key, case in peer["cases"].items():
                packet = expose(start, case, reverse)
                if reverse:
                    assert panel[key] == packet
                else:
                    panel[key] = packet
    assert reverse and len(cases["2"]) == len(cases["3"]) == 544
    return dict(cases=cases, credits=post.credit[:post.a.sink].tolist(),
                debits=post.debit[:post.a.sink].tolist())


def main(record):
    path = HERE / "clock_pages.json.gz"
    data = acquire()
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)

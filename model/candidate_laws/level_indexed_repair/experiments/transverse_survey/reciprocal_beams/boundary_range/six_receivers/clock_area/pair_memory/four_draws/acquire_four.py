"""Pay the parity of four actual source clearings on one continued bank."""

from argparse import ArgumentParser
from array import array
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire_pair import (  # noqa: E402
    DONORS,
    PAIRS,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    prepare_first,
    report,
    reserve,
    segment,
    since,
    source_archive,
)  # noqa: E402


def final_window(source, exchange):
    bank = reserve(source, {15: 3, 30: 1, 51: 3})
    before = checkpoint(bank)
    advance_reserved(bank, {15: 3, 30: 1, 51: 3}, limit=0)
    if exchange:
        pay(bank, array("i", [15]) * 3)
    pay(bank, array("i", [51]) * 3)
    return since(bank, before)


def trial(cold, historic, masks):
    source = prepare_first(cold, historic, masks[0])
    first = {h: int(source.credit[h] + source.debit[h]) for h in DONORS}
    stages = []
    replies = []
    for mask in masks[1:]:
        if stages:
            before = checkpoint(source)
            source.advance()
            assert source.settled and (source.stock[source.a.active] == 1).all()
            stages[-1]["clear"] = since(source, before)
        start = {h: int(source.credit[h] + source.debit[h]) for h in DONORS}
        marked, sep = segment(source, {h: 2 for h in DONORS})
        funded, words = segment(marked, grants(mask, PAIRS, "location"))
        source, comparison, agree = report(funded, "truth", first, start)
        replies.append(not agree)
        stages.append(dict(separator=sep, source=words, comparison=comparison))
    # Three local answers compare S1 to S2, S3 and S4. Their product
    # gives the four-sign product. Returning only the last answer forgets
    # both middle comparisons. Either branch starts with the same records.
    return dict(
        stages=stages,
        final=final_window(source, sum(replies) % 2),
        forget=final_window(source, replies[-1]),
    )


def run():
    historic = source_archive(1502)
    cold = Settlement(prepare(202, seed=1502, stock=4, reverse_priority=True)).advance()
    return {
        "".join(map(str, masks)): trial(cold, historic, masks)
        for masks in product(range(2), repeat=4)
    }


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Sixteen four-clearing histories, full-memory and forgotten replies reproduced."
    )

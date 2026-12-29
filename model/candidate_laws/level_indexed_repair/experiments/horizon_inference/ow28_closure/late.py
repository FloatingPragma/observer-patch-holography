"""Reproduce actual outgoing tickets near the last received source time and continue."""

from argparse import ArgumentParser
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement, prepare  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402


def read(bank, home):
    out = []
    counts = [0] * 6
    credit = 0
    for page, w in enumerate(bank.words(home), 1):
        op = int(w) & 7
        credit += op >= 3
        counts[op] += 1
        peer = int(bank.near[home, op] if op < 3 else bank.priority[home, op - 3])
        out.append((page, credit, op, peer, counts[op], int(w) >> 3))
    return out


def run():
    src = 585
    opening = prepare(2, stock=4, seed=1477)
    bank = Settlement(replace(opening, mask=np.zeros_like(opening.mask)))
    times = list(range(2749, 2754))
    armed = []
    while not bank.settled:
        bank.advance(limit=1)
        while len(armed) < 5 and bank.credit[src] >= times[len(armed)]:
            bank.mask[src] |= 1 << len(armed)
            armed.append(int(bank.credit[src]))
    assert len(armed) == 5
    book = read(bank, src)
    before = read(bank, 0)
    root = bank.words(0).tobytes().hex()
    notes = []
    witness = {
        str(h): bank.words(h).tobytes().hex() for h in (src, *map(int, bank.near[src]))
    }
    for i in range(5):
        match = next(e for e in book if e[2] < 3 and e[-1] & (1 << i))
        peer = match[3]
        receipt = next(
            e
            for e in read(bank, peer)
            if e[2] >= 3 and e[3] == src and e[4] == match[4]
        )
        assert receipt[-1] == match[-1]
        home = next((e for e in before if e[2] >= 3 and e[-1] & (1 << i)), None)
        notes.append(
            dict(
                threshold=times[i],
                armed=armed[i],
                source=match,
                receipt=receipt,
                at0=home,
            )
        )
    assert notes[-2]["at0"] and notes[-1]["at0"] is None
    child = reserve(bank, {0: 512})
    used = 0
    while used < 512 and not child.mask[0] & 16:
        advance_reserved(child, [0])
        used += 1
    first = next((e for e in read(child, 0) if e[2] >= 3 and e[-1] & 16), None)
    other = None
    if first:
        other = next(
            e
            for e in read(child, first[3])
            if e[2] < 3 and e[3] == 0 and e[4] == first[4]
        )
        assert other[-1] == first[-1]
    source_extra = child.words(src)[len(bank.words(src)) :].tobytes().hex()
    earliest_source_issues = []
    if first:
        audit = run_path(str(HERE / "measure.py"))
        active = list(map(int, np.flatnonzero(child.a.active)))
        words, outs, ins, parents, _ = audit["indexes"](child, active)
        need, _ = audit["ancestry"](first[0], words, outs, ins, parents)
        earliest_source_issues = [
            e for e in read(child, src) if e[0] <= need[src] and e[2] < 3 and e[-1] & 16
        ]
    print(
        "Marked source issues in paid past of first reception:", earliest_source_issues
    )
    print("Shared receipt and subsequent source words", other, source_extra)
    print(
        "First returns",
        [
            (x["source"][1], x["source"][3], x["at0"][1] if x["at0"] else None)
            for x in notes
        ],
    )
    print("Previously missed last mark", used, first, flush=True)
    return dict(
        source=src,
        events=notes,
        out0=root,
        originalWitnesses=witness,
        continued0=child.words(0)[len(bank.words(0)) :].tobytes().hex(),
        addedGrantsAt0=used,
        firstLateReceipt=first,
        lastIssuingPartner=other,
        lastIssuerBook=child.words(first[3]).tobytes().hex() if first else "",
        localPorts={
            str(h): [list(map(int, child.near[h])), list(map(int, child.priority[h]))]
            for h in (0, src, *map(int, child.near[src]), 7)
        },
        addedSourceWords=source_extra,
        sourceIssuesInLatePast=earliest_source_issues,
        finalCredit0=int(child.credit[0]),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    raw = json.dumps(run(), separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "late.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw

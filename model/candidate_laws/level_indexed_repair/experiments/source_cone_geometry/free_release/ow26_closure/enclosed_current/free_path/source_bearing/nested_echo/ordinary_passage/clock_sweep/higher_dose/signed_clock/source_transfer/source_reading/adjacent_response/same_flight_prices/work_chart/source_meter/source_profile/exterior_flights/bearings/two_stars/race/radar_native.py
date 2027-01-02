"""Repeat two one-grant probes with passive reports and separate work purchases."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "acquire.py"))
A, S = M["A"], M["S"]
PAIRS = ((16, 37), (20, 37), (16, 81), (20, 81), (16, 33), (20, 33))
OUT = HERE / "radar.json.gz"


def survey(flight, center, reverse):
    cut = flight.credit + flight.debit
    homes = [center, *map(int, flight.near[center])]
    rows = {}
    for buyer in homes:
        bid = {buyer: 2880}
        sale = A["reserve"](flight, bid)
        A["advance_reserved"](sale, bid, reverse=reverse)
        assert sale.settled and not sale.remaining
        assert sale.funding_log[buyer, int(cut[buyer])][-1] == 2880
        rows[str(buyer)] = {
            str(h): sale.words(h)[cut[h] :].tobytes().hex() for h in homes
        }
    return rows


def readings(source, u, words, reverse):
    flight = A["reserve"](source, {u: 1})
    A["advance_reserved"](flight, {u: 1}, limit=0, reverse=reverse)
    start = source.credit + source.debit
    rows = {}
    for center in (16, u):
        before = flight.credit[center]
        while flight.credit[center] == before:
            assert not flight.settled
            flight.advance(limit=1, reverse=reverse)
        blank = A["reserve"](flight, {})
        blank.advance(reverse=reverse)
        assert blank.settled and S["P"]["suffix"](blank, start) == words
        rows[str(center)] = dict(
            through=S["P"]["suffix"](flight, start),
            bids=survey(flight, center, reverse),
        )
    return rows


def acquire():
    prefixes = json.loads(decompress((HERE / "gateway_prefix.json.gz").read_bytes()))
    data = {False: {}, True: {}}
    peers = [M["peer_openings"](*p) for p in PAIRS]
    for ordinary, *twins in zip(S["sources"](), *peers, strict=True):
        mesh, rev, label, source, _ = ordinary
        assert prefixes[label] == {
            str(int(h)): source.words(int(h)).tobytes().hex()
            for h in np.flatnonzero(source.credit + source.debit)
        }
        copies = [(np.arange(mesh.sink + 1), source)]
        for idx, reverse, key, bank in twins:
            assert (reverse, key) == (rev, label)
            copies.append((idx, bank))
        M["compare"](copies)
        cases = {}
        for u in (81, 33):
            runs = M["fork"](copies, [u])
            words = M["release"](runs, u, rev)
            M["compare"](runs)
            b = runs[0][1]
            marks = {}
            for (a, v), (_, twin) in zip(PAIRS, runs[1:], strict=True):
                if v not in (37, u):
                    continue
                for i, (reader, peer) in enumerate(((a, v), (v, a))):
                    marks[f"{reader}/{peer}"] = twin.front[
                        i, : b.credit[reader]
                    ].tolist()
            cases[str(u)] = dict(
                books=words,
                marks=marks,
                surveys=readings(source, u, words, rev),
                funding={
                    str(h): [
                        [int(k), list(map(int, amounts))]
                        for (v, k), amounts in sorted(b.funding_log.items())
                        if v == h
                    ]
                    for h in (u, 16, 20)
                },
            )
            print(label, rev, u, "complete", flush=True)
        data[rev][label] = cases
    assert data[True] == data[False] and data[True].keys() == prefixes.keys()
    return json.dumps(data[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record saves a new archive.")
    raw = acquire()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
    print(sha256(raw).hexdigest())

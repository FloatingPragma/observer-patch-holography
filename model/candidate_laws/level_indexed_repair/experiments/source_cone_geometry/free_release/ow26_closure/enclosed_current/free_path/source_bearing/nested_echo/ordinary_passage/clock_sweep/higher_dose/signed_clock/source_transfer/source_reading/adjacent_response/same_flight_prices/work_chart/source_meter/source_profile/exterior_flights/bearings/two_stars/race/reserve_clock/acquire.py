"""Repeat the supply changes on independent native copies of the three settled openings."""

from pathlib import Path
from runpy import run_path
from gzip import compress, decompress
from hashlib import sha256
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "acquire.py"))
R = run_path(str(HERE.parent / "radar.py"))
step = M["step"]
TESTS = {70: [0, 1, 2, 3, 4, 5, 6, 7, 8, 12, 24], 71: [1, 2, 3, 4, 5, 6, 7, 8, 12]}


def supply(copies, plan, rev, peers):
    b = copies[0][1]
    start = b.credit + b.debit
    assert (b.credit[52], b.debit[52]) == (34, 34)
    runs = M["fork"](copies, [52] * (1 + sum(q for _, q in plan)))
    marks = {}
    for idx, bank in runs:
        at = int(idx[52])
        step(bank, [at], limit=0, reverse=rev)
        for cut, amount in plan:
            while bank.credit[at] + bank.debit[at] < cut:
                assert not bank.settled
                step(bank, limit=1, reverse=rev)
            assert bank.credit[at] + bank.debit[at] == cut
            assert bank.credit[at] == (35 if cut <= 71 else 36)
            if amount:
                step(bank, {at: amount}, limit=0, reverse=rev)
                assert bank.funding_log[at, cut][-1] == amount
        step(bank, reverse=rev)
        assert bank.settled and not bank.remaining
        assert bank.funding_log[at, 68][-1] == 1
    M["compare"](runs)
    plain = runs[0][1]
    for peer, (_, twin) in zip(peers, runs[1:], strict=True):
        for channel, (home, other) in enumerate(((52, peer), (peer, 52))):
            marks[f"{home}/{other}"] = twin.front[
                channel, b.credit[home] : plain.credit[home]
            ].tolist()
    return {"marks": marks, "books": M["S"]["P"]["suffix"](plain, start)}


def acquire(split):
    peers = (33, 79, 35) if split else (33, 79)
    data = {False: {}, True: {}}
    ref = {label: c[52]["books"] for label, _, _, _, c, _ in R["load"]()}
    for ordinary, *twins in zip(
        M["S"]["sources"](),
        *(M["peer_openings"](52, h) for h in peers),
        strict=True,
    ):
        mesh, rev, label, source, _ = ordinary
        copies = [(np.arange(mesh.sink + 1), source)]
        for idx, other, key, bank in twins:
            assert (other, key) == (rev, label)
            copies.append((idx, bank))
        M["compare"](copies)
        if split:
            rows = {
                f"{n}/{k}": supply(
                    copies, [(70, k), (72 + min(k, 2), n - k)], rev, peers
                )
                for n in (8, 11, 19)
                for k in (0, 1, 2, 3, n)
            }
        else:
            rows = {
                f"{cut}/{k}": supply(copies, [(cut, k)], rev, peers)
                for cut, amounts in TESTS.items()
                for k in amounts
            }
            assert rows["70/0"]["books"] == ref[label]
        print(label, rev, len(rows), "copies", flush=True)
        data[rev][label] = rows
    assert data[False] == data[True] and data[False].keys() == ref.keys()
    return json.dumps(data[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for a new archive.")
    for split in [True, False]:
        path = HERE / ("split.json.gz" if split else "books.json.gz")
        raw = acquire(split)
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(path.name, sha256(raw).hexdigest(), flush=True)

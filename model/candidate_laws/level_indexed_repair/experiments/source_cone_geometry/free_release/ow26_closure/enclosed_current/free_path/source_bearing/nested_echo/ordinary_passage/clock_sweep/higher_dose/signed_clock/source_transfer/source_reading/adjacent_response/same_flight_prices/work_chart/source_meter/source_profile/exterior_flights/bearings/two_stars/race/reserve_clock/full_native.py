"""Change the phase before measuring five consecutive spacings with full stock."""

from pathlib import Path
from runpy import run_path
from hashlib import sha256
from gzip import decompress, compress
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "acquire.py"))
step = M["step"]
PAIRS = ((52, 33), (52, 79), (110, 79), (52, 35))


def full(copies, n, gate, rev):
    initial = copies[0][1]
    start = initial.credit + initial.debit
    runs = M["fork"](copies, [52] * (1 + n))
    seen = []
    for idx, bank in runs:
        at = int(idx[52])
        source = int(idx[35])
        step(bank, [at], limit=0, reverse=rev)
        while bank.credit[source] < 39:
            assert not bank.settled
            step(bank, limit=1, reverse=rev)
        assert bank.credit[at] == 34 and bank.debit[at] == 35
        # One active payment is now at 35, to go to 52 in the next service.
        cuts = {
            "before": {69: n},
            "on": {70: n},
            "after": {71: n},
            "split": {70: 12, 74: n - 12},
        }[gate]
        ledger = []
        while bank.credit[at] < 38:
            assert not bank.settled
            c, d, s = map(int, (bank.credit[at], bank.debit[at], bank.stock[at]))
            grant = cuts.pop(c + d, 0)
            if grant:
                step(bank, {at: grant}, limit=0, reverse=rev)
                assert bank.stock[at] == s + grant
            step(bank, limit=1, reverse=rev)
            c2, d2, s2 = map(int, (bank.credit[at], bank.debit[at], bank.stock[at]))
            assert s2 == s + grant + c2 - c - d2 + d
            ledger.append([c, d, s, grant, c2, d2, s2])
        assert not cuts and not bank.remaining
        seen.append(ledger)
        step(bank, reverse=rev)
        assert bank.settled
    assert all(row == seen[0] for row in seen)
    M["compare"](runs)
    b = runs[0][1]
    marks = {}
    for (a, z), (_, twin) in zip(PAIRS, runs[1:], strict=True):
        for channel, (home, other) in enumerate(((a, z), (z, a))):
            marks[f"{home}/{other}"] = twin.front[
                channel, initial.credit[home] : b.credit[home]
            ].tolist()
    return {
        "books": M["S"]["P"]["suffix"](b, start),
        "marks": marks,
        "batches": seen[0],
    }


def acquire():
    result = {False: {}, True: {}}
    for ordinary, *twins in zip(
        M["S"]["sources"](), *(M["peer_openings"](*pair) for pair in PAIRS), strict=True
    ):
        mesh, rev, label, source, _ = ordinary
        copies = [(np.arange(mesh.sink + 1), source)]
        for idx, order, key, bank in twins:
            assert (key, order) == (label, rev)
            copies.append((idx, bank))
        M["compare"](copies)
        result[rev][label] = {
            f"{n}/{gate}": full(copies, n, gate, rev)
            for n in (15, 24, 36)
            for gate in ("before", "on", "after", "split")
        }
        print(label, rev, "twelve trials", flush=True)
    assert result[False] == result[True]
    return json.dumps(result[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first acquisition.")
    raw = acquire()
    path = HERE / "full.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())

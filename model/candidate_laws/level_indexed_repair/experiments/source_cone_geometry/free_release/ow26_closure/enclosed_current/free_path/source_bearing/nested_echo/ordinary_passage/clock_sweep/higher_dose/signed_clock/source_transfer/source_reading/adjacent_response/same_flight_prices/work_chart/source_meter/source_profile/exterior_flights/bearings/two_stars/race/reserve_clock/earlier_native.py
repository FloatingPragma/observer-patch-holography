"""Move the extra supply to observer 18's receipt 56."""

from pathlib import Path
from runpy import run_path
from hashlib import sha256
from gzip import decompress, compress
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "full_native.py"))
step, M, PAIRS = F["step"], F["M"], F["PAIRS"]


def earlier(copies, n, rev):
    initial = copies[0][1]
    start = initial.credit + initial.debit
    runs = M["fork"](copies, [52] * (1 + n))
    for idx, bank in runs:
        at = int(idx[52])
        source = int(idx[18])
        assert bank.credit[source] < 56
        step(bank, [at], limit=0, reverse=rev)
        while bank.credit[source] < 56:
            assert not bank.settled
            step(bank, limit=1, reverse=rev)
        assert bank.credit[source] == 56
        assert (bank.credit[at], bank.debit[at], bank.stock[at]) == (34, 35, 1)
        step(bank, {at: n}, limit=0, reverse=rev)
        assert bank.stock[at] == n + 1 and bank.funding_log[at, 69][-1] == n
        step(bank, reverse=rev)
        assert bank.settled and not bank.remaining
    M["compare"](runs)
    b = runs[0][1]
    marks = {}
    for (a, z), (_, twin) in zip(PAIRS, runs[1:], strict=True):
        for channel, (home, other) in enumerate(((a, z), (z, a))):
            marks[f"{home}/{other}"] = twin.front[
                channel, initial.credit[home] : b.credit[home]
            ].tolist()
    return {"books": M["S"]["P"]["suffix"](b, start), "marks": marks}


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
        result[rev][label] = {str(n): earlier(copies, n, rev) for n in (15, 24, 36)}
        for row in result[rev][label].values():
            print(
                label,
                rev,
                row["books"]["52"][:20],
                row["marks"]["79/52"][:3],
                flush=True,
            )
    assert result[False] == result[True]
    return json.dumps(result[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first acquisition.")
    raw = acquire()
    path = HERE / "earlier.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())

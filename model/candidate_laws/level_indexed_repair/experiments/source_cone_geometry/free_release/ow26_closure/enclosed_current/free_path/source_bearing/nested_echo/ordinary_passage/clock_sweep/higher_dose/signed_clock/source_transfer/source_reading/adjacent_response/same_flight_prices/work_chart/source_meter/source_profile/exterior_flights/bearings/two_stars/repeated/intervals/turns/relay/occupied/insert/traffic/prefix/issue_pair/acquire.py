"""Obtain the journal at 16 for matched forks already registered with 33."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import islice, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "acquire.py"))
F = run_path(str(HERE.parent / "fourth_clock.py"))
R = F["R"]


def capture():
    old = R["load"](HERE.parent / "replies.json.gz", R["DIGEST"])
    data = {}
    for idx, reverse, name, peer in L["BASE"]["peer_sources"](33):
        if name not in old:
            continue
        assert idx[16] == 0
        prior = int(peer.credit[0] + peer.debit[0])
        trials = {}
        for early, j, x in product((0, 1), (8, 14, 60), (0, 1)):
            y = 0 if x else 1 + int(j == 60)
            key = f"{early}/{j}/{x}/{y}"
            row = old[name]["arms"][key]
            b, cuts = L["run"](peer, idx, reverse, early, j, x, y)
            assert all(row[k] == value for k, value in cuts.items())
            for u, word in row["words"].items():
                i = idx[int(u)]
                n = int(peer.credit[i] + peer.debit[i])
                assert bytes(op % 8 for op in b.words(i)[n:]).hex() == word
            end = prior + row["after"]["16"] + 2
            trials[key] = list(islice(b.journal(0), end + 1))
            assert len(trials[key]) == end + 1
        value = dict(prior=prior, trials=trials)
        assert data.setdefault(name, value) == value
        print(name, reverse, len(trials), flush=True)
    assert data.keys() == old.keys()
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first acquisition.")
    raw = capture()
    path = HERE / "prefixes.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())

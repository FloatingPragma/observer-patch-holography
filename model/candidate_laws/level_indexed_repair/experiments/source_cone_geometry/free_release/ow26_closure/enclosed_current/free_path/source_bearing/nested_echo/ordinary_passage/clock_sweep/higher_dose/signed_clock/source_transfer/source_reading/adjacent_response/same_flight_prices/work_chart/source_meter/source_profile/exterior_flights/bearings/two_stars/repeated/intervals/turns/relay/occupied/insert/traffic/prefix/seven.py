"""Deliver the predicted 52 count to 7 on 16's second issue."""
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "acquire.py"))
R = run_path(str(HERE / "read.py"))
BASE = L["BASE"]


def capture():
    old = R["load"](HERE / "replies.json.gz", R["DIGEST"])
    scans = {False: {}, True: {}}
    for idx, rev, name, peer in BASE["peer_sources"](7, anchor=52):
        if name not in old:
            continue
        assert (peer.credit[0], idx[52], idx[7]) == (34, 0, 7)
        panel = {}
        for e, j, x in product((0, 1), (8, 14, 60), (0, 1)):
            y = 0 if x else 1+int(j == 60)
            key = f"{e}/{j}/{x}/{y}"
            row = old[name]["arms"][key]
            budget = {52: 1, 54: 1+int(j == 60)}
            b, _, _ = L["LAB"]["prepare"](peer, idx, rev, e, budget, j)
            L["step"](b, {0: x, 54: y}, limit=2, reverse=rev)
            L["step"](b, {0: 1-x, 54: budget[54]-y}, reverse=rev)
            assert b.settled and not b.remaining
            for s, w in row["words"].items():
                u = idx[int(s)]
                cut = int(peer.credit[u]+peer.debit[u])
                assert b.words(u)[cut:].tobytes().hex() == w
            start = int(peer.credit[7]+peer.debit[7])
            stop = start+6*j+18
            entries = []
            for t in b.journal(7):
                entries.append(t)
                if t["version"] == stop:
                    break
            prefix = json.dumps(entries[:-1], sort_keys=True, separators=(",", ":")).encode()
            panel[key] = dict(prior=sha256(prefix).hexdigest(), event=entries[-1], start=start)
            print(name, rev, key, entries[-1]["latestForeignCredit"], flush=True)
        scans[rev][name] = panel
    assert scans[False] == scans[True] and set(scans[False]) == set(old)
    return json.dumps(scans[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    raw = capture()
    path = HERE / "seven.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())

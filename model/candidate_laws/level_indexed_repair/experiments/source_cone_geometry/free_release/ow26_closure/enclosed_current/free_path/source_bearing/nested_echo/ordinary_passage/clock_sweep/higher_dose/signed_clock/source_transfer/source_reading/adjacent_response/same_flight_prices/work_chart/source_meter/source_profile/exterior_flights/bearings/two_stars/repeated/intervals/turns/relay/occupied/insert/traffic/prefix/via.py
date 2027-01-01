"""Does the latest mark from 75 or 79 reach 16 in the original matched forks?"""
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


def capture(reporter):
    original = R["load"](HERE / "replies.json.gz", R["DIGEST"])
    scans = {False: {}, True: {}}
    for ids, rev, name, peer in BASE["peer_sources"](reporter):
        if name not in original:
            continue
        panel = {}
        for e, j, x in product((0, 1), (8, 14, 60), (0, 1)):
            y = 0 if x else 1+int(j == 60)
            key = f"{e}/{j}/{x}/{y}"
            row = original[name]["arms"][key]
            twin, _ = L["run"](peer, ids, rev, e, j, x, y)
            assert twin.settled and not twin.remaining
            for s, w in row["words"].items():
                u = ids[int(s)]
                cut = int(peer.credit[u]+peer.debit[u])
                assert twin.words(u)[cut:].tobytes().hex() == w
            # U(j+1) is the third new receipt at 16.
            k = 85+3*(j+1)+e
            event = next(t for t in twin.journal(0)
                         if t["kind"] == "credit" and t["clock"]["credit"] == k)
            assert event["peer"] == twin.a.address(33)
            panel[key] = event
            print(name, rev, key, k, event["latestForeignCredit"], flush=True)
        scans[rev][name] = panel
    assert scans[False] == scans[True] and set(scans[False]) == set(original)
    return json.dumps(scans[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (["75"], ["79"], ["75", "--record"], ["79", "--record"]):
        raise SystemExit("Choose 75 or 79. --record writes a new archive.")
    raw = capture(int(sys.argv[1]))
    path = HERE / ("via75.json.gz" if sys.argv[1] == "75" else "via.json.gz")
    if sys.argv[2:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())

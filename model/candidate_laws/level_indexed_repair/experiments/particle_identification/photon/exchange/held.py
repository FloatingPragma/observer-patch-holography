"""Operate a separately chosen native ready door and compare actual continuous acquisitions."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
WORDS = (42, 2, 15, 0)
DETECTORS = (1301, 1311)
DRAIN = 653
from read import decode

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--acquire", action="store_true")
    ap.add_argument("--record", action="store_true")
    opt = ap.parse_args()
    packet = HERE / "held-books.json.gz"
    if opt.acquire:
        from acquire import take

        shots = {}
        rosters = {}
        for w in WORDS:
            for mode in ("A", "B", "same", "apart", "clear"):
                test, n = take(12, w, mode, "different", True)
                assert (test, n) == take(13, w, mode, "different", True)
                rosters.update(n)
                shots[f"{w}/{mode}"] = test
        raw = json.dumps(
            dict(doors=rosters, shots=shots), separators=(",", ":")
        ).encode()
        if opt.record:
            packet.write_bytes(gzip.compress(raw, mtime=0))
        else:
            assert gzip.decompress(packet.read_bytes()) == raw
    d = json.loads(gzip.decompress(packet.read_bytes()))
    doors = {int(u): v for u, v in d["doors"].items()}
    L, R = DETECTORS
    answer = {}
    for i, w in enumerate(WORDS):
        first = None
        for mode in ("A", "B", "same", "apart", "clear"):
            arrival, out, ods = decode(d["shots"][f"{w}/{mode}"]["books"], doors, DRAIN)
            counts = [sum(r["gate"] == p for r in out) for p in (L, R)]
            if mode in ("A", "B"):
                assert counts == ([0, 1] if i % 2 else [1, 0])
            else:
                assert counts == ([2, 0] if i == 0 else [1, 1])
                if first is None:
                    first = ods
                assert first == ods
            answer[f"{w}/{mode}"] = counts
    raw = json.dumps(answer, indent=2) + "\n"
    target = HERE / "held.json"
    if opt.record:
        target.write_text(raw)
    else:
        assert target.read_text() == raw
    print(
        "20 held analyzer acquisitions verified", [answer[f"{w}/same"] for w in WORDS]
    )

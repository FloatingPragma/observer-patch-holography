"""Reproduce the detector and earlier-trigger tests with both native traversal orders."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "answer_native.py"))
FORK = LAB["FORK"]


def collect(arm, early, suffix=None):
    if suffix:
        assert arm == "A" and not early
        menu = [f"{i}-{j}-{suffix}" for i, j in combinations(LAB["BUYERS"][:10], 2)]
    elif arm == "A":
        menu = ["-".join(map(str, pair))
                for pair in combinations_with_replacement(LAB["BUYERS"], 2) if pair != (0, 0)]
    else:
        menu = run_path(str(HERE / "meeting.py"))["menu"]()
    data = {}
    for _, reverse, label, base in FORK["L"]["OLD"]["S"]["openings"]():
        if label == FORK["CASES"][arm]:
            for key in menu:
                gifts = tuple(map(int, key.split("-")))
                row = LAB["take"](base, label, reverse, 0, gifts, 2 if early else 0, 0 if early else 2)
                if arm == "A" and not early:
                    row = [LAB["take"](base, label, reverse, 0, gifts, 0, 0), row]
                group = data.setdefault(key, {})
                assert reverse not in group
                group[reverse] = row
    assert len(data) == len(menu)
    assert all(v[True] == v[False] for v in data.values())
    return json.dumps({k: v[False] for k, v in data.items()},
                      sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing archives once.")
    suffixes = {"peer": "46", "challenge": "5-31"}
    for name in ("meeting", "insert", "earlier_trigger", *suffixes):
        arm = "B" if name == "meeting" else "A"
        raw = collect(arm, name == "earlier_trigger", suffixes.get(name))
        file = HERE / (name+".json.gz")
        if "--record" in sys.argv and not file.exists():
            with file.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(file.read_bytes()) == raw
        print(name, sha256(raw).hexdigest())

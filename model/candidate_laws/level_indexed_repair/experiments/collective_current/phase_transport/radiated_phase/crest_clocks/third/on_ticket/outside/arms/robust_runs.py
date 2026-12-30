"""Test the suspected pilot shortcut and one change to the opening."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "pilot_runs.py"))
PANEL = LAB["PANEL"] + (61, 86, 88)
FILE = HERE / "robust.json.xz"


def capture():
    assert LAB["NATIVE"]["LAB"]["VERSION"] == "level_indexed_repair/0.1"
    trials = {}
    for start in (3, 21, 19):
        for other in (38, 86, 88):
            for first in (3, 23):
                for turn in (8, 36):
                    if turn == 36 and not (start == 19 and other == 38):
                        continue
                    a = LAB["prepare"](31001, start, "both")
                    a.hand[61] = a.near[61].tolist().index(other)
                    a.hand[21] = a.near[21].tolist().index(turn)
                    a.priority[10] = [first, 26 - first, 25]
                    key = f"{start}/{other}/{first}/{turn}"
                    trials[key] = LAB["NATIVE"]["settle"](a, PANEL)
        print(start, flush=True)
    near = {h: a.near[h].tolist() for h in range(a.sink) if a.active[h]}
    return json.dumps([near, trials], separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a missing archive.")
    raw = capture()
    if sys.argv[1:]:
        with FILE.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(FILE.read_bytes()) == raw
    print(FILE.stat().st_size, sha256(FILE.read_bytes()).hexdigest(), sha256(raw).hexdigest())

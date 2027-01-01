"""Matched registrations for COMPARISON.md, NEXT.md and EARLIER.md."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "listener_native.py"))
A, B = "3,3,0,0,0", "4,1,1,0,0"


def harvest(reverse, priority, readers, stage):
    cases = {}
    for arm, k in ((A, 2+stage), (B, 1+stage)):
        plans = {}
        for pair in combinations_with_replacement((0, 5, 14), k):
            tag = "-".join(map(str, pair))
            plans[tag] = ((46, 14, 1),) + tuple((None, u, 1) for u in pair)
        cases.update(LAB["record"](
            reverse, priority, readers, transfers=plans, arms=(arm,)
        )[arm])
    assert len(cases) == (9, 16, 25)[stage]
    return cases


def collect(priority, stage):
    result = {}
    pairs = [(110, 33), (186, 145)]
    if stage == 1:
        pairs.append((110, 79))
    if stage == 2:
        pairs = [(110, 215), (110, 79)]
    for readers in pairs:
        batch = harvest(False, priority, readers, stage)
        assert batch == harvest(True, priority, readers, stage)
        for tag, entry in batch.items():
            traces = entry.pop("front")
            assert set(map(int, traces)) == set(readers)
            if tag not in result:
                result[tag] = dict(entry, front=traces)
            else:
                assert entry == {k: v for k, v in result[tag].items() if k != "front"}
                if readers == (110, 79):
                    traces["via79"] = traces.pop("110")
                result[tag]["front"].update(traces)
    return result


if __name__ == "__main__":
    args = sys.argv[1:]
    create = args[-1:] == ["--record"]
    options = args[:-1] if create else args
    if not __debug__ or options not in ([], ["--next"], ["--earlier"]):
        raise SystemExit("Enable assertions. Use [--next | --earlier] [--record].")
    stage = ([], ["--next"], ["--earlier"]).index(options)
    data = [collect(False, stage), collect(True, stage)]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("partners.json.gz", "next.json.gz", "earlier.json.gz")[stage]
    if create:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest(), file.stat().st_size)

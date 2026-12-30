"""Replay ordinary Level 0 openings and make one purchase per fork through clearance."""

import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "loops.py"))
NATIVE = run_path(str(READ["WIRE"].parent / "acquire.py"))
from continuation import advance_reserved, reserve


def purchase(parent, source, q, reverse):
    grants = {source: q}
    trial = reserve(parent, grants)
    advance_reserved(trial, grants, reverse=reverse)
    assert trial.settled
    words = []
    for h in range(38):
        old = parent.words(h).tobytes()
        tape = trial.words(h).tobytes()
        assert tape.startswith(old)
        words.append(tape[len(old):].hex())
    return words


def collect():
    assert NATIVE["VERSION"] == "level_indexed_repair/0.1"
    result = []
    for case, sites in READ["openings"]():
        seed, stock, flag = case
        settings = NATIVE["prepare"](level=0, seed=seed, stock=stock,
                                     placement=1, reverse_priority=flag)
        parent = NATIVE["Settlement"](settings).advance()
        assert parent.settled
        assert {h for h in range(settings.sink) if settings.active[h]} == set(sites)
        for h, row in sites.items():
            assert [settings.near[h].tolist(), settings.priority[h].tolist(),
                    parent.words(h).tobytes().hex()] == row
        for q in READ["DOSES"]:
            rows = []
            for h in range(38):
                words = purchase(parent, h, q, False)
                assert words == purchase(parent, h, q, True)
                rows.append(words)
            result.append([case, q, rows])
        print(case, flush=True)
    return json.dumps(result, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a missing archive.")
    data = collect()
    path = READ["BOOKS"]
    if sys.argv[1:]:
        with path.open("xb") as dst:
            dst.write(lzma.compress(data))
    assert lzma.decompress(path.read_bytes()) == data
    print(path.stat().st_size, "compressed bytes")

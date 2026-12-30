"""Receive three distinct native OR replies to one launched bit at M."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))


def exposure(opening, vertices, gate, enabled, at_return=None):
    from continuation import reserve

    bank, loc, book = opening
    # Positions in this table are M (emitter), Z, L and R.
    sites = [loc(vertices[h]) for h in (2, 0, 1, 3)]
    run = reserve(bank, [])
    run.mask[:] &= 16
    fired = [False] * 4
    while not run.settled:
        old = [int(run.credit[h] + run.debit[h]) for h in sites]
        run.advance(limit=1)
        for n, h in enumerate(sites):
            if fired[n] or not enabled & (1 << n):
                continue
            fresh = run.words(h)[old[n] :]
            if n == 0:
                cue = int(run.credit[h] - bank.credit[h]) >= gate
            else:
                cue = any(b % 8 >= 3 and (int(b) // 8) & 1 for b in fresh)
            if cue:
                run.mask[h] |= 1 << n
                fired[n] = True
        if at_return is not None and (int(run.mask[sites[0]]) & 15) == 15:
            at_return(run)
            at_return = None
    return book(bank, run)


def capture():
    original = LAB["load"](HERE.parents[1] / "held.json.gz")
    vertices = original["vertices"]
    out = {"vertices": vertices, "samples": {}}
    for name, opening in LAB["openings"]().items():
        out["samples"][name] = {
            f"{gate}/{enabled}": exposure(opening, vertices, gate, enabled)
            for gate in (2, 40, 43)
            for enabled in ((15, 13, 11, 7, 14) if gate == 40 else (15,))
        }
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "sky.json.gz"
    if "--record" in sys.argv:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Three simultaneous returns and independent source withdrawals reproduced.")

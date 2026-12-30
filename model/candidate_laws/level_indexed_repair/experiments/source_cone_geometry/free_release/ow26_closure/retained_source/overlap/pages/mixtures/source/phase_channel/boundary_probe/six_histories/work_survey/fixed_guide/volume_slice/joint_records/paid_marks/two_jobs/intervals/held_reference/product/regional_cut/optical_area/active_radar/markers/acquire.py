"""Record two-way signal transfer on the untouched work traffic after the acknowledgement."""

import sys
import json
import gzip
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
load = LAB["load"]
FLAGS = (1, 2)


def run_shot(opening, vertices, caller, mirror, gate, dwell, mode):
    from continuation import reserve

    bank, loc, records = opening
    a, m = loc(vertices[caller]), loc(vertices[mirror])
    slots = (a, m)
    exposure = reserve(bank, [])
    if mode == "fresh":
        exposure.mask[:] &= 28
    full = [int(exposure.mask[x]) for x in slots]
    if mode == "notch":
        assert all(s == 31 for s in full)
    states = ["ready", "ready"]
    reports = [None, None]
    releases = [None, None]
    firsts = [None, None]
    counts = [0, 0]
    starts = [int(bank.credit[x]) for x in slots]
    while not exposure.settled:
        indexes = [int(exposure.debit[x] + exposure.credit[x]) for x in slots]
        for i, x in enumerate(slots):
            if states[i] == "armed":
                if mode == "notch":
                    exposure.mask[x] &= 31 - FLAGS[i]
                else:
                    exposure.mask[x] |= FLAGS[i]
        exposure.advance(limit=1)
        for i, x in enumerate(slots):
            for idx, byte in enumerate(exposure.words(x)[indexes[i] :], indexes[i] + 1):
                byte = int(byte)
                if byte % 8 < 3:
                    if states[i] == "armed" and firsts[i] is None:
                        assert bool((byte // 8) & FLAGS[i]) == (mode == "fresh")
                        firsts[i] = [idx, counts[i]]
                    continue
                counts[i] += 1
                if reports[i] is None and bool((byte // 8) & FLAGS[1 - i]) == (
                    mode == "fresh"
                ):
                    reports[i] = [idx, counts[i]]
            assert counts[i] == int(exposure.credit[x]) - starts[i]
            if firsts[i] is not None and states[i] == "armed":
                if mode == "notch":
                    exposure.mask[x] |= FLAGS[i]
                states[i] = "spent"
            if states[i] != "ready":
                continue
            if i == 0:
                fire = dwell != -2 and counts[i] >= gate
            else:
                fire = (
                    dwell >= 0
                    and reports[i] is not None
                    and counts[i] >= reports[i][1] + dwell
                )
            if fire:
                states[i] = "armed"
                releases[i] = [int(exposure.debit[x] + exposure.credit[x]), counts[i]]
    return dict(
        words=records(bank, exposure), cue=releases, issues=firsts, readings=reports
    )


def capture(mode):
    original = load(HERE.parents[1] / "held.json.gz")
    out = {"mode": mode, "vertices": original["vertices"], "samples": {}}
    for name, opening in LAB["openings"]().items():
        result = {}
        for a in range(4):
            for b in range(4):
                if a == b:
                    continue
                for gate in (2, 9):
                    for dwell in (0, 3, -1, -2) if gate == 2 else (0, 3):
                        row = run_shot(
                            opening, original["vertices"], a, b, gate, dwell, mode
                        )
                        result[f"{a}/{b}/{gate}/{dwell}"] = row
        out["samples"][name] = result
    return out


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--fresh"}:
        raise SystemExit("Enable assertions.")
    mode = "fresh" if "--fresh" in sys.argv else "notch"
    data = capture(mode)
    target = HERE / (mode + ".json.gz")
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(mode, "marker round trips on eight preparations reproduced.")

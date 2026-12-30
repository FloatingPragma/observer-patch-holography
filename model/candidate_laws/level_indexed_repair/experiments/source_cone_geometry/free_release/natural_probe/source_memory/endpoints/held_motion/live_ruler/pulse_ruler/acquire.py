"""Use ordinary paid contacts to range a source from the free flight's actual cuts."""

import argparse
from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "differential" / "radar" / "live.py"))
N, CLOCK, LIVE = (LAB[k] for k in ("N", "CLOCK", "LIVE"))


def depth(chart, origin):
    distances = {origin: 0}
    todo = deque([origin])
    while todo:
        u = todo.popleft()
        for v in chart[u][0]:
            if v in chart and v not in distances:
                distances[v] = distances[u] + 1
                todo.append(v)
    return distances


def pulse(cut, chart, caller, mirror, grants, mode):
    funded = N["reserve"](cut, grants)
    plain = N["reserve"](cut, grants)
    N["advance_reserved"](funded, grants, limit=0)
    N["advance_reserved"](plain, grants, limit=0)
    funded.mask[:] &= 28
    funded.mask[caller] |= 1
    start = {h: int(cut.credit[h] + cut.debit[h]) for h in (caller, mirror)}
    read_at = start.copy()
    observed = turns = ticks = 0
    opened = armed = emitted = False
    pilot = max(i for i, h in enumerate(chart[caller][1]) if h in chart) + 3
    while not funded.settled:
        funded.advance(limit=1)
        plain.advance(limit=1)
        journals = {}
        for h in start:
            tape = funded.words(h)
            journals[h] = tape[read_at[h] :].tobytes()
            read_at[h] = len(tape)
        for b in journals[mirror]:
            if not opened and b % 8 >= 3 and b & 8:
                opened = True
            elif opened and b % 8 < 3:
                turns += 1
        if opened and not armed and mode != "mute" and (mode != "wait" or turns >= 3):
            funded.mask[mirror] |= 2
            armed = True
        for b in journals[caller]:
            if b % 8 < 3 and b & 8:
                emitted = True
            if not emitted:
                continue
            if b % 8 >= 3 and b & 16:
                observed = True
            if b % 8 == pilot:
                ticks += 1
        if (
            observed and ticks >= 1 and any(b % 8 == pilot for b in journals[caller])
        ) or ticks >= 8:
            break
    words = LIVE["pages"](cut, funded, chart)
    ordinary = LIVE["pages"](cut, plain, chart)
    assert set(words) == set(ordinary)
    strip = bytes(i & 231 for i in range(256))
    assert all(
        bytes.fromhex(words[h]).translate(strip)
        == bytes.fromhex(ordinary[h]).translate(strip)
        for h in words
    )
    return dict(
        caller=caller,
        mirror=mirror,
        mode=mode,
        start={str(h): [int(cut.credit[h]), int(cut.debit[h])] for h in start},
        words=words,
    )


def run():
    chart, sites, _, states = CLOCK["specimens"](2)
    source = sites[2]
    assert source == 276
    grants = {h: 24 for h, dist in depth(chart, source).items() if dist <= 6}
    out = {}
    for name in ("blank", "direct", "268/1", "26/1", "blank/heard", "direct/heard"):
        responded = name.endswith("/heard")
        bank = states[name.removesuffix("/heard")][2]
        if responded:
            bank = CLOCK["release"](bank, 268, 1)
        launches = (283, 286, 268) if responded else (258, 440)
        for q in launches:
            science = N["reserve"](bank, {q: 1})
            N["advance_reserved"](science, {q: 1}, limit=0)
            untracked = CLOCK["release"](bank, q, 1)
            whole = LIVE["pages"](bank, untracked, chart)
            path, _ = LIVE["R"]["flight"](whole, q, chart, bank.a.sink)
            record = dict(flight=whole, cuts=[])
            out[f"{name}:{q}"] = record
            for i, h in enumerate([q] + [v for _, _, v in path[:2] if v in chart]):
                before = LIVE["pages"](bank, science, chart)
                assert LIVE["R"]["flight"](before, q, chart, bank.a.sink)[0] == path[:i]
                cuts = []
                if h != source:
                    for caller, mirror in ((source, h), (h, source)):
                        cuts.append(pulse(science, chart, caller, mirror, grants, "on"))
                record["cuts"].append(dict(site=h, prefix=before, pulses=cuts))
                if i < len(path) and i < 2:
                    old = science.debit[h]
                    while science.debit[h] == old:
                        science.advance(limit=1)
            science.advance()
            assert LIVE["pages"](bank, science, chart) == whole
    bank = states["direct"][2]
    controls = []
    for u, v in ((276, 283), (283, 276), (276, 258), (258, 276)):
        for mode in ("on", "wait", "mute", "scarce"):
            controls.append(
                pulse(bank, chart, u, v, grants if mode != "scarce" else {u: 1}, mode)
            )
    return dict(grants=grants, trials=out, controls=controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    CLOCK["LAB"]["archive"](HERE / "pulses.json.gz", run(), opts.record)
    print("Checked both directions at the free-flight cuts and the response controls.")

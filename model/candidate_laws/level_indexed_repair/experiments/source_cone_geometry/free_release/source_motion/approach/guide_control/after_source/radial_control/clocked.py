"""Bracket the paid probe's own contacts with retired local clock payments."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE / "acquire.py"))
RIG = run_path(str(HERE.parent / "timed_circuit/acquire.py"))
TURNS = 19


def measure(stage, paths, h, landmarks, loc, register, words, clock):
    from continuation import reserve, advance_reserved

    c, p, y, f, o = landmarks
    by_short = {int(k) % 10**6: int(k) for k in paths}
    near = paths[by_short[15]]
    far = paths[by_short[788132]]
    triples = [z[-3:] for z in (near, far)]
    selectors = (25, 788046)
    stations = {}
    pilots = []
    for i, (prev, mid, reference) in enumerate(triples):
        (driver,) = [v for v in register(prev)["doors"] if v % 10**6 == selectors[i]]
        pilots.extend([driver, reference])
        (other,) = set(register(mid)["doors"]) - {prev, reference}
        assert other in register(triples[1 - i][2])["doors"]
        stations.update({prev: driver, mid: reference, other: triples[1 - i][2]})
    assert len(set(pilots)) == 4 and all(
        not set(register(m)["doors"]).intersection(pilots) for m in pilots
    )
    original = {j: int(stage.stock[loc(j)]) for j in pilots}
    funding = {loc(j): 3 * TURNS + 1 - original[j] for j in pilots}
    run = reserve(stage, {**funding, loc(h): 1})
    advance_reserved(run, funding, limit=0)
    sent = False
    arrived = False
    count = 0
    while not run.settled:
        prior_p = sum(clock(run, p))
        prior_y = sum(clock(run, y))
        RIG["advance_clocks"](run, loc, register, clock, pilots)
        for b in run.words(loc(p))[prior_p:]:
            op = int(b) % 8
            if op >= 3 and register(p)["incoming"][op - 3] == stations[p]:
                count += 1
        for b in run.words(loc(y))[prior_y:]:
            op = int(b) % 8
            if op < 3:
                recv = register(y)["doors"][op]
                assert sent and not arrived and recv in {p, f, o}
                RIG["retire"](run, loc(recv))
                arrived = True
        if count == 3 and not sent:
            advance_reserved(run, [loc(h)], limit=0)
            sent = True
    assert sent and arrived and count == TURNS
    for j, stock in original.items():
        if not stock:
            RIG["retire"](run, loc(j))
        assert run.stock[loc(j)] == stock
    fresh = words(stage, run)
    return dict(
        prior={s: bytes(stage.words(loc(int(s)))).hex() for s in fresh},
        words=fresh,
        drivers=pilots,
        clocks=stations,
        restored=original,
    )


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Enable assertions.")
    panel = {str(w): NATIVE["acquire"](w, 0, timed=measure) for w in (14, 18)}
    for box in panel.values():
        for rows in box["trials"].values():
            for src in rows.values():
                for r in src["trials"].values():
                    del r["survey"]
    raw = json.dumps(panel, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "clocked.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as fp:
            fp.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Four paid clocks recorded each probe and all controls on both collars.")

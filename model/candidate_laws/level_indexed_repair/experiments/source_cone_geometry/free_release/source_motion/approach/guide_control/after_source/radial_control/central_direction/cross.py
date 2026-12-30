"""Buy all cross ranges between the two approaches on the same two-job detection cut."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))


def acquire(width):
    def shot(stage, paths, h, landmarks, loc, register, words, clock):
        from continuation import reserve, advance_reserved

        ref = next(k for k in paths if k % 10**6 == 788132)
        c, _, y, _, _ = landmarks
        members = [c, *paths[15][-3:-1], *paths[ref][-3:-1]]
        assert len(set(members)) == 5
        occ = int(stage.stock[loc(c)])
        assert occ in (0, 1)
        hit = reserve(stage, [loc(h)])
        advance_reserved(hit, [loc(h)], limit=0)
        while not hit.settled and clock(hit, y)[1] == clock(stage, y)[1]:
            hit.advance(limit=1)
        watched = set(members).union(*(register(i)["doors"] for i in members))
        local = {str(i): [int(hit.hand[loc(i)]), *clock(hit, i)] for i in watched}

        def buy(buyer, dose):
            pool = [loc(j) for j in paths if j != h]
            if not occ:
                pool.append(loc(c))
            if buyer is not None:
                pool.extend([loc(buyer)] * dose)
            end = reserve(hit, pool)
            advance_reserved(end, pool)
            assert end.settled and end.remaining == {loc(c): 1}
            return words(hit, end)

        return dict(
            members=members,
            local=local,
            flight=words(stage, hit),
            zero=buy(None, 0),
            columns={str(n): {str(u): buy(u, n) for u in members} for n in (96, 192)},
        )

    box = BASE["acquire"](width, 0, timed=shot, timed_after_two=True)
    for mode, sources in list(box["trials"].items()):
        box["trials"][mode] = {
            occ: {k: v["timing"] for k, v in arm["trials"].items() if "timing" in v}
            for occ, arm in sources.items()
        }
    return box


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    raw = json.dumps(
        {str(w): acquire(w) for w in (14, 18)}, sort_keys=True, separators=(",", ":")
    ).encode()
    p = HERE / "cross.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("All cross-fork jobs and original probe records reproduced.")

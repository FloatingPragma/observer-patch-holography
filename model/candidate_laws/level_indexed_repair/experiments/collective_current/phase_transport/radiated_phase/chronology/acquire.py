"""Acquire local tickets joining the three receivers of the same finite pulse."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "acquire.py"))
LAYOUT = RIG["RIG"]


def acquire(delay, arm):
    bank, coord, _ = RIG["WIDE"](44, False)
    opening = bank.a
    ids, _, contacts = LAYOUT["layout"](202)
    centre = coord[LAYOUT["CENTRE"]]
    motor = coord[contacts(LAYOUT["CENTRE"])[1]]
    source_mark = 3 + list(opening.priority[centre]).index(motor)
    if delay:
        while source_mark not in bank.words(centre):
            bank.advance(limit=1)
    for side in LAYOUT["ARMS"][arm]:
        path = LAYOUT["PATHS"][side]
        for first, target in zip(path, path[1:]):
            ticket = RIG["BASE"]["PAY"](bank, coord[first])
            assert tuple(map(int, ticket[:2])) == (ids[first], ids[target])
    bank.advance(limit=64)
    central_home = ids[LAYOUT["CENTRE"]] // 2
    homes = LAYOUT["LAB"]["discs"]["region"]["region"](central_home, 17)

    def name(k):
        if k == opening.sink:
            return -1
        return 2 * int(opening.names[k // 2]) + int(k % 2)

    result = {}
    for k in coord.values():
        u = name(k)
        if u // 2 not in homes:
            continue
        result[u] = dict(
            issues=[name(n) for n in opening.near[k]],
            payers=[name(n) for n in opening.priority[k]],
            book=bank.words(k).tobytes().hex(),
        )
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    archive = {f"{delay}/{arm}": acquire(delay, arm)
               for delay in (0, 1) for arm in ("blank", "both")}
    raw = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw

"""Two ordinary return paths and a native report to the original donor."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from engine import VERSION, Settlement, prepare
from reference import run


def setup(h, k, r, paired, seed, reverse, mode):
    a = prepare(level=0, stock=1, placement=1, seed=seed, reverse_priority=reverse)
    a = replace(a, bea=h)

    def port(at, to):
        return a.near[at].tolist().index(to)

    a.stock[0] += 1
    a.stock[h] += int(paired)
    a.hand[0] = port(0, h)
    a.hand[h] = (port(h, 0) + 1) % 3
    for i, duration in enumerate((k, r)):
        c = a.near[h, (a.hand[h]+i) % 3].item()
        a.hand[c] = (port(c, h) + 1 - duration) % 3
        for leaf in a.near[c]:
            if leaf != h:
                a.hand[leaf] = port(leaf, c)
        if i == 0 and mode == "tag" and not a.mask[c]:
            old = a.sources.index(26)
            a.sources[old] = c
            a.mask[c], a.mask[26] = a.mask[26], 0
    if mode == "silent":
        a.mask[:] = 0
    return a


def capture(reference=False):
    cases = []
    for settings in product((11, 5, 3), (1,) if reference else (1, 2, 3),
                            (1, 2, 3), (False,) if reference else (False, True),
                            (1477, 31091), (False, True), ("ordinary", "tag", "silent")):
        a = setup(*settings)
        if reference:
            a.hand[a.bea] = (a.hand[a.bea] + 1) % 3
        bank = Settlement(a).advance()
        second = Settlement(a).advance(reverse=True)
        assert VERSION == "level_indexed_repair/0.1" and bank.settled and second.settled
        assert second.fingerprint() == bank.fingerprint()
        for name, value in run(a).items():
            assert np.array_equal(value, getattr(bank, name)), name
        books = {str(i): [a.near[i].tolist(), a.priority[i].tolist(), bank.words(i).tobytes().hex()]
                 for i in range(a.sink) if a.active[i]}
        cases.append([settings, bank.fingerprint(), books, [
            bank.front[j, :bank.credit[u]].tolist() for j, u in enumerate((0, a.bea))
        ]])
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--capture"]):
        raise SystemExit("Enable assertions. Use --capture only for a new archive.")
    for name in ("echo", "reference"):
        cases = capture(name == "reference")
        raw = json.dumps(cases, separators=(",", ":"), sort_keys=True).encode()
        file = HERE / (name + ".json.gz")
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
        print(len(cases), sha256(raw).hexdigest(), file.stat().st_size)

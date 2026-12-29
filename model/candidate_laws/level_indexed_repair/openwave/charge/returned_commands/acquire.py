"""Two purchased returns on a genuine catcher and a source-off copy of its guide."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
D = runpy.run_path(str(HERE / "design.py"))
OLD = runpy.run_path(str(D["SOLO"] / "acquire.py"))
S, MOUNT = OLD["S"], OLD["MOUNT"]
NATIVE = OLD["LAB"]["NATIVE"]
PATTERNS = ("AB", "BA", "B", "AAB", "AAAB")


def acquire(width):
    mesh, ids, stocks = MOUNT["apparatus"](width)
    base, cases = D["panel"]()
    old = D["load"](D["SOLO"] / "books.json.gz")
    ring = base["ring"]
    src = ring[2]
    result = []
    for pr in range(2):
        priority = mesh.priority
        if pr:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        rows = {}
        for target, (j, key, branch) in cases.items():
            active = {*ring, target}
            w = [ids[u] for u in [*ring, target]]
            choices = D["commands"](ring, j)
            for armed in ("caught", "blank"):
                hands = np.zeros_like(mesh.hand)
                hands[[ids[u] for u in ring]] = tuple(map(int, key))
                hands[ids[src]] = {"A": 2, "B": 0, "C": 1}[branch]
                bank = S.Settlement(
                    replace(mesh, stock=stocks, hand=hands, priority=priority)
                ).advance()
                if armed == "caught":
                    bank = S.reserve(bank, [ids[src]])
                    S.advance_reserved(bank, [ids[src]])
                opening = NATIVE["delta"](bank, np.zeros_like(bank.credit))
                assert opening == (
                    old[pr]["rows"][key][branch] if armed == "caught" else {}
                )
                rows[f"{target}/{armed}"] = dict(
                    opening=opening,
                    startingJob=OLD["first_job"](bank, ids, target),
                    runs={},
                )
                patterns = PATTERNS if armed == "caught" else ("AB", "BA")
                for pattern in patterns:
                    words = "A" + pattern
                    grants = [site for letter in words for site in choices[letter]]
                    trial = S.reserve(bank, Counter(ids[u] for u in grants))
                    stages = []
                    for letter in words:
                        before = NATIVE["counts"](trial)
                        for station in choices[letter]:
                            S.advance_reserved(trial, [ids[station]], limit=0)
                            u = station
                            while u in active and trial.stock[ids[u]] > 1:
                                door = int(trial.hand[ids[u]])
                                assert NATIVE["mounted"](trial, [ids[u]]) == 0
                                u = S.chart(u)[door]
                        assert np.all(trial.stock[w] <= 1)
                        pages = NATIVE["delta"](trial, before)
                        job = OLD["first_job"](trial, ids, target)
                        stages.append(dict(words=pages, job=job))
                    assert not trial.remaining
                    rows[f"{target}/{armed}"]["runs"][pattern] = stages
        result.append(rows)
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    result = acquire(3)
    assert result == acquire(6)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Six genuine catches and six blank controls reproduced on both collars and both priorities."
    )

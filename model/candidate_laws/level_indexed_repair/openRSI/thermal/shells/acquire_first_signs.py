"""Native comparisons for FIRST_SIGNS_PLAN.md and the corrected THIRD_SIGN_PLAN.md."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PLANS = {
    1225: (
        "FIRST_SIGNS",
        "c930d9b6eddefb0cb4914ed06cd26d06609bbf42fa3f20e22d9c4a656db8c61d",
    ),
    1352: (
        "THIRD_SIGN",
        "e2b8a4616e9097d01b4264b04337d7e6c66712af8131d934fa52b4f7de999b42",
    ),
}


def acquire(c):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import advance_reserved, reserve
    from engine import Settlement
    from opening import prepare

    def section(bank, program, reverse):
        part = reserve(bank, Counter(v for arm in program for v in arm))
        shots = []
        for grants in program:
            cut = part.credit + part.debit
            advance_reserved(part, grants, reverse=reverse)
            assert part.settled
            touched = np.flatnonzero(part.credit + part.debit > cut)
            shots.append(
                [
                    [int(v), part.words(int(v))[cut[v] :].tobytes().hex()]
                    for v in touched
                ]
            )
        assert not part.remaining
        return part, shots

    archive = []
    for rev in (False, True):
        mesh = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        leaves = tuple(map(int, mesh.near[c]))
        sites = [c, *leaves]
        ports = [int(w) for i in leaves for w in mesh.near[i] if w != c]
        far = [int(mesh.near[u, mesh.hand[u]]) for u in ports]
        assert len(set(sites + ports + far)) == 16
        for reverse in (False, True):
            panel = []
            for setting in product(range(3), repeat=4):
                x = leaves[setting[0] - 1]
                if mesh.near[x, setting[sites.index(x)] - 1] == c:
                    continue
                for extra in [False, True] if c == 1225 else [False]:
                    stock = mesh.stock.copy()
                    stock[ports + far] = 0
                    if extra:
                        stock[1457] = 1
                    hand = mesh.hand.copy()
                    hand[sites] = setting
                    start = Settlement(replace(mesh, stock=stock, hand=hand))
                    start.advance(reverse=reverse)
                    assert start.settled and not len(start.tape)
                    bank, warm = section(
                        start, [(u,) for u in leaves for _ in range(2)], reverse
                    )
                    trials = []
                    for direction in (1, -1) if c == 1225 else (1,):
                        for p in range(3):
                            order = tuple(
                                leaves[(p + direction * j) % 3] for j in range(3)
                            )
                            for paired in (False, True) if c == 1225 else (True,):
                                program = (
                                    [(u, u) for u in order]
                                    if paired
                                    else [(u,) for u in order for _ in range(2)]
                                )
                                _, words = section(bank, program, reverse)
                                trials.append([order, paired, words])
                    if c == 1352:
                        _, words = section(bank, [(c, c, c)], reverse)
                        trials.append([[c], True, words])
                    panel.append([setting, extra, warm, trials])
            if reverse:
                assert archive[-1] == [rev, panel]
            else:
                archive.append([rev, panel])
            print(c, "Reversed priority, traversal", rev, reverse, flush=True)
    return archive


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only missing archives.")
    for c in (1352, 1225):
        name, digest = PLANS[c]
        assert sha256((HERE / (name + "_PLAN.md")).read_bytes()).hexdigest() == digest
        raw = json.dumps(acquire(c), separators=(",", ":")).encode()
        path = HERE / (name.lower() + ".json.gz")
        print(len(raw), sha256(raw).hexdigest(), flush=True)
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw

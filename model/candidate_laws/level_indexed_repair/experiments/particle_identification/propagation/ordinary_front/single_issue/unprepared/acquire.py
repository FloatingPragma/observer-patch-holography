"""Replay prompt routes, seeded ordinary hands and exact short-shell cohorts."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PATHS = run_path(str(HERE / "paths.py"))
BASE = run_path(str(HERE.parents[1] / "work/acquire.py"))
S = PATHS["SOURCE"]


def take(level):
    op = BASE["prepare"](level)
    public = {2 * i + j: 2 * int(h) + j for i, h in enumerate(op.names) for j in (0, 1)}
    ids = {u: i for i, u in public.items()}
    charts, result = {}, {}
    for radius in (4, 12):
        doors, depths = PATHS["chart"](level, radius)
        drains = {u for u in depths if not op.active[ids[u]]}
        assert S not in drains
        base = np.zeros_like(op.stock)
        for u, t in depths.items():
            if u in drains:
                continue
            i = ids[u]
            base[i] = int(t < radius)
            charts[u] = [
                [public.get(j) for j in sides] for sides in (op.near[i], op.priority[i])
            ]
            if t < radius:
                assert charts[u][0] == [None if v in drains else v for v in doors[u]]
        limit = radius + 4

        def shot(hands, bit=1, grant=1):
            stocks = base.copy()
            stocks[ids[S]] += grant
            mask = np.zeros_like(op.mask)
            mask[ids[S]] = bit
            bank = BASE["Settlement"](
                replace(op, stock=stocks, mask=mask, hand=hands)
            ).advance(limit=limit)
            i = ids[S]
            cursor = Counter()
            words = bytearray()
            for _ in range(int(bank.debit.sum())):
                w = int(bank.words(i)[cursor[i]])
                cursor[i] += 1
                assert (w & 7) < 3
                words.append(w)
                i = int(op.near[i, w & 7])
                if i == op.sink:
                    break
                r = int(bank.words(i)[cursor[i]])
                cursor[i] += 1
                words.append(r)
                assert (r & 7) in (3, 4, 5) and w >> 3 == r >> 3
            assert len(words) == bank.debit.sum() + bank.credit.sum()
            return words.hex()

        def preset(choices):
            hands = op.hand.copy()
            for u, k in choices:
                hands[ids[u]] = k
            return shot(hands)

        drafts = {}
        if radius == 4:
            for choices, _, _ in PATHS["cases"](doors, depths, drains, radius, limit):
                key = "".join(str(k) for _, k in choices)
                assert key not in drafts
                drafts[key] = preset(choices)
        elif level == 202:
            for choices, u, t in PATHS["cases"](doors, depths, drains, radius, radius):
                if t == radius and depths[u] == radius and u not in drains:
                    key = "".join(str(k) for _, k in choices)
                    drafts[key] = preset(choices)
        count = 2048 if level == 202 and radius == 12 else 64
        seeded = []
        for seed in range(1477, 1477 + count):
            hands = np.random.default_rng(seed).integers(
                3, size=op.sink + 1, dtype=np.int32
            )
            if seed == 1477:
                assert np.array_equal(op.hand, hands)
            seeded.append(shot(hands))
        result[radius] = dict(
            drains=sorted(drains),
            representatives=drafts,
            seeded=seeded,
            blank=shot(op.hand, grant=0),
            erased=shot(op.hand, bit=0),
        )
    return dict(charts=charts, radii=result)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing archives.")
    for level in (5, 4, 202):
        raw = json.dumps(take(level), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(level, "native books reproduced", flush=True)

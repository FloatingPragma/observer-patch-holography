"""Record two-step flag surveys and unassisted continuations on official charts."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from geometry import Settlement, star  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402
from opening import prepare  # noqa: E402


def acquire(level):
    base = prepare(level, stock=1)
    loc = {h: i for i, h in enumerate(base.names)}
    rings, roster, queries, free = {}, {}, {}, {}

    def physical(u):
        if u < 0 or u == base.sink:
            return None
        return 2 * base.names[u // 2] + u % 2

    def records(bank):
        words = {}
        for u in map(int, np.flatnonzero(bank.credit + bank.debit)):
            station = physical(u)
            words[station] = bank.words(u).tobytes().hex()
            if station not in roster:
                roster[station] = [
                    [physical(int(i)) for i in side[u]]
                    for side in (base.near, base.priority)
                ]
        return words

    for v in range(12):
        cycle, ring, outlets = star(level, v)
        if not all(h in loc for h in ring + outlets):
            continue
        sites = [2 * loc[h] for h in ring]
        assert all(base.active[u] and base.active[u + 1] for u in sites)
        rings[v] = [cycle, ring]
        probes = {u + lane: 1 if lane == 0 else 3 for u in sites for lane in (0, 1)}
        for signs in product((-1, 1), repeat=2):
            hands = np.zeros_like(base.hand)
            for lane, sign in enumerate(signs):
                for j, u in enumerate(sites):
                    target = sites[(j + sign) % 5] + 1 - lane
                    hands[u + lane] = base.near[u + lane].tolist().index(target)
            for j, u in enumerate(sites):
                stock = base.stock.copy()
                stock[u] += 1
                mesh = replace(
                    base, hand=hands, stock=stock, mask=np.zeros_like(base.mask)
                )
                bank = Settlement(mesh).advance(limit=2)
                assert bank.debit.sum() == bank.credit.sum() == 2
                probed = reserve(bank, probes)
                advance_reserved(probed, probes, limit=2)
                signs_text = "".join("+" if s == 1 else "-" for s in signs)
                key = f"{v}/{j}/{signs_text}"
                queries[key] = records(probed)
                if signs[0] == signs[1]:
                    bank.advance(limit=10)
                    free[key] = records(bank)
    return dict(
        homes=len(loc),
        holes=sum(not f for f in base.active[: base.sink : 2]),
        rings=rings,
        roster=roster,
        queries=queries,
        free=free,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for level in (1, 4, 202):
        data = acquire(level)
        assert sorted(data["rings"]) == ([0] if level == 202 else list(range(12)))
        raw = json.dumps(
            data, sort_keys=True, separators=(",", ":"), default=int
        ).encode()
        path = HERE / f"level-{level}.json.gz"
        if sys.argv[1:]:
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(
            f"Level {level}: {len(data['queries'])} two-step surveys and {len(data['free'])} free continuations.",
            flush=True,
        )

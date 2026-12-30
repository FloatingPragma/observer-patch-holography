"""Launch through the measured catcher tag on each continuing native ring."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PAIR = (
    HERE.parents[2]
    / "experiments/particle_identification/photon/static_response/target_work/paired_releases"
)
LAB = run_path(str(PAIR / "acquire.py"))
S = LAB["S"]


def capture(width, original):
    mesh, ids, _ = LAB["LAB"]["LAB"]["apparatus"](width)
    sites = original["sites"]
    enrolled = [ids[u] for u in sites]
    ring = enrolled[:6]
    hand = np.zeros_like(mesh.hand)
    for i, u in enumerate(sites[6:12]):
        hand[ids[u]] = S.chart(u).index(sites[12 + 2 * i])
        for v in sites[12 + 2 * i : 14 + 2 * i]:
            hand[ids[v]] = S.chart(v).index(u)
    resident = np.zeros_like(mesh.stock)
    resident[ring] = 1

    def words(bank, prefix):
        used = bank.credit + bank.debit
        delta = used - prefix
        assert int(delta.sum()) == sum(int(delta[i]) for i in enrolled)
        return {
            str(k): bank.words(i)[prefix[i] :].tobytes().hex()
            for k, i in enumerate(enrolled)
            if delta[i]
        }

    collected = []
    for n, opening in enumerate(product(range(3), repeat=6)):
        hand[ring] = opening
        panel = []
        for u in range(6):
            stock = resident.copy()
            stock[ring[u]] += 1
            first = S.Settlement(replace(mesh, hand=hand.copy(), stock=stock)).advance()
            assert first.settled
            prefix = first.credit + first.debit
            assert words(first, np.zeros_like(prefix)) == original["singles"][n][u]
            (catch,) = np.flatnonzero(first.credit[enrolled[6:12]])
            tag = int(catch) % 3
            deliveries = []
            for source in (tag, tag + 3):
                bid = ring[source]
                next_bank = S.reserve(first, [bid])
                S.advance_reserved(next_bank, [bid])
                assert next_bank.funding_log[bid, int(prefix[bid])] == (1,)
                assert (
                    next_bank.settled
                    and not next_bank.remaining
                    and not next_bank.stock[mesh.sink]
                )
                deliveries.append(words(next_bank, prefix))
            panel.append(deliveries)
        collected.append(panel)
    return collected


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    original = json.loads(gzip.decompress((PAIR / "books.json.gz").read_bytes()))
    result = capture(4, original)
    assert result == capture(6, original)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "continuations.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Every first and continuing flight reproduced on collar widths four and six.")


if __name__ == "__main__":
    main()

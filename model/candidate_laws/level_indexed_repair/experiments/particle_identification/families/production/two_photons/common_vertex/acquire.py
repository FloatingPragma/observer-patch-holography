"""Repeat the opposed-source exposures with staggered funding and a fresh local substitute."""

from dataclasses import replace
import gzip
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
PAIR = PI / "photon/static_response/target_work/paired_releases"
LAB = run_path(str(PAIR / "acquire.py"))["LAB"]
S = LAB["S"]


def acquire(width):
    original = json.loads(gzip.decompress((PAIR / "books.json.gz").read_bytes()))
    sites = original["sites"]
    mesh, ids, _ = LAB["LAB"]["apparatus"](width)
    stations = np.array([ids[h] for h in sites])
    ring = stations[:6]
    cold = np.zeros_like(mesh.stock)
    cold[ring] = 1
    initial = np.zeros_like(mesh.hand)
    for i in range(6):
        initial[stations[i + 6]] = S.chart(sites[i + 6]).index(sites[12 + 2 * i])
        for u in sites[12 + 2 * i : 14 + 2 * i]:
            initial[ids[u]] = S.chart(u).index(sites[6 + i])

    def opening(hands, grants):
        stock = cold.copy()
        for i in grants:
            stock[ring[i]] += 1
        return S.Settlement(replace(mesh, stock=stock, hand=hands.copy()))

    def words(bank):
        return {
            str(i): bank.words(h).tobytes().hex()
            for i, h in enumerate(stations)
            if bank.credit[h] + bank.debit[h]
        }

    indices = list(combinations_with_replacement(range(6), 2))
    output = {}
    for n, setting in enumerate(product(range(3), repeat=6)):
        initial[ring] = setting
        for a in range(3):
            b = a + 3
            together = opening(initial, [a, b])
            encounter = None
            while not together.settled:
                together.advance(limit=1)
                double = np.flatnonzero(together.stock[ring] == 3)
                if not double.size or encounter is not None:
                    continue
                (v,) = map(int, double)
                assert np.array_equal(
                    together.stock, cold + 2 * (np.arange(len(cold)) == ring[v])
                )
                prefix = words(together)
                substitutes = []
                for dose in (1, 2):
                    local = opening(together.hand, [v] * dose).advance()
                    assert local.settled and not local.stock[mesh.sink]
                    substitutes.append(words(local))
                encounter = dict(worker=v, prefix=prefix, substitutes=substitutes)
            assert words(together) == original["pairs"][n][indices.index((a, b))]
            assert not together.stock[mesh.sink]
            if encounter:
                # Price both the actual deposits and each silent alternative on independent forks.
                encounter["assays"] = [
                    LAB["challenge"](together, ids, h) for h in sites[6:12]
                ]
            separated = []
            for first, second in ((a, b), (b, a)):
                single = opening(initial, [first]).advance()
                assert single.settled and words(single) == original["singles"][n][first]
                bank = S.reserve(single, [ring[second]])
                S.advance_reserved(bank, [ring[second]])
                assert bank.settled and not bank.stock[mesh.sink]
                separated.append(words(bank))
            output[f"{n}/{a}"] = [encounter, separated]
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    result = acquire(4)
    assert result == acquire(6)
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "controls.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(len(result), "matched source pairs and local controls at both widths")

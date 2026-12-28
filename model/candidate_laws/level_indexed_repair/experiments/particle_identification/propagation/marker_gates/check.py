"""Read two marker operations on one freely travelling surplus."""

from dataclasses import replace
from functools import cache
from itertools import product
from pathlib import Path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from sphere202 import front_opening, distances, peers, Settlement

PATH = [2035, 1940, 1943, 1938, 1581, 1592]
PRESETS = ("00", "10", "01", "20", "02", "11", "22", "12", "21")


@cache
def instrument(radius):
    mesh, loc = front_opening(radius)
    stock = mesh.active.astype(np.int32)
    stock[loc(PATH[0])] += 1
    hand = np.zeros_like(mesh.hand)
    for u, v in zip(PATH, PATH[1:]):
        hand[loc(u)] = peers(u).index(v)
    return replace(mesh, stock=stock, hand=hand), loc


def run(radius, launch, preset):
    mesh, loc = instrument(radius)
    masks = np.zeros_like(mesh.mask)
    for u, label in zip((PATH[0], PATH[1], PATH[3]), (launch, *map(int, preset))):
        masks[loc(u)] = label
    bank = Settlement(replace(mesh, mask=masks))
    for _ in range(7):
        bank.advance(limit=1)
        if bank.credit[loc(PATH[-1])]:
            break
    assert int(bank.debit.sum()) == int(bank.credit.sum()) == 5
    return {u: bank.words(loc(u)).tobytes().hex() for u in PATH}


def acquire():
    trials = {}
    for launch, preset in product(range(32), PRESETS):
        first = run(16, launch, preset)
        assert first == run(17, launch, preset)
        trials[f"{launch}-{preset}"] = first
    return dict(path=PATH, rosters={u: peers(u) for u in PATH}, trials=trials)


def score(raw):
    path = raw["path"]
    rosters = raw["rosters"]
    outputs = {}
    for key, words in raw["trials"].items():
        launch, preset = key.split("-")
        x = int(launch)
        first, second = map(int, preset)
        books = [bytes.fromhex(words[str(u)]) for u in path]
        assert [len(b) for b in books] == [1, 2, 2, 2, 2, 1]
        for i, (u, v) in enumerate(zip(path, path[1:])):
            payment = books[i][-1]
            receipt = books[i + 1][0]
            assert payment & 7 == rosters[str(u)].index(v)
            assert receipt & 7 == sorted(rosters[str(v)]).index(u) + 3
            assert (payment >> 3) == (receipt >> 3)
        middle, end = books[2][0] >> 3, books[-1][0] >> 3
        assert (middle, end) == (x | first, x | first | second)
        outputs[x, preset] = (middle, end)
    assert all(outputs[x, "12"][1] == outputs[x, "21"][1] for x in range(32))
    assert sum(outputs[x, "12"][0] != outputs[x, "21"][0] for x in range(32)) == 24
    assert len({outputs[x, "12"][1] for x in range(32)}) == 8
    assert all(outputs[x, "10"] == outputs[x, "11"] for x in range(32))
    assert all(outputs[x, "20"] == outputs[x, "22"] for x in range(32))
    return {
        "trials": len(outputs),
        "inputsDistinguishingFirstAction": 24,
        "inputsDistinguishingFinalOrder": 0,
        "distinctFinalMasksWithBoth": 8,
    }


if __name__ == "__main__":
    archive = HERE / "books.json.gz"
    if "--acquire" in sys.argv:
        data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
        if "--write" in sys.argv:
            archive.write_bytes(gzip.compress(data, mtime=0))
        else:
            assert data == gzip.decompress(archive.read_bytes())
    with gzip.open(archive, "rt") as stream:
        print(score(json.load(stream)))

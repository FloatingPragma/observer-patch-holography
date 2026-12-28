"""Read a freely paying source and two actual collector-facing outputs."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "exchange" / "memory"))
from native import (  # noqa: E402
    DETECTORS,
    DRAIN,
    Settlement,
    advance_reserved,
    geometry,
    hands_for,
    reserve,
)

EMITTER = 1285
SEEDS = (1666, 1308)


def take(radius, door, seed, protocol, mark):
    mesh, loc, near = geometry(radius)
    hands = mesh.hand.copy()
    for u, k in hands_for(near, 42).items():
        hands[loc[u]] = k
    for u in DETECTORS:
        hands[loc[u]] = next(k for k, v in enumerate(near[u]) if v // 2 == DRAIN)
    hands[loc[EMITTER]] = door
    mask = mesh.mask.copy()
    mask[loc[seed]] = mark
    groups = {
        "dark": [[]],
        "emitter": [[EMITTER]],
        "seed": [[seed]],
        "together": [[EMITTER, seed]],
        "source-first": [[EMITTER], [seed]],
        "seed-first": [[seed], [EMITTER]],
        "left-standard": [[DETECTORS[0]] * 4],
        "right-standard": [[DETECTORS[1]] * 4],
    }[protocol]
    bank = reserve(
        Settlement(replace(mesh, hand=hands, mask=mask)),
        [loc[u] for group in groups for u in group],
    )
    total = 0
    cuts = []
    for group in groups:
        advance_reserved(bank, [loc[u] for u in group])
        total += len(group)
        assert bank.stock[mesh.sink] == total
        cuts.append(
            [total, int(bank.credit[loc[EMITTER]]), int(bank.debit[loc[EMITTER]])]
        )
    assert bank.settled and all(bank.stock[i] == 1 for i in loc.values())
    books = {}
    for u, i in loc.items():
        if bank.credit[i] or bank.debit[i]:
            tape = bank.words(i).tobytes()
            for word in tape:
                if word % 8 < 3:
                    v = near[u][word % 8]
                    assert v in loc or (
                        v // 2 == DRAIN
                        and (u in DETECTORS or protocol.endswith("-standard"))
                    )
            books[str(u)] = tape.hex()
    return dict(books=books, cuts=cuts), {u: near[int(u)] for u in books}


def acquire():
    shots, doors = {}, {}
    for door in (0, 1):
        for seed in SEEDS:
            for mark in (0, 1):
                menu = [
                    "dark",
                    "emitter",
                    "seed",
                    "together",
                    "source-first",
                    "seed-first",
                ]
                if (seed, mark) == (SEEDS[0], 0):
                    menu += ["left-standard", "right-standard"]
                for protocol in menu:
                    args = door, seed, protocol, mark
                    shot, chart = take(12, *args)
                    assert (shot, chart) == take(13, *args)
                    doors.update(chart)
                    shots[f"{door}/{seed}/{protocol}/{mark}"] = shot
    return dict(shots=shots, doors=doors)


if __name__ == "__main__":
    archive = HERE / "books.json.gz"
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] == ["--record"]:
        archive.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert not sys.argv[1:] and data == gzip.decompress(archive.read_bytes())
    print("52 native exposures matched on physical collars of radius 12 and 13.")

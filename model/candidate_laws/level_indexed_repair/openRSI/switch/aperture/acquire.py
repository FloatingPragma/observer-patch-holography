"""Regenerate journals from a single opening, with no grants after release."""

from dataclasses import replace
from gzip import GzipFile
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

EXTERIOR = (
    [10, 23, 38, 61, 14, 29, 31, 46, 27, 44],
    [10, 23, 25, 42, 14, 29, 48, 73, 75, 54],
)


def opening(sites, amount):
    patch = prepare(202, seed=1477)
    assert patch.active[sites].all()
    # Registers at and above 76 have no stock and no active contact in this
    # preparation. Trim that idle suffix. Keep patch ordinals and lanes.
    sink = 76
    assert max(sites) < sink and patch.bea < sink
    active = np.zeros(sink + 1, dtype=bool)
    active[sites] = True
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    priority = np.full_like(near, -1)
    for i in sites:
        near[i] = [v if v in sites else sink for v in patch.near[i]]
        adjacent = [v for v in patch.priority[i] if v in sites]
        priority[i, : len(adjacent)] = adjacent
    stock = active.astype(np.int32)
    stock[sites[0]] += amount
    return replace(
        patch,
        active=active,
        near=near,
        priority=priority,
        stock=stock,
        hand=patch.hand[: sink + 1].copy(),
        mask=np.zeros_like(stock, dtype=np.uint8),
        sink=sink,
        names=patch.names[: sink // 2],
        sources=sites[:1],
    )


def measure(extra, short):
    sites = ([6, 19, 8] if short else [1, 6, 19, 8]) + [3, 0, 5] + extra
    amount = 60_000 if short else 17_200_000
    a = opening(sites, amount)
    bank = Settlement(a).advance()
    other = Settlement(a).advance(reverse=True)
    assert bank.settled and other.settled
    assert np.array_equal(bank.tape, other.tape)
    assert np.array_equal(bank.stock[sites], np.ones(len(sites)))
    assert bank.stock[a.sink] == amount
    del other
    header = dict(
        sites=sites,
        addresses=[a.address(i) for i in sites],
        funds=amount,
        doors=a.near[sites].tolist(),
        inlets=a.priority[sites].tolist(),
        first=a.hand[sites].tolist(),
        lengths=[len(bank.words(i)) for i in sites],
    )
    return header, bank


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Usage: python -IB acquire.py [--record]")
    for i, extra in enumerate(EXTERIOR, 1):
        for short in (True, False):
            file = HERE / (("short" if short else "tour") + str(i) + ".gz")
            head, bank = measure(extra, short)
            digest = sha256()
            with file.open("xb") if sys.argv[1:] else file.open("rb") as fp:
                with GzipFile(
                    filename="",
                    fileobj=fp,
                    mode="wb" if sys.argv[1:] else "rb",
                    mtime=0,
                    compresslevel=5,
                ) as out:

                    def compare(buf):
                        digest.update(buf)
                        if sys.argv[1:]:
                            out.write(buf)
                        else:
                            assert out.read(len(buf)) == buf

                    compare(
                        (
                            json.dumps(head, sort_keys=True, separators=(",", ":"))
                            + "\n"
                        ).encode()
                    )
                    for v in head["sites"]:
                        compare(bank.words(v).tobytes())
                    if not sys.argv[1:]:
                        assert not out.read(1)
            print(
                file.name,
                digest.hexdigest(),
                sum(head["lengths"]),
                "entries",
                flush=True,
            )


if __name__ == "__main__":
    main()

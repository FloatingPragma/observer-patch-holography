"""Native replays of simultaneous admissions, their single-grant controls, and a matched null."""

from argparse import ArgumentParser
from pathlib import Path
from runpy import run_path
from itertools import combinations
import gzip
import json
import numpy as np

HERE = Path(__file__).resolve().parent


def acquire(pings):
    cut = pings.parents[2]
    archive = json.loads(gzip.decompress((cut / "books-202-1500.json.gz").read_bytes()))
    kit = run_path(str(cut / "acquire.py"))
    parent = kit["Settlement"](
        kit["prepare"](202, seed=1500, stock=4, reverse_priority=True)
    ).advance()
    switches = kit["switches"](parent)
    outputs = {}
    menu = json.loads(gzip.decompress((pings / "books.json.gz").read_bytes()))[
        "annulus"
    ]
    assert len(set(menu)) == 35
    pairs = list(combinations(sorted(menu), 2))
    for mask in ("2", "3"):
        start = kit["settle"](parent, kit["grants"](int(mask), switches, "location"))
        assert (
            kit["paid_words"](parent, start)
            == archive["modes"]["location"]["runs"][mask]["words"]
        )
        assert all(
            start.mask[int(h)] == 31 and start.stock[int(h)] == 1
            for h in archive["sites"]
        )
        assert int(start.progress[0]) % 2 == 1
        for i, launches in enumerate(
            [(), (1,), (2,), (6,), (34,), (36,), (59,), *pairs]
        ):
            run = kit["settle"](start, list(launches))
            assert np.array_equal(run.stock[:-1], start.stock[:-1])
            assert run.stock[-1] - start.stock[-1] == len(launches)
            for h in launches:
                assert (
                    run.funding_log[h, int(start.credit[h] + start.debit[h])][-1] == 1
                )
            words = kit["paid_words"](start, run)
            name = f"{mask}/" + (",".join(map(str, launches)) or "blank")
            outputs[name] = words
            if i and i % 100 == 0:
                print(mask, i, flush=True)
    return outputs


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--pings", type=Path, default=HERE.parent)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    raw = json.dumps(
        acquire(a.pings.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    file = HERE / "simultaneous.json.gz"
    if a.record:
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(
        "Verified original C clearances, six single-donor controls and all 595 joint releases per bank."
    )

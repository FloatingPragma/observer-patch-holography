"""Run a single free release on each funded guide. Store the native paid books."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[5]))
import contours  # noqa: E402
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402


def acquire():
    levels = {}
    for level in range(4):
        base = prepare(level, stock=1)
        active = {h for h in range(base.sink // 2) if base.active[2 * h]}
        pole, selections = contours.enrollment(level, active)
        layouts = {}
        roster = {}
        for name, (inside, ring) in selections.items():
            runs = {}
            for sense in (-1, 1):
                for lane in (0, 1):
                    u = 2 * ring[0] + lane
                    for mode in ("flight", "closed", "dark"):
                        ready = np.zeros_like(base.hand)
                        stock = np.zeros_like(base.stock)
                        for i, home in enumerate(ring):
                            dest = ring[(i + sense) % len(ring)]
                            for k in (0, 1):
                                j = 2 * home + k
                                stock[j] = 1
                                ready[j] = base.near[j].tolist().index(2 * dest + 1 - k)
                        if mode == "closed":
                            stock[2 * ring[sense] + 1 - lane] = 0
                        opening = replace(
                            base, hand=ready, stock=stock, mask=np.zeros_like(base.mask)
                        )
                        bank = Settlement(opening).advance()
                        assert bank.settled and not (bank.credit + bank.debit).any()
                        if mode != "dark":
                            bank = reserve(bank, [u])
                            advance_reserved(bank, [u])
                        assert bank.settled
                        pages = {}
                        for j in map(int, np.flatnonzero(bank.credit + bank.debit)):
                            pages[j] = bank.words(j).tobytes().hex()
                            if j != base.sink:
                                roster[j] = [
                                    base.near[j].tolist(),
                                    base.priority[j].tolist(),
                                ]
                        runs[f"{sense}/{lane}/{mode}"] = pages
            layouts[name] = dict(inside=sorted(inside), start=ring[0], runs=runs)
        levels[level] = dict(pole=pole, layouts=layouts, roster=roster)
    return levels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use --record only to create a missing archive.")
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Four complete levels reproduced, both directions and starting receivers.")

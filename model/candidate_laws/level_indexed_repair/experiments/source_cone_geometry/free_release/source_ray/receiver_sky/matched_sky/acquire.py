"""Make two labels meet on one journal and purchase funded charts on disposable copies."""

from collections import Counter
from itertools import chain
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SKY = run_path(str(HERE.parent / "acquire.py"))
RAY = SKY["PARENT"]
M = RAY["MOTION"]
SOURCE = run_path(str(M["SOURCE"] / "acquire.py"))
STATIONS = (10, 15, 101)
PROGRAMMES = {
    "15": (15,),
    "115": (115,),
    "both": (15, 115),
    "flipped": (15, 115),
    "plain": (15, 115),
    "radar15": (10,) * 6,
    "radar101": (10,) * 6,
}


def capture(width):
    from continuation import advance_reserved, reserve

    old = M["load"](HERE.parents[1] / "transparent.json.gz")[str(width)]
    previous = M["load"](HERE.parent / "books.json.gz")[str(width)]
    donor = SOURCE["ORIGINAL"]["rows"]["C3"]["donor"]
    b, c = old["sources"]
    arms = iter(("C3", "blank", "direct"))

    def experiment(opening, pairs, loc, register, words, clock, bids):
        arm = next(arms)
        supplies = old["trials"][arm]["continuation"]["loading_offers"]
        silent = [loc(int(h)) for h, p in supplies.items() if len(p) == 2]
        base = reserve(opening, silent)
        advance_reserved(base, silent)
        assert (
            not words(opening, base)
            and bids(base) == old["trials"][arm]["opening_bids"]
        )
        total = Counter({10: 6, 15: 1, 101: 1, 115: 1})
        source_extra = [] if arm == "C3" else [donor] * 3
        if arm != "direct":
            source_extra.append(c)
        out = {"donor": donor, "source_extra": source_extra, "cases": {}}
        for name, homes in PROGRAMMES.items():
            funds = [loc(h) for h in homes]
            bank = reserve(base, funds)
            assert not (bank.mask & 24).any()
            radar = name.startswith("radar")
            if radar:
                t = int(name[5:])
                bank.mask[loc(10)] |= 8
            elif name != "plain":
                marks = {15: 8, 115: 16} if name != "flipped" else {15: 16, 115: 8}
                for h in homes:
                    bank.mask[loc(h)] |= marks[h]
            advance_reserved(bank, funds, limit=0)
            armed = None
            while True:
                if radar:
                    if armed is None and bank.mask[loc(t)] & 8:
                        armed = clock(bank, t)
                        bank.mask[loc(t)] |= 16
                    if bank.mask[loc(10)] & 16:
                        break
                elif name == "plain":
                    # Read the same receiver cut as its two-color twin.
                    if clock(bank, 10)[0] >= out["cases"]["both"]["end_clock"][0]:
                        break
                else:
                    required = 8 if name == "15" else 16 if name == "115" else 24
                    if int(bank.mask[loc(10)]) & required == required:
                        break
                if bank.settled:
                    break
                bank.advance(limit=1)
            entry = {
                "science": words(base, bank),
                "end_clock": clock(bank, 10),
                "heard": armed,
                "bids": bids(bank),
                "surveys": {},
            }
            out["cases"][name] = entry
            if radar:
                ref = previous["trials"][arm]["continuation"]["loaded"]["radar"][
                    f"10/{t}/6/0"
                ]
                assert (
                    entry["science"] == ref["words"]
                    and entry["bids"] == ref["closing_bids"]
                )
            # The following purchases happen only on copies after actual detection.
            surplus = list((total - Counter(homes)).elements())
            for setting, extra in [
                ("exposure", surplus),
                ("formation", surplus + source_extra),
            ]:
                cols = {}
                for n in (0, 48, 96):
                    for buyer in STATIONS if n else (10,):
                        pool = [loc(i) for i in chain(extra, (buyer,) * n)]
                        copy = reserve(bank, pool)
                        advance_reserved(copy, pool)
                        assert copy.settled
                        cols[f"{buyer}/{n}"] = words(bank, copy)
                entry["surveys"][setting] = {"extra": extra, "columns": cols}
        return out

    return SOURCE["mount"](width, continuation=experiment, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions enabled; --record creates a missing archive.")
    raw = json.dumps(
        {str(w): capture(w) for w in (14, 18)}, sort_keys=True, separators=(",", ":")
    ).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(file.read_bytes())
    print("All matched diagrams and two-color science cuts replayed on both collars.")

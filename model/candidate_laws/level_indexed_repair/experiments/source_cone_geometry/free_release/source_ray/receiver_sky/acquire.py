"""Buy triangle work columns, run two-ended marked returns, and release new emitters."""

import gzip
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
M = PARENT["MOTION"]
STATIONS = (10, 15, 101)
CONTROLS = (15, 101, 8, 27)


def capture(width):
    from continuation import advance_reserved, reserve

    previous = M["load"](HERE.parent / "transparent.json.gz")[str(width)]["trials"]
    training = M["load"](M["HERE"] / "books.json.gz")[str(width)]
    sources = training["sources"]
    prior = set(map(int, previous["C3"]["formation"]))
    prior.update(map(int, previous["C3"]["continuation"]["rays"]))
    prior.update(map(int, training["arms"]["C3"]["shots"]))
    prior.update(sources)
    arms = iter(("C3", "blank", "direct"))

    def purchases(opening, pairs, loc, register, words, clock, bids):
        arm = next(arms)
        reach = {10}
        for _ in range(5):
            reach |= {v for h in reach for v in register(h)["doors"] if v is not None}
        held = sorted(reach - prior)
        assert set(held).isdisjoint(CONTROLS)
        old = previous[arm]["continuation"]
        silent = [
            loc(int(h))
            for h, offers in old["loading_offers"].items()
            if len(offers) == 2
        ]
        loaded = reserve(opening, silent)
        advance_reserved(loaded, silent)
        assert len(silent) == 20 and not words(opening, loaded)
        assert bids(loaded) == old["loaded_bids"] == bids(opening)

        def radar(cut, h, t, dose, refill):
            caller, target = loc(h), loc(t)
            launch, turn = [caller] * dose, [target] * refill
            bank = reserve(cut, launch + turn)
            assert not (bank.mask & 24).any()
            bank.mask[caller] |= 8
            advance_reserved(bank, launch, limit=0)
            heard = None
            while True:
                if heard is None and bank.mask[target] & 8:
                    heard = clock(bank, t)
                    bank.mask[target] |= 16
                    advance_reserved(bank, turn, limit=0)
                if bank.mask[caller] & 16 or bank.settled:
                    break
                bank.advance(limit=1)
            touched = words(cut, bank)
            return {
                "words": touched,
                "heard": heard,
                "returned": bool(bank.mask[caller] & 16),
                "closing_bids": bids(bank),
            }

        panels = {}
        for mode, cut in (("bare", opening), ("loaded", loaded)):
            local = sorted(
                set(STATIONS) | {v for h in STATIONS for v in register(h)["doors"]}
            )
            settings = panels[mode] = {
                "held": held,
                "opening_bids": bids(cut),
                "local": {
                    str(h): [int(cut.hand[loc(h)]), *clock(cut, h)] for h in local
                },
                "columns": {},
                "radar": {},
                "rays": {},
            }
            for n in (48, 96, 192):
                cols = settings["columns"][str(n)] = {}
                for h in STATIONS:
                    funds = [loc(h)] * n
                    bank = reserve(cut, funds)
                    advance_reserved(bank, funds)
                    assert bank.settled
                    cols[str(h)] = words(cut, bank)
            for h, t in permutations(STATIONS, 2):
                for n in (6, 12):
                    for m in (0, 2):
                        settings["radar"][f"{h}/{t}/{n}/{m}"] = radar(cut, h, t, n, m)
            for h in (*CONTROLS, *held):
                funds = [loc(h)]
                bank = reserve(cut, funds)
                advance_reserved(bank, funds)
                assert bank.settled
                settings["rays"][str(h)] = words(cut, bank)
        return panels

    return PARENT["MOUNT"](width, continuation=purchases, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions; --record creates a missing archive.")
    data = {str(w): capture(w) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(target.read_bytes())
    print(
        "Both mounted widths, all three source preparations and both openings replayed."
    )

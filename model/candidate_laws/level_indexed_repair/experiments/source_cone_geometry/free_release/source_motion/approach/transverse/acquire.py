"""Buy the missing station-12 ruler column on the original long-flight detections."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
load = BASE["M"]["load"]


def capture(width):
    from continuation import reserve, advance_reserved

    first, held = (
        load(HERE.parent / f"{file}.json.gz")[str(width)] for file in ("books", "held")
    )
    old = load(HERE.parents[2] / "source_ray/transparent.json.gz")[str(width)]
    modes = iter(("C3", "blank", "direct"))

    def expose(opening, pairs, loc, register, words, clock, bids):
        arm = next(modes)
        initial = old["trials"][arm]["continuation"]
        loading = [
            loc(int(h)) for h, v in initial["loading_offers"].items() if len(v) == 2
        ]
        assert len(loading) == 20
        start = reserve(opening, loading)
        advance_reserved(start, loading)
        assert start.settled and not words(opening, start)
        result = {}
        for h in (8, 15):
            shot = first["trials"][arm]["continuation"][str(h)]
            other = held["trials"][arm]["continuation"][str(h)]
            assert all(shot[k] == other[k] for k in ("cut", "bids", "pad"))
            route = BASE["RAY"]["path"](h, shot["cut"], first["roster"])
            assert route[-3] == 12 and 12 not in first["members"]
            z = route[-1]
            bank = reserve(start, [loc(h)])
            advance_reserved(bank, [loc(h)], limit=0)
            while clock(bank, z)[0] == clock(start, z)[0]:
                assert not bank.settled
                bank.advance(limit=1)
            assert words(start, bank) == shot["cut"] and bids(bank) == shot["bids"]
            watched = {12, *register(12)["doors"]}
            local = {str(j): [int(bank.hand[loc(j)]), *clock(bank, j)] for j in watched}
            for j, state in shot["survey"]["local"].items():
                assert [int(bank.hand[loc(int(j))]), *clock(bank, int(j))] == state

            def price(buyer, amount):
                grants = {loc(int(j)): n for j, n in shot["pad"].items()}
                if amount:
                    idx = loc(buyer)
                    grants[idx] = grants.get(idx, 0) + amount
                copy = reserve(bank, grants)
                advance_reserved(copy, grants)
                assert copy.settled and not copy.remaining
                return words(bank, copy)

            assert price(None, 0) == shot["survey"]["zero"] == other["survey"]["zero"]
            cols = {}
            for n in (48, 96, 192):
                prior = other if n == 192 else shot
                assert price(h, n) == prior["survey"]["columns"][str(n)][str(h)]
                cols[str(n)] = price(12, n)
            result[str(h)] = {"local": local, "columns": cols}
        return result

    panel = BASE["LAB"]["mount"](width, continuation=expose, pending_at_20=False)
    for mode, trial in panel["trials"].items():
        for key in ("formation", "opening_bids"):
            assert trial[key] == first["trials"][mode][key] == held["trials"][mode][key]
    return {mode: t["continuation"] for mode, t in panel["trials"].items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = {str(n): capture(n) for n in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "36 new signed buyer columns matched the original opening and three control purchases at each cut."
    )

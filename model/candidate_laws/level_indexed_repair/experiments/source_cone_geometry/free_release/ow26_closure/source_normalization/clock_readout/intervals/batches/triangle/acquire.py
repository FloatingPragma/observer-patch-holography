"""On the same signed openings register 8 and C, then run fresh detector probes."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
TEST = run_path(str(HERE / "predict.py"))
PEER, W, C = LAB["PEER"], LAB["W"], LAB["C"]
encode = PEER["encode"]


def capture(width, reverse, mode):
    from continuation import reserve, advance_reserved

    marks = LAB["LAB"]
    rig = marks["registration"](width, C, 8)
    visitor, _, book, _, roster = marks["SCRIPT"]["instruments"](rig)
    loc = rig["loc"]
    assert visitor == W and loc(8) == 0
    chart = TEST["READ"]["calibration"]()
    sites = sorted(chart)
    slot = {str(u): j for j, u in enumerate(sites)}
    held, _ = TEST["prepared"](chart, 5)
    active = [u for u in sites if held[u]]

    def pay(before, *sources):
        grant = [loc(u) for u in sources]
        after = reserve(before, grant)
        advance_reserved(after, grant, reverse=reverse)
        assert after.settled and not after.remaining
        return after

    def compact(before, after):
        return sorted((slot[u], tape) for u, tape in book(before, after).items())

    def front(bank):
        return [bank.front[j, :int(bank.credit[i])].tolist()
                for j, i in enumerate((0, bank.a.bea))]

    result = {}
    menu = {"1": [25]} if mode == "third" else {TEST["FIRST"]: [7], TEST["SECOND"]: [2]}
    if mode == "span":
        menu = {}
        for key, row in TEST["LAB"]["Panel"]().source["cases"].items():
            donors = len(bytes.fromhex(row["formation"].get("2", "")))
            direct = [u for u, bid in row["source"] if len(bid) == 1
                      and str(u) not in row["formation"]]
            menu[key] = [2]*donors + direct
    for key, grants in menu.items():
        begin, formed = rig["source_bank"](grants)
        pulse = rig["fund"](begin, [2]*3)
        once = pay(pulse, W)
        start = pay(once, W)
        base = pay(start, *([W]*25))

        if mode == "turns":
            three = pay(base, 2, 2, 2)
            result[key] = dict(three=compact(base, three),
                               more=compact(three, pay(three, 2)),
                               four=compact(base, pay(base, 2, 2, 2, 2)))
            continue

        result[key] = dict(
            formation=formed, pulse=book(begin, pulse),
            first=book(pulse, once), second=book(once, start),
            batch=book(start, base), before=front(start), after=front(base),
        )
        if mode == "span":
            first = pay(base, 2, C)
            second = pay(first, *([25]*5))
            result[key].update(joint=compact(base, first), later=compact(first, second))
            continue

        def probe(*sources):
            return compact(base, pay(base, *sources))

        result[key].update(
            singles=[probe(u) for u in sites],
            doubles=[probe(u, v) for u, v in combinations_with_replacement(active, 2)],
        )
        print(key, width, flush=True)
    return dict(cases=result, roster=roster, sites=sites, active=active)


if __name__ == "__main__":
    modes = {(): "responses", ("--turns",): "turns", ("--third",): "third",
             ("--span",): "span"}
    flags = sys.argv[1:]
    mode = modes.get(tuple(flags[:-1] if flags[-1:] == ["--record"] else flags))
    if not __debug__ or not mode:
        raise SystemExit("Enable assertions. Use --record once.")
    raw = encode(capture(14, False, mode))
    assert raw == encode(capture(16, True, mode))
    out = HERE / (mode + ".json.gz")
    if "--record" in sys.argv and not out.exists():
        with out.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(len(raw), len(out.read_bytes()), sha256(raw).hexdigest())

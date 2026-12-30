"""Test independently priced work distributions on the fixed two-way apparatus."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RULER = HERE.parents[2]


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def nearby(chart):
    distance = {164: 0}
    for depth in range(1, 6):
        for u in [u for u, d in distance.items() if d == depth - 1]:
            for v in chart(u):
                distance.setdefault(v, depth)
    return distance


def roster(rig, reference):
    chart = rig["chart"]
    depths = nearby(chart)
    allowed = set(depths) - {164, *map(int, reference)}
    for width in (2, 3):
        settings, arm, bank, loc = rig["opening"](width, 4, 1603)
        controls = set(settings) | set(arm) | {63201, 1950, 1945, 1930, 422}
        allowed = {
            u
            for u in allowed - controls
            if u in loc
            and bank.stock[loc[u]] == 0
            and all(v in loc for v in chart(u))
            and list(bank.near[loc[u]]) == [loc[v] for v in chart(u)]
        }
    return {u: depths[u] for u in sorted(allowed)}


def trial(width, reverse, stores, occupied, reference):
    rig = run_path(str(RULER / "repeat.py"))
    run, ordinary = rig["trial"], rig["opening"]
    guide, turn = rig["lab"]["GUIDE"], rig["lab"]["TURN"]
    scans = {}
    witness = {}

    def price(bank, loc):
        return {u: turn["assay"](bank, loc, u) for u in stores}

    def opening(w, sector, target):
        settings, arm, bank, loc = ordinary(w, sector, target)
        grants = {loc[u]: 1 for u in occupied}
        assert all(bank.stock[loc[u]] == 0 for u in stores)
        if grants:
            bank = guide["reserve"](bank, grants)
            guide["advance"](bank, grants)
        assert all(bank.stock[loc[u]] == int(u in occupied) for u in stores)
        scans["opening"] = price(bank, loc)
        return settings, arm, bank, loc

    def checkpoint(bank, loc, *_):
        if (
            "mark" in scans
            or bank.sent[loc[1945], rig["chart"](1945).index(1950)] != 370
        ):
            return
        scans["mark"] = price(bank, loc)
        witness.update({u: bank.words(loc[u]).tobytes().hex() for u in (1950, 1945)})
        assert all(bank.stock[loc[u]] == int(u in occupied) for u in stores)

    def close(base, bank, loc):
        local = {loc[u] for u in stores}
        funds = {k: v for k, v in bank.funding_log.items() if k[0] in local}
        assert funds == {
            k: v for k, v in getattr(base, "funding_log", {}).items() if k[0] in local
        }
        for u in stores:
            i = loc[u]
            assert bank.credit[i] == base.credit[i] and bank.debit[i] == base.debit[i]
            assert bank.stock[i] == base.stock[i] == int(u in occupied)

    run.__globals__["opening"] = opening
    raw = run(640, width, reverse, reply_mark=370, checkpoint=checkpoint, inspect=close)
    assert raw == reference and scans.keys() == {"opening", "mark"}
    return {"assays": scans, "at370": witness}


def main():
    data = read(HERE.parent / "source.json.gz")
    reference = data["0/vacant"]["pages"]
    rig = run_path(str(RULER / "repeat.py"))
    stores = roster(rig, reference)
    outer = sorted(u for u, d in stores.items() if d == 5)
    inner = sorted((u for u in stores if stores[u] < 5), key=lambda u: (stores[u], u))[
        : len(outer)
    ]
    assert outer and len(inner) == len(outer) and 189 in inner
    cases = {"vacant": [], "full": sorted(stores), "inner": inner, "outer": outer}
    trials = {}
    for label, selected in cases.items():
        original = trial(2, False, stores, selected, reference)
        for w, reverse in ((2, True), (3, False), (3, True)):
            assert trial(w, reverse, stores, selected, reference) == original
        trials[label] = original
        print(label, selected, flush=True)
    record = json.dumps(
        {"depths": stores, "cases": cases, "trials": trials},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "bids.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as target:
            target.write(gzip.compress(record, mtime=0))
    assert record == gzip.decompress(path.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record selects the first acquisition.")
    main()

"""Compare two actual payers of the same one-unit task at the seventh-echo cut."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WORKERS = {3: 8, 6: 1}
# Each alignment is a common, native spend before the ensuing comparison. All
# test issues use already held units. No new source grants or implanted buffers.
DECK = {
    "native": ([], {"hold": [], "19": [19], "17-turn": [17] * 3}),
    "17-ready": (
        [17, 17],
        {"hold": [], "19": [19], "17": [17], "19+17": [19, 17], "17+19": [17, 19]},
    ),
    "1-ready": ([1], {"hold": [], "19": [19], "1": [1]}),
}


def origin(bank, h):
    return {"credit": int(bank.credit[h]), "version": len(bank.words(h))}


def work(bank, sites, instruments):
    reserve, grant, attempt = instruments
    child = reserve(bank, {h: 3 for h in WORKERS})
    measured = {}
    for h in WORKERS:
        begin = origin(child, h)
        grant(child, h, 1)
        paid = []
        while len(paid) < 600:
            receipt = attempt(child, sites, h)
            if receipt is None:
                break
            paid.append(receipt)
        else:
            raise AssertionError("no local refusal")
        next_cut = origin(child, h)
        grant(child, h, 1)
        charged = attempt(child, sites, h)
        assert charged is not None
        end = origin(child, h)
        grant(child, h, 1)
        measured[h] = dict(
            begin=begin, refusal=next_cut, paid=paid, firstRecharge=charged, end=end
        )
    return measured


def held(bank, sites, instruments):
    reserve, grant, attempt = instruments
    values = {}
    for amount in (0, 1, 2):
        child = reserve(bank, {h: amount + 1 for h in WORKERS})
        budget = {}
        for h, k in ((3, 95), (6, 134)):
            begin = origin(child, h)
            if amount:
                grant(child, h, amount)
            hits = 0
            paid = []
            while hits < k:
                one = attempt(child, sites, h)
                if one is None:
                    break
                paid.append(one)
                hits += sites[h]["near"][one[0] & 7] == WORKERS[h]
            end = origin(child, h)
            grant(child, h, 1)
            budget[h] = dict(begin=begin, end=end, paid=paid, hits=hits)
        values[amount] = budget
    return values


def acquire(base):
    probe = run_path(str(base / "acquire.py"))
    law = next(h for h in base.parents if h.name == "level_indexed_repair")
    tools = probe["study"](law)
    _, relay, setup, rig, *_ = tools
    reserve = setup["radial"]["reserve"]
    price = run_path(str(base.parent.parent / "named_prices/work.py"))
    instruments = (reserve, price["grant"], price["attempt"])
    turn = run_path(str(base / "final_issue/acquire.py"))["turn"]
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/annulus")
    with gzip.open(relay["SURVEY"] / "books.json.gz", "rt") as f:
        reference = json.load(f)["1500/11/annulus"]["calls"]["229/open"]
    for arm, m, start, _, _, _, _, sites in setup["prefix"]["prepared_frames"]():
        if (arm, m) != ("annulus", 11):
            continue
        bank = reserve(start, {229: 288})
        first = relay["fund"](bank, {229: 144})
        setup["move"](bank, {229: 144}, ring=region)
        assert rig["since"](bank, first) == reference[0]
        second = relay["fund"](bank, {229: 144})
        setup["move"](bank, {229: 3 * 45}, ring=region)
        path, _ = turn(bank, region)
        assert len(path) == 84 and path[72] == 19
        rig["pay"](bank, array("i", path[:72]))
        assert all(
            reference[1][h].startswith(w) for h, w in rig["since"](bank, second).items()
        )
        deck = {}
        names = set(WORKERS)
        for label, (alignment, menu) in DECK.items():
            initial = reserve(bank, {})
            begin = rig["point"](initial)
            rig["pay"](initial, array("i", alignment))
            across = rig["since"](initial, begin)
            names.update(map(int, across))
            cases = {}
            for case, actions in menu.items():
                live = reserve(initial, {})
                before = rig["point"](live)
                rig["pay"](live, array("i", actions))
                block = rig["since"](live, before)
                names.update(map(int, block))
                paid = work(live, sites, instruments)
                caps = held(live, sites, instruments)
                ends = {h: probe["origin"](live, h) for h in (45, 66)}
                result = probe["run_probe"](live, False, True, tools)
                assert result["absorbed"] == 21 and result["grants"] == {
                    26: 11,
                    144: 10,
                }
                transfer_events = {
                    int(h): probe["events"](live, initial, int(h)) for h in block
                }
                cases[case] = dict(
                    work=paid,
                    caps=caps,
                    transfer=block,
                    transferEvents=transfer_events,
                    before6=origin(initial, 6),
                    after6=origin(live, 6),
                    origins=ends,
                    echo={h: result["words"][str(h)] for h in ends},
                )
            deck[label] = dict(alignment=across, cases=cases)
        names.update(v for h in WORKERS for v in sites[h]["near"])
        roster = {h: {k: sites[h][k] for k in ("near", "priority")} for h in names}
        return dict(deck=deck, roster=roster)
    raise AssertionError("source case missing")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=HERE.parents[1])
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    payload = json.dumps(
        acquire(args.source.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    file = HERE / "receipts.json.gz"
    if args.record:
        file.write_bytes(gzip.compress(payload, mtime=0))
    assert gzip.decompress(file.read_bytes()) == payload
    print(
        "Replayed the original 72 payments, 11 paid interventions, their work limits and the direct exchanges."
    )

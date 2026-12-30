"""Spend the retained native discharge on alternating reciprocal payments."""

import gzip
import json
import sys
from ctypes import byref, c_int32
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "acquire.py"))
R, LAB = SOURCE["READ"], SOURCE["LAB"]
N, K = R["N"], R["K"]
PEER = {N: K, K: N}


def clock(bank, warm, withheld, start, aligned):
    meter = LAB["METER"]
    sites = {N, K, *LAB["P"].chart(N), *LAB["P"].chart(K)}
    engine = meter["Lab"](
        meter["clone"](bank.b, bank.ids, roster=sites, space=900), bank.ids
    )
    surveys = []
    for u in PEER:
        survey = meter["Lab"](
            meter["clone"](engine.b, engine.ids, roster=sites, space=10), engine.ids
        )
        survey.funds(u, 2)
        survey.command([survey.ids[u]])
        surveys.append([2, *survey.ticket(u)[:4]])
        for _ in range(len(bytes.fromhex(warm.get(str(u), ""))) + (withheld == u)):
            engine.park(u)
    prep = LAB["current"](engine)
    if aligned:
        engine.funds(K, 2)
        for _ in range(2):
            engine.command([engine.ids[K]])
            v = engine.ticket(K)[1]
            assert v != N
            engine.park(v)
    setup = engine.pages(prep)
    old = LAB["current"](engine)
    cuts = [int(old[engine.ids[u]]) for u in (N, K)]
    payer = start
    while engine.b.stock[engine.ids[payer]] > 1:
        engine.command([engine.ids[payer]])
        if engine.ticket(payer)[1] == PEER[payer]:
            payer = PEER[payer]
    action = (c_int32 * 1)(engine.ids[payer])
    ending = LAB["current"](engine)
    denied = engine.engine.mounted(
        byref(engine.view),
        engine.b.a.sink,
        engine.b.a.bea,
        engine.b.front.shape[1],
        action,
        1,
    )
    assert denied == 8 and not engine.pages(ending)
    return dict(
        surveys=surveys,
        setup=setup,
        cuts=cuts,
        books=engine.pages(old),
        stopped=payer,
        denied=denied,
    )


def panel(width, priority, reverse, old):
    def batch(bank, warm, paid):
        assert paid == old["paid"] and warm == old["warm"]
        for start in PEER:
            for hold in (0, K):
                results[f"batch/{start}/{hold}/0"] = clock(
                    bank, warm, hold, start, False
                )

    results = {}
    whole = SOURCE["panel"](width, priority, reverse, redemption=batch)
    assert json.loads(json.dumps(whole)) == old
    base, ids = LAB["REST"]["opening"](width, priority, "normal", True)
    for arm, kind, load in (
        ("blank", "flight", ""),
        ("flight", "flight", "B"),
        ("local", "local", "B"),
    ):
        initial, capture = LAB["restored"](base, ids, kind, load)
        assert capture == old["singles"][arm]["capture"]
        lab = SOURCE["copy"](initial)
        for u in old["fill"]:
            lab.funds(u, 1)
        assert SOURCE["settle"](lab, reverse) == old["singles"][arm]["paid"]
        for align in (False, True):
            for hold in (0,) if arm == "blank" else (0, N):
                results[f"{arm}/{N}/{hold}/{int(align)}"] = clock(
                    lab, {}, hold, N, align
                )
    return results


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record writes a new archive.")
    archived = R["load"](HERE.parent / "books.json.gz")
    data = {}
    for w, p, r in product((3, 5), (0, 1), (0, 1)):
        key = f"{w}/{p}/{r}"
        data[key] = panel(w, p, r, archived[key])
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All eight native release panels and subsequent receiver books reproduced.")


if __name__ == "__main__":
    main()

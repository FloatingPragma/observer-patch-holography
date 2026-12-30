"""Commission actual incoming guide jobs; then release the original free unit."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
LAB = BASE["LAB"]
load = BASE["M"]["load"]


def capture(width, aux=False, rulers=False, stock=False):
    from continuation import reserve, advance_reserved

    old = load(HERE.parent / "books.json.gz")[str(width)]
    loaded = load(HERE.parents[2] / "source_ray/transparent.json.gz")[str(width)]
    b, c = old["sources"]
    modes = iter(("C3", "blank", "direct"))

    def expose(opening, pairs, loc, register, words, clock, bids):
        arm = next(modes)
        load_sites = [
            loc(int(h))
            for h, offers in loaded["trials"][arm]["continuation"][
                "loading_offers"
            ].items()
            if len(offers) == 2
        ]
        assert len(load_sites) == 20
        start = reserve(opening, load_sites)
        advance_reserved(start, load_sites)
        assert not words(opening, start)
        # Keep one commissioning voucher unopened on every branch. The native
        # reserve bounds the tapes for experiments with externally retired tickets.
        start = reserve(start, [loc(c)])
        assert start.remaining == {loc(c): 1}
        arms = {arm: start}
        retired = None
        replenished = None
        if arm == "C3":
            low = reserve(start, [])
            assert low.stock[loc(c)] == 1
            low.stock[loc(c)] -= 1
            low.stock[low.a.sink] += 1
            assert not words(start, low)
            retired = {
                "site": c,
                "source_clocks": clock(low, c),
                "bids": bids(low),
                "units": 1,
            }
            high = reserve(low, [loc(c)])
            advance_reserved(high, [loc(c)])
            assert high.settled and not words(low, high) and bids(high) == bids(start)
            replenished = {"site": c, "units": 1, "bids": bids(high)}
            arms.update({"withdrawn": low, "refilled": high})

        def price(bank, site):
            for n in (1, 2):
                grants = [loc(site)] * n
                copy = reserve(bank, grants)
                advance_reserved(copy, grants, limit=0)
                ticket = LAB["OLD"]["WORK"](copy, loc(site))
                if ticket:
                    return n, words(bank, copy)
                assert not words(bank, copy)
            raise AssertionError("unpriced station")

        def withdraw(bank, site):
            assert bank.stock[loc(site)] >= 1
            bank.stock[loc(site)] -= 1
            bank.stock[bank.a.sink] += 1

        def job(before, src, y, tag=1, sham=False, source_test=False):
            bank = before
            records = []
            for _ in range(3):
                n, offer = price(bank, src)
                idx = loc(src)
                copy = reserve(bank, [idx] * n)
                copy.mask[idx] |= tag
                advance_reserved(copy, [idx] * n, limit=0)
                paid = LAB["OLD"]["WORK"](copy, idx)
                assert paid
                peer = register(src)["doors"][paid[2] % 8]
                assert peer is not None
                if peer == y and not sham:
                    out = LAB["OLD"]["WORK"](copy, loc(y))
                    assert out or source_test
                    catcher = register(y)["doors"][out[2] % 8] if out else None
                else:
                    catcher = peer
                if catcher is not None:
                    withdraw(copy, catcher)
                copy.advance()
                assert copy.settled and copy.remaining == {loc(c): 1}
                assert (copy.stock[: copy.a.sink] < 2).all()
                records.append(
                    {
                        "sent": src,
                        "grants": n,
                        "offer": offer,
                        "caught": catcher,
                        "words": words(bank, copy),
                    }
                )
                bank = copy
                if peer == y:
                    return bank, records
            raise AssertionError("three doors failed to reach enrolled fork")

        def fly(bank, h, y, keep=False):
            funds = [loc(h)]
            run = reserve(bank, funds)
            advance_reserved(run, funds, limit=0)
            while clock(run, y)[1] == clock(bank, y)[1] and not run.settled:
                run.advance(limit=1)
            raw = words(bank, run)
            shot = {
                "words": raw,
                "bids": bids(run),
                "fork_start": clock(bank, y),
                "fork_end": clock(run, y),
            }
            return (shot, run) if keep else shot

        result = {}
        for name, stage in arms.items():
            cases = result[name] = {}
            for h, prior in old["trials"][arm]["continuation"].items():
                h = int(h)
                route = BASE["RAY"]["path"](h, prior["cut"], old["roster"])
                y = route[-2]
                formed = old["trials"]["C3"]["formation"][str(y)]
                a, d = bytes.fromhex(formed)
                assert a // 8 == 1 and d // 8 & 1 and a % 8 >= 3 and d % 8 < 3
                src = register(y)["incoming"][a % 8 - 3]
                case = cases[str(h)] = {
                    "y": y,
                    "guide": src,
                    "trials": [],
                    "stages": [],
                }
                bank = stage
                limit = 0 if name == "refilled" else 3
                for steps in range(limit + 1):
                    flight, hit = fly(bank, h, y, True)
                    trial = {
                        "opening_bids": bids(bank),
                        "fork_offer": price(bank, y),
                        "flight": flight,
                    }
                    if h != 8 and (
                        (
                            rulers
                            and (name, steps)
                            in {("C3", 0), ("C3", 2), ("blank", 0), ("blank", 1)}
                        )
                        or (stock and name != "refilled" and steps < 2)
                    ):
                        actual = BASE["RAY"]["path"](
                            h,
                            flight["words"],
                            {str(v): register(v) for v in map(int, flight["words"])},
                        )
                        p, mid, z = actual[-3:]
                        assert mid == y
                        members = [c, p, y, z]
                        assert len(set(members)) == 4 or (
                            stock and z == p and len(set(members)) == 3
                        )
                        watched = set(members).union(
                            *(register(j)["doors"] for j in members)
                        )
                        pad = {int(j): n for j, n in prior["pad"].items()}
                        if stock:
                            pad = {
                                int(j): 1
                                for j in old["trials"][arm]["continuation"]
                                if int(j) != h
                            }

                        def purchase(buyer):
                            grants = {loc(j): n for j, n in pad.items()}
                            if buyer is not None:
                                k = loc(buyer)
                                grants[k] = grants.get(k, 0) + 96
                            copy = reserve(hit, grants)
                            advance_reserved(copy, grants)
                            assert copy.settled and copy.remaining == {loc(c): 1}
                            return words(hit, copy)

                        trial["ruler"] = {
                            "members": members,
                            "local": {
                                str(j): [int(hit.hand[loc(j)]), *clock(hit, j)]
                                for j in watched
                            },
                            "zero": purchase(None),
                            "columns": {
                                str(j): purchase(j) for j in dict.fromkeys(members)
                            },
                            "pad": pad,
                        }
                    case["trials"].append(trial)
                    if aux and steps < 2:
                        caller = register(c)["incoming"][0]
                        next_bank, one = job(bank, caller, c, tag=8, source_test=True)
                        _, two = job(next_bank, caller, c, tag=16, source_test=True)
                        trial["source_contact"] = {
                            "caller": caller,
                            "stages": [one, two],
                        }
                    if aux and steps == 0:
                        trial["held_guides"] = {}
                        for ctl, tag, sham in (
                            ("catch_at_y", 1, True),
                            ("original_tags", 0, False),
                        ):
                            held_bank, payments = job(bank, src, y, tag=tag, sham=sham)
                            trial["held_guides"][ctl] = {
                                "stages": payments,
                                "flight": fly(held_bank, h, y),
                                "bids": bids(held_bank),
                            }
                    if steps < limit:
                        bank, records = job(bank, src, y)
                        case["stages"].append(records)
        return {"retired": retired, "replenished": replenished, "cases": result}

    out = LAB["mount"](width, continuation=expose, pending_at_20=False)
    return {"sources": out["sources"], "roster": out["roster"], "trials": out["trials"]}


if __name__ == "__main__":
    options = set(sys.argv[1:])
    if not __debug__ or not options <= {
        "--record",
        "--controls",
        "--rulers",
        "--stock",
    }:
        raise SystemExit("Use assertions. --record creates a missing archive.")
    aux = "--controls" in options
    rulers = "--rulers" in options
    stock = "--stock" in options
    assert sum((rulers, aux, stock)) <= 1
    data = {str(w): capture(w, aux, rulers, stock) for w in (14, 18)}
    if aux or rulers or stock:
        earlier = load(HERE / "books.json.gz")
        side = {}
        for w, panel in data.items():
            side[w] = {}
            for arm, opening in panel["trials"].items():
                for name, cases in opening["continuation"]["cases"].items():
                    side[w][name] = {}
                    for h, case in cases.items():
                        side[w][name][h] = [
                            {
                                key: trial.pop(key)
                                for key in ("source_contact", "held_guides", "ruler")
                                if key in trial
                            }
                            for trial in case["trials"]
                        ]
            # Extra contacts can enrol additional chart names, but cannot
            # change any original record or any original station's chart.
            assert all(panel["roster"][k] == v for k, v in earlier[w]["roster"].items())
            assert json.loads(json.dumps(panel["trials"])) == earlier[w]["trials"]
            side[w]["roster"] = panel["roster"]
        data = side
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / (
        "controls.json.gz"
        if aux
        else "rulers.json.gz"
        if rulers
        else "stock.json.gz"
        if stock
        else "books.json.gz"
    )
    if "--record" in options:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All local guide payments, source bids and free releases reproduced.")

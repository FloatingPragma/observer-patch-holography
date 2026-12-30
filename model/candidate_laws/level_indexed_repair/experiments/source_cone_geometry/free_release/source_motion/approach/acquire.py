"""Price three emitted flights at detection and buy direct echoes on their first edges."""

import gzip
import json
import sys
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RAY = run_path(str(HERE.parents[1] / "source_ray/read.py"))
M = RAY["M"]
LAB = run_path(str(M["SOURCE"] / "acquire.py"))


def capture(width, doses, echo_budgets):
    archive = M["load"](HERE.parents[1] / "source_ray/transparent.json.gz")[str(width)]
    chart = archive["roster"]
    src = archive["sources"]
    arms = iter(("C3", "blank", "direct"))
    donor = LAB["ORIGINAL"]["rows"]["C3"]["donor"]
    old = archive["trials"]
    emitters = sorted(
        int(k)
        for k in old["C3"]["continuation"]["rays"]
        if int(k) % 10**6 in (8, 15, 788132)
    )
    members = {src[1], *emitters}
    gates = {}
    for arm, trial in old.items():
        gates[arm] = {}
        for key, gate in trial["continuation"]["detections"].items():
            h, y = map(int, key.split("/"))
            if h not in emitters:
                continue
            path = RAY["path"](h, gate["words"], chart)
            assert path[-2] == y and h not in gates[arm]
            gates[arm][h] = path
            members.update([path[1], *path[-2:]])
        assert set(gates[arm]) == set(emitters)

    def expose(initial, pairs, loc, register, words, clock, bids):
        from continuation import reserve, advance_reserved

        arm = next(arms)
        load_at = [
            int(u)
            for u, offers in old[arm]["continuation"]["loading_offers"].items()
            if len(offers) == 2
        ]
        assert len(load_at) == 20
        start = reserve(initial, list(map(loc, load_at)))
        advance_reserved(start, list(map(loc, load_at)))
        assert start.settled and not words(initial, start)
        assert bids(start) == old[arm]["opening_bids"]
        watched = set(members).union(*(register(u)["doors"] for u in members))
        assert None not in watched
        out = {}
        for h in emitters:
            path = gates[arm][h]
            v, target = path[1], path[-1]
            bank = reserve(start, [loc(h)])
            advance_reserved(bank, [loc(h)], limit=0)
            while clock(bank, target)[0] == clock(start, target)[0]:
                assert not bank.settled
                bank.advance(limit=1)
            cut = words(start, bank)
            assert (
                RAY["path"](h, cut, chart) == path
                and bids(bank) == old[arm]["opening_bids"]
            )
            pad = Counter({u: 1 for u in emitters if u != h})
            if arm != "C3":
                pad[donor] += 3
            if arm != "direct":
                pad[src[1]] += 1

            def price(buyer, amount):
                funds = pad.copy()
                if buyer is not None:
                    funds[buyer] += amount
                grants = {loc(u): n for u, n in funds.items()}
                copy = reserve(bank, grants)
                advance_reserved(copy, grants)
                assert copy.settled and not copy.remaining
                return words(bank, copy)

            survey = dict(
                local={
                    str(u): [int(bank.hand[loc(u)]), *clock(bank, u)] for u in watched
                },
                zero=price(None, 0),
                columns={
                    str(n): {str(u): price(u, n) for u in sorted(members)}
                    for n in doses
                },
            )
            echoes = {}
            for n in echo_budgets:
                for boost in (0,) if not n else (0, 2):
                    trial = reserve(start, {loc(h): n, loc(v): boost})
                    advance_reserved(trial, {loc(h): n}, limit=0)
                    heard = False
                    returned = False
                    while not trial.settled:
                        before = sum(clock(trial, h))
                        trial.advance(limit=1)
                        if not heard and clock(trial, v)[0] > clock(start, v)[0]:
                            heard = True
                            if boost:
                                advance_reserved(trial, {loc(v): boost}, limit=0)
                        returned = any(
                            int(t) % 8 >= 3
                            and register(h)["incoming"][int(t) % 8 - 3] == v
                            for t in trial.words(loc(h))[before:]
                        )
                        if returned:
                            break
                    echoes[f"{n}/{boost}"] = dict(
                        book=words(start, trial),
                        returned=returned,
                        heard=heard,
                        bids=bids(trial),
                    )
            out[str(h)] = dict(
                cut=cut, bids=bids(bank), pad=pad, survey=survey, echoes=echoes
            )
        return out

    panels = LAB["mount"](width, continuation=expose, pending_at_20=False)
    return dict(members=sorted(members), donor=donor, **panels)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--held"}:
        raise SystemExit(
            "Enable assertions. Use --held for the separate held purchases."
        )
    held = "--held" in sys.argv[1:]
    data = {
        str(w): capture(
            w, (192,) if held else (48, 96), (12,) if held else (0, 1, 2, 3, 6)
        )
        for w in (14, 18)
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("held.json.gz" if held else "books.json.gz")
    if "--record" in sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both collars reproduced:", path.name)

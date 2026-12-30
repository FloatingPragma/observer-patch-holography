"""A common exterior receiver asks two emitters for an unsteered return pulse."""

from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
TIMED = run_path(str(HERE.parent / "timed_circuit/acquire.py"))
PAY = BASE["LAB"]["OLD"]["WORK"]
RET = TIMED["retire"]
TURNS = 29


def capture(
    width,
    second=False,
    survey=False,
    *,
    include_emitter=False,
    receiver_suffix=None,
    emitter_suffixes=None,
    clock_path=None,
    allow_censored=False,
    after_shot=None,
):
    from continuation import reserve, advance_reserved

    def expose(start, ring, loc, reg, words, clock, bids):
        c = ring[0]
        h0 = ring[1]
        sample = reserve(start, [loc(h0)])
        advance_reserved(sample, [loc(h0)], limit=0)
        if reg(h0)["doors"][PAY(sample, loc(h0))[2] % 8] == c:
            return {}  # the separately prepared bypass
        sites = set(ring)
        for _ in range(6):
            sites.update(
                v for h in list(sites) for v in reg(h)["doors"] if v is not None
            )
        names = {h % 1000000: h for h in sites}
        if receiver_suffix is None:
            receiver_suffix_used = 788063 if second else 788053
        else:
            receiver_suffix_used = receiver_suffix
        v = names[receiver_suffix_used]
        selected = (788045,) if second else (788043, 788046)
        emitters = [
            names[h]
            for h in (selected if emitter_suffixes is None else emitter_suffixes)
        ]
        extra = sorted(
            h for h in sites if h not in (25, c) and start.stock[loc(h)] == 0
        )
        funds = [loc(h) for h in extra]
        base = reserve(start, funds)
        advance_reserved(base, funds)
        assert not words(start, base)

        def route(e):
            todo = deque([[v]])
            seen = {v}
            while todo:
                path = todo.popleft()
                for h in sorted(reg(path[-1])["doors"]):
                    if (
                        h in seen
                        or h not in sites
                        or (h != e and {c, None}.intersection(reg(h)["doors"]))
                        or h in (c, 25)
                    ):
                        continue
                    if h == e:
                        return path + [e]
                    seen.add(h)
                    todo.append(path + [h])
            raise ValueError("No request route")

        query = {e: route(e) for e in emitters}
        # Keep the continuously funded payer off the registered free routes.
        # Its neighbour buys complete turns and delivers the marks to V.
        if clock_path is None:
            relay = next(h for h in reg(v)["doors"] if h not in ring)
            payer = min(
                h
                for h in reg(relay)["doors"]
                if h != v
                and h not in ring
                and h not in emitters
                and None not in reg(h)["doors"]
            )
            chain = [payer, relay, v]
        else:
            chain = [names[h] for h in clock_path]
            assert chain[-1] == v and len(chain) >= 3 and len(set(chain)) == len(chain)
            assert all(b in reg(a)["doors"] for a, b in zip(chain, chain[1:]))
            payer, relay = chain[0], chain[-2]
        assert payer not in reg(v)["doors"] and all(
            c not in reg(h)["doors"] for h in chain[:-1]
        )
        trials = {}
        for arm in ("on", "off", "refill", "quiet", "silent", "drop", "fill"):
            initial = reserve(base, [loc(c)] if arm == "refill" else [])
            if arm in ("off", "refill", "fill"):
                RET(initial, loc(c))
                if arm == "refill":
                    advance_reserved(initial, [loc(c)])
            fire = reserve(initial, [loc(c)])
            driven = arm != "quiet"
            if driven:
                advance_reserved(fire, [loc(c)], limit=0)
                while not fire.settled and clock(fire, c)[0] == clock(initial, c)[0]:
                    fire.advance(limit=1)
                RET(fire, loc(c))
            fire.advance()
            drive = words(initial, fire)
            rows = {}
            for e in emitters:
                path = query[e]
                for launch in (3, 7):
                    ij = loc(payer)
                    power = 3 * TURNS + 1 - int(fire.stock[ij])
                    budget = {loc(h): 4 * TURNS for h in chain[1:-1]}
                    budget[ij] = power
                    for n, h in enumerate(path[:-1]):
                        # Four grants at V, three at each relay with one received deposit.
                        budget[loc(h)] = budget.get(loc(h), 0) + (4 if n == 0 else 3)
                    budget[loc(c)] = budget.get(loc(c), 0) + int(arm == "fill")
                    bank = reserve(fire, budget)
                    advance_reserved(bank, {ij: power}, limit=0)
                    survey_data = {}
                    retired = []
                    claims = []
                    switches = []
                    n = 0
                    began = heard = False

                    def turn(site, units, dest, label, keep):
                        k = loc(site)
                        advance_reserved(bank, {k: units}, limit=0)
                        out = []
                        for _ in range(3):
                            p = PAY(bank, k)
                            assert p and p[1] is not None
                            q = reg(site)["doors"][p[2] % 8]
                            ticket = [
                                site,
                                q,
                                sum(clock(bank, site)),
                                sum(clock(bank, q)),
                            ]
                            if q == dest:
                                out.append(ticket)
                            if q != dest or not keep:
                                retired.append([label, *ticket])
                                RET(bank, loc(q))
                        assert len(out) == 1
                        return out[0]

                    while not bank.settled:
                        p_before = clock(bank, payer)[1]
                        v_before = sum(clock(bank, v))
                        bank.advance(limit=1)
                        detection = False
                        for k in range(v_before, sum(clock(bank, v))):
                            op = int(bank.words(loc(v))[k]) % 8
                            if op >= 3:
                                assert began and not heard and arm != "silent"
                                RET(bank, loc(v))
                                heard = detection = True
                        paid_turn = clock(bank, payer)[1] != p_before
                        if paid_turn:
                            assert clock(bank, payer)[1] == p_before + 3
                            for h in reg(payer)["doors"]:
                                RET(bank, loc(h))
                        if detection and survey and launch == 7:
                            # Branch after V has caught its free signal, before another mark.
                            # Leave every clock site resting and remove the prepaid surplus.
                            cut = reserve(bank, [])
                            remaining = int(cut.stock[ij]) - 1
                            assert remaining >= 0
                            cut.stock[ij] -= remaining
                            cut.stock[cut.a.sink] += remaining
                            assert (cut.stock[: cut.a.sink] <= 1).all()
                            sky = reg(v)["incoming"][:2]
                            landmarks = [v, *sky, c]
                            if include_emitter:
                                landmarks.append(e)
                            assert len(set(landmarks)) == len(landmarks)
                            watch = set(landmarks).union(
                                *(reg(h)["doors"] for h in landmarks)
                            )
                            local = {
                                str(h): [int(cut.hand[loc(h)]), *clock(cut, h)]
                                for h in watch
                            }

                            def buy(h, N):
                                grants = {} if h is None else {loc(h): N}
                                shot = reserve(cut, grants)
                                advance_reserved(shot, grants)
                                assert shot.settled
                                return words(cut, shot)

                            survey_data = dict(
                                members=landmarks,
                                local=local,
                                blank=buy(None, 0),
                                columns={
                                    str(N): {str(h): buy(h, N) for h in landmarks}
                                    for N in (96, 192)
                                },
                                fuel=remaining,
                                book=bytes(cut.words(loc(v))).hex(),
                                prices=bids(cut),
                            )
                        if not paid_turn:
                            continue
                        # A paid turn delivers a mark to V and restores relay readiness.
                        # Four grants work even if the relay began vacant. Remove the surplus.
                        for driver, target in zip(chain[1:-1], chain[2:], strict=True):
                            label = "motor relay" if target == v else "clock link"
                            turn(driver, 4, target, label, False)
                            RET(bank, loc(driver))
                        n += 1
                        if n == 2 and arm in ("fill", "drop"):
                            v_entry = sum(clock(bank, v))
                            old = bids(bank)
                            if arm == "fill":
                                assert bank.stock[loc(c)] == 0
                                advance_reserved(bank, [loc(c)], limit=0)
                            else:
                                assert bank.stock[loc(c)] == 1
                                RET(bank, loc(c))
                            switches.append([v_entry, old, bids(bank)])
                        if n == launch:
                            began = True
                            for j, h in enumerate(path[:-1]):
                                nxt = path[j + 1]
                                bank.mask[loc(h)] |= 16
                                claims.append(
                                    turn(
                                        h, 4 if j == 0 else 3, nxt, "request side", True
                                    )
                                )
                                RET(bank, loc(h))
                            assert bank.stock[loc(e)] == 2
                            if arm == "silent":
                                RET(bank, loc(e))
                            else:
                                bank.mask[loc(e)] |= 8
                    expected = not heard if arm == "silent" else allow_censored or heard
                    assert n == TURNS and expected, (
                        n,
                        heard,
                        arm,
                        e % 1000000,
                        payer % 1000000,
                        relay % 1000000,
                        [h % 1000000 for h in path],
                        words(fire, bank).get(str(v)),
                    )
                    fresh = words(fire, bank)
                    rows[f"{e}/{launch}"] = {
                        "prior": {
                            h: bytes(fire.words(loc(int(h)))).hex() for h in fresh
                        },
                        "words": fresh,
                        "request": claims,
                        "switches": switches,
                        "retired": retired,
                        "closing_bids": bids(bank),
                    }
                    if after_shot is not None:
                        rows[f"{e}/{launch}"]["after_shot"] = after_shot(
                            initial, fire, bank, c, v, reg, loc, words, clock, bids
                        )
                    if survey:
                        rows[f"{e}/{launch}"]["survey"] = survey_data
            trials[arm] = {
                "drive": drive,
                "opening_bids": bids(initial),
                "restored_bids": bids(fire),
                "books": rows,
            }
        return dict(
            receiver=v,
            requests=query,
            rounds=TURNS,
            relay=relay,
            payer=payer,
            fill=extra,
            trials=trials,
        )

    return BASE["capture"](width, False, prepared=expose)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--second", "--survey"}:
        raise SystemExit("Enable assertions.")
    second = "--second" in sys.argv
    survey = "--survey" in sys.argv
    box = {str(w): capture(w, second, survey) for w in (14, 18)}
    if survey:
        old = BASE["load"](HERE / ("second.json.gz" if second else "books.json.gz"))
        stripped = {}
        for w, data in box.items():
            readings = {}
            for arm, t in data["trials"]["ring"]["trials"].items():
                for key, row in t["books"].items():
                    values = row.pop("survey")
                    if values:
                        readings[f"{arm}/{key}"] = values
            assert json.loads(json.dumps(data["trials"])) == old[w]["trials"]
            stripped[w] = {"roster": data["roster"], "readings": readings}
        box = stripped
    raw = json.dumps(
        box,
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    out = HERE / ("second.json.gz" if second else "books.json.gz")
    if survey:
        out = HERE / ("second-survey.json.gz" if second else "survey.json.gz")
    if "--record" in sys.argv:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("All source, enquiry, motor and free-pulse records reproduced.")

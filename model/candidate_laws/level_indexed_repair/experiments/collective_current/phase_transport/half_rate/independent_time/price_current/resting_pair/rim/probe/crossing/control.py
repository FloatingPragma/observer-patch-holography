"""Equal-cost interventions, repeated requests and a separate clock check."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
VFY = run_path(str(HERE / "read.py"))
LAB, Q, F, R, U, C, X, H, V, Y, D, P, S, CHART = (
    VFY[name] for name in "LAB Q F R U C X H V Y D P S CHART".split()
)
OUT = HERE / "control.json.gz"
T = 65174
Z = 65173
ONE = "CHHVYYDC"
SWAP = "CHVHYYDC"
REPLAY = (ONE + "X", ONE * 2, SWAP + "VYD", SWAP * 2)
SETTINGS = ((D,), (T,), (Z, Z), (D, Z), (T, Z), (D, T))


def baseline():
    return VFY["load"](
        LAB["FILE"], "e79481563d020eaf93e8bb96d8397025e57fde6f212a2eab499189163e71b75f"
    )


def acquire():
    src = run_path(str(R["LAB"] / "passive_run.py"))
    paid = run_path(str(HERE.parents[2] / "acquire.py"))
    base, nodes, ring, shifts, _ = src["prepare"](202, False)
    slot = 3 + CHART[U][1].index(P)
    pay = src["LAB"]["PAY"]
    keys, rows = baseline()
    assert keys == sorted(nodes)
    output = []
    for case, site, start, before, lengths, pages, samples in rows:
        amounts, doors = src["openings"]()[case]
        hot = src["FULL"]["launch"](
            base,
            nodes,
            ring,
            amounts,
            [(j + k) % 3 for j, k in zip(doors, shifts, strict=True)],
        )
        stock = hot.a.stock.copy()
        stock[nodes[LAB["A"]["B"]]] += 1
        stock[nodes[site]] += 6
        bank = type(hot)(replace(hot.a, sources=[], mask=hot.a.mask * 0, stock=stock))
        while bank.words(nodes[U]).tobytes().count(slot) < 9:
            assert not bank.settled
            bank.advance(limit=1)
        bank.advance(limit=1)
        cut = dict(zip(keys, lengths, strict=True))
        assert all(
            bank.words(nodes[w]).tobytes() == bytes.fromhex(p)[: cut[w]]
            for w, p in zip(keys, pages, strict=True)
        )
        more = {plan: LAB["request"](bank, nodes, pay, plan, cut) for plan in REPLAY}
        interventions = []
        if site == 62094:
            for setting in SETTINGS:
                grant = [nodes[w] for w in setting]
                fork = paid["reserve"](bank, grant)
                paid["advance_reserved"](fork, grant, limit=0)
                tickets = [
                    list(map(int, pay(fork, nodes[w]))) for w in setting if w != Z
                ]
                assert not fork.remaining
                stop = {a: len(fork.words(nodes[a])) for a in keys}
                test = LAB["request"](fork, nodes, pay, ONE, stop)
                fork.advance()
                assert fork.settled
                continuation = [
                    fork.words(nodes[a])[cut[a] :].tobytes().hex() for a in keys
                ]
                interventions.append(
                    [setting, tickets, list(stop.values()), test, continuation]
                )
        output.append([case, site, more, interventions])
    raw = json.dumps(output, separators=(",", ":")).encode()
    if sys.argv[1:] == ["--record"]:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
    print(sha256(raw).hexdigest())


def timing_tools():
    timing = run_path(str(HERE.parents[1] / "relay/causal/read.py"))
    cal, chart, _, panel = timing["R"]["clock"]()
    return timing, cal, chart, panel


def check_clock(tools, books):
    # Only these three ordinary books enter this two-interval comparison.
    timing, cal, chart, _ = tools
    a = timing["A"]
    sent, got, n, _ = a["ledger"](chart, books, {U, P, S}, 22)
    edges = a["matched"](sent, got)
    timing["CL"]["witness"](edges)
    routes = {}
    for (w, v, _), (i, j) in edges.items():
        assert (w, i, v) not in routes
        routes[w, i, v] = (j, (("h", w, n[w, i]), ("f", w, v)))
    for i, v in ((17, S), (18, P)):
        j, terms = routes[U, i, v]
        k, more = routes[v, j, U]
        assert k == i + 1 and timing["CL"]["compare"](cal, terms + more, cal[2]), (
            i,
            v,
            j,
            k,
            terms,
            more,
        )


def verify():
    keys, rows = baseline()
    interventions = VFY["load"](
        OUT, "e0981efbaa814affd530b8a70c4bd3c6accb57a2e58b5dd4ba61fd618e6ed15c"
    )
    tools = timing_tools()
    for row, (case, site, replays, settings) in zip(rows, interventions, strict=True):
        assert row[:2] == [case, site] and tuple(replays) == REPLAY
        _, _, start, _, lengths, pages, samples = row
        books = F["decode"](keys, pages)
        pre, status, state = VFY["cut"](keys, start, site, 6, 3, books, lengths, case)
        assert len(list(Q["intakes"](CHART, pre[U]))) == 17
        check_clock(tools, books)
        h = site == 65244
        r = C if h else Z
        for plan, result in replays.items():
            answer = VFY["read_test"](status, pre, plan, result)
            assert result[0][:8] == samples[plan[:8]][0]
            assert (
                answer[8:]
                == {
                    ONE + "X": (C if h else None,),
                    ONE * 2: (None, X, None, None, None, None, None, None),
                    SWAP + "VYD": (Y, D, r),
                    SWAP * 2: (None, X, Y, None, D, None, r, X if h else None),
                }[plan]
            )
        assert [tuple(v[0]) for v in settings] == ([] if h else list(SETTINGS))
        for setting, tickets, stop, test, continuation in settings:
            after = pre.copy()
            changed = status.copy()
            for w in setting:
                n, d = changed[w]
                changed[w] = n + 1, d
            for w, ticket in zip([w for w in setting if w != Z], tickets, strict=True):
                door = changed[w][1]
                assert VFY["offer"](changed, w) == Z
                slot = 3 + CHART[Z][1].index(w)
                assert ticket == [
                    w,
                    Z,
                    door,
                    slot,
                    1 + sum(t < 3 for t in after[w]),
                    1 + sum(t >= 3 for t in after[Z]),
                ]
                after[w] += bytes([door])
                after[Z] += bytes([slot])
            assert [len(after[w]) for w in keys] == stop
            assert all(
                changed[w]
                == (n + len(setting) * (w == Z), (d + (w in setting and w != Z)) % 3)
                for w, (n, d) in status.items()
            )
            assert VFY["isolated"](changed) == VFY["isolated"](state)
            full = F["decode"](
                keys,
                [pre[w].hex() + p for w, p in zip(keys, continuation, strict=True)],
            )
            assert all(full[w].startswith(after[w]) for w in keys)
            route = VFY["read_test"](changed, after, ONE, test)
            assert route == (
                U,
                64786,
                V,
                Y,
                65252,
                D,
                C if D in setting else Z,
                X if D in setting else None,
            )
            future = list(Q["intakes"](CHART, full[U][len(pre[U]) :]))
            assert future[:2] == [
                (C, S),
                tuple(
                    v
                    for v, w in ((C, D), (S, T), (P, None))
                    if w is None or w in setting
                ),
            ]
            check_clock(tools, full)
    print(
        "All 24 follow-ups and 18 interventions checked. C joins P in all three one-grant D trials, contrary to P alone."
    )
    print(
        "All 12 two-grant contrasts match. U→S→U and U→P→U time both gaps on all 24 free copies."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    if not sys.argv[1:]:
        verify()
    elif sys.argv[1:] in (["--replay"], ["--record"]):
        acquire()
    else:
        raise SystemExit("Run without flags to verify, or --replay to reproduce.")

"""Independently date every hop, including early replies that took a different route."""

import argparse
from fractions import Fraction
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[1] / "cut_variance"
sys.path.insert(0, str(CUT / "entropy_volume/material_probe"))
from read_probe import MASKS, after_source, book, load  # noqa: E402

GO, OUT, BACK = 4, 8, 16
PATHS = ("43-66", "95-66", "43-64-93-126-95", "95-126-93-64-43", "43-66-95")


def events(state, home, words):
    st = state[home]
    cr = st["credit"]
    debits = list(st["sent"])
    received = {}
    out = []
    for entry, w in enumerate(words, cr + st["debit"] + 1):
        op, mask = w & 7, w >> 3
        if op < 3:
            peer = st["near"][op]
            debits[op] += 1
            key = (home, op, debits[op])
            action = "pay"
        else:
            peer = st["priority"][op - 3]
            side = state[peer]["near"].index(home)
            received[peer] = received.get(peer, state[peer]["sent"][side]) + 1
            key = (peer, side, received[peer])
            cr += 1
            action = "hear"
        out.append((entry, cr, action, peer, key, mask))
    return out


def first(rows, action, peer=None, mark=0, after=0):
    return next(
        (
            e
            for e in rows
            if e[0] > after
            and e[2] == action
            and (peer is None or e[3] == peer)
            and e[5] & mark == mark
        ),
        None,
    )


def scan(state, rec, path):
    route = path + path[-2::-1]
    mid = len(path) - 1
    logs = {h: events(state, h, w) for h, w in book(rec["words"]).items()}
    call = logs[path[0]]
    start = [e for e in logs[66] if e[2:4] == ("hear", 45)][7]
    go = first(call, "hear", 66, GO)
    source = first(logs[66], "pay", path[0], GO, after=start[0])
    assert source[4:] == go[4:]
    triggers = [go]
    for i, h in enumerate(route[1:], 1):
        triggers.append(first(logs[h], "hear", route[i - 1], OUT if i <= mid else BACK))
    assert [i for i, e in enumerate(triggers) if e is not None] == rec["armed"]
    hops = []
    failure = None
    for i, (a, b) in enumerate(zip(route, route[1:])):
        trigger = triggers[i]
        if trigger is None:
            failure = dict(sender=a, receiver=b, reason="trigger absent")
            break
        mark = OUT if i < mid else BACK
        sent = first(logs[a], "pay", b, after=trigger[0])
        if sent is None:
            failure = dict(sender=a, receiver=b, reason="no later addressed issue")
            break
        assert sent[5] & mark
        hit = triggers[i + 1]
        # A downstream observer may hear the same mark from the appointed
        # neighbour before this relay has heard its own enrolled request.
        # Preserve any such mismatch as a failed route certificate.
        matching = [e for e in logs[b] if e[2] == "hear" and e[4:] == sent[4:]]
        assert len(matching) == 1 and hit is not None
        if sent[4:] != hit[4:]:
            assert hit[0] < matching[0][0]
            failure = dict(
                sender=a,
                receiver=b,
                reason="earlier marked ticket from the same neighbour",
                accepted=hit[4],
                acceptedDate=hit[1],
                addressed=sent[4],
                addressedDate=matching[0][1],
            )
            break
        hops.append(
            dict(
                sender=a,
                receiver=b,
                ticket=sent[4],
                payload=sent[5],
                issue=sent[1],
                receipt=hit[1],
                wait=sent[1] - trigger[1],
            )
        )
    complete = len(hops) == len(route) - 1
    first_back = first(call, "hear", mark=BACK)
    elapsed = None
    turn = None
    if complete:
        elapsed = hops[-1]["receipt"] - hops[0]["issue"]
        turn = hops[mid]["wait"]
        assert elapsed >= 1
    return dict(
        hops=hops,
        complete=complete,
        failure=failure,
        callerElapsed=elapsed,
        remoteWait=turn,
        throughAny=(
            dict(
                peer=first_back[3],
                ticket=first_back[4],
                credit=first_back[1],
                elapsed=first_back[1] - hops[0]["issue"] if hops else None,
            )
            if first_back
            else None
        ),
    )


def compare(arms):
    full = [arms[k]["3"] for k in PATHS]
    if not all(r["complete"] for r in full):
        return None
    x, y, b, reverse, via = (r["callerElapsed"] for r in full)
    ratio = Fraction(b, reverse)
    sides = (Fraction(x), ratio * y, Fraction(b))
    margin = sum(sides) - 2 * max(sides)
    # Difference of two observations in 43's own units; no clock-ratio fit.
    return dict(
        ratio=str(ratio),
        triangleMargin=str(margin),
        lengths=list(map(str, sides)),
        bypassMinusVia66=b - via,
        allHandlingZero=all(h["wait"] == 0 for r in full for h in r["hops"][1:]),
    )


def read():
    books = load(HERE / "surveys.json.gz")
    out = {}
    for seed in (1500, 1501):
        raw = load(
            (CUT if seed == 1500 else CUT / "nested_sources")
            / f"books-202-{seed}.json.gz"
        )
        sites = {int(h): v for h, v in raw["sites"].items()}
        bymask = out[str(seed)] = {}
        for m in MASKS:
            key = str(m)
            state = after_source(
                sites, book(raw["modes"]["location"]["runs"][key]["words"])
            )
            rows = books[str(seed)][key]
            assert set(rows) == set(PATHS)
            arms = {}
            for name in PATHS:
                path = tuple(map(int, name.split("-")))
                arms[name] = {d: scan(state, rows[name][d], path) for d in ("0", "3")}
                off, on = arms[name]["0"], arms[name]["3"]
                assert off["hops"][: len(path) - 1] == on["hops"][: len(path) - 1]
            comp = compare(arms)
            funded = [arms[p]["3"] for p in PATHS]
            assert all(r["complete"] and r["remoteWait"] == 0 for r in funded)
            assert (
                comp["bypassMinusVia66"] == 5 and Fraction(comp["triangleMargin"]) < 0
            )
            print(
                seed,
                key,
                [r["3"]["callerElapsed"] for r in arms.values()],
                [r["0"]["callerElapsed"] for r in arms.values()],
                comp,
                flush=True,
            )
            bymask[key] = dict(arms=arms, comparison=comp)
    unfunded = [
        arm["0"]
        for rows in out.values()
        for row in rows.values()
        for arm in row["arms"].values()
    ]
    assert sum(r["complete"] for r in unfunded) == 61
    assert all(
        r["failure"]["reason"] == "earlier marked ticket from the same neighbour"
        for r in unfunded
        if not r["complete"]
    )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled")
    data = json.dumps(read(), sort_keys=True, separators=(",", ":")) + "\n"
    target = HERE / "readings.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(data.encode(), mtime=0))
    else:
        assert gzip.decompress(target.read_bytes()).decode() == data

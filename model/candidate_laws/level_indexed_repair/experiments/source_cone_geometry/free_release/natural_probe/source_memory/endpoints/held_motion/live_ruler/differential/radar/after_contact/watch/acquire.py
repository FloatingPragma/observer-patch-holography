"""Keep one distant direct pilot running and report a specified native science receipt."""

from collections import deque
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
LIVE, CLOCK, N, READER = (A[k] for k in ("LIVE", "CLOCK", "N", "READER"))
H = 258
PILOT_BUDGET = 150


def arrangement(chart, path, sink):
    parent = {H: None}
    todo = deque([H])
    while todo:
        u = todo.popleft()
        for v in sorted(chart[u][0]):
            if v != sink and v not in parent:
                parent[v] = u
                todo.append(v)
    choices = []
    for k in chart:
        dist = READER["distances"](chart, [k])
        if any(
            dist[h] <= j + 1 for j, h in enumerate([H] + [v for _, _, v in path[:14]])
        ):
            continue
        for r in chart[k][0]:
            if r not in parent:
                continue
            chain = [r]
            while chain[-1] != H:
                chain.append(parent[chain[-1]])
            chain.reverse()
            if k not in chain:
                choices.append((len(chain), k, r, chain))
    _, k, r, chain = min(choices)
    return k, r, chain


def shot(bank, chart, k, r, corridor, mode, gate, mute=False):
    reserve = {h: 12 for h in corridor}
    reserve[k] = PILOT_BUDGET
    child = N["reserve"](bank, reserve)
    child.mask[:] &= 24
    child.mask[k] |= 4
    N["advance_reserved"](child, {H: 1, k: PILOT_BUDGET}, limit=0)
    science_gate = mode == "science"
    route = corridor if science_gate else list(reversed(corridor)) + corridor[1:]
    # Replies to an R-initiated calibration change to a distinct bit at H.
    stage = 0
    marks = 0
    received = []
    funded = []
    k_port = 3 + chart[r][1].index(k)
    cuts = []
    marker = 1
    while marks < 42:
        old_counts = {
            h: int(child.debit[h] + child.credit[h]) for h in {H, r, route[stage]}
        }
        child.advance(limit=1)
        new = {h: child.words(h)[a:].tolist() for h, a in old_counts.items()}
        if stage == 0:
            if science_gate:
                ready = int(child.credit[H]) - int(bank.credit[H]) >= gate
            else:
                ready = marks + sum(b % 8 == k_port for b in new[r]) >= gate
        else:
            port = 3 + chart[route[stage]][1].index(route[stage - 1])
            ready = any(b % 8 == port and b & (marker * 8) for b in new[route[stage]])
        marks += sum(b % 8 == k_port for b in new[r])
        if ready:
            h = route[stage]
            received.append([h, int(child.debit[h]), int(child.credit[h])])
            if stage == 0 and science_gate:
                cuts.append(LIVE["pages"](bank, child, chart))
            if stage == len(route) - 1:
                break
            if stage == 0 or not science_gate and h == H:
                if not science_gate and h == H:
                    marker = 2
                if not mute:
                    child.mask[h] |= marker
            # This is a local receipt-triggered funding instruction.
            N["advance_reserved"](child, {h: 3}, limit=0)
            funded.append([h, int(child.debit[h]) + int(child.credit[h])])
            stage += 1
        assert not child.settled
    if stage == len(route) - 1:
        # Keep the next K receipt so each detection has a two-sided local date.
        while True:
            n = int(child.debit[r] + child.credit[r])
            child.advance(limit=1)
            if any(w % 8 == k_port for w in child.words(r)[n:]):
                break
            assert not child.settled
    return dict(
        mode=mode,
        gate=gate,
        mute=mute,
        received=received,
        funded=funded,
        cuts=cuts,
        words=LIVE["pages"](bank, child, chart),
    )


def run():
    chart, _, _, banks = CLOCK["specimens"](2)
    bank = LIVE["purchase"](banks["direct"][2], {268: 1})
    old = LIVE["load"](HERE.parent / "books.json.gz")["cases"]["direct"]["flights"][
        "258"
    ]
    path, end = READER["flight"](old, H, chart, bank.a.sink)
    assert path[1] == path[13] == (293, 0, 258)
    k, r, chain = arrangement(chart, path, bank.a.sink)
    print("pilot", k, r, "route", chain, flush=True)
    roster = {h: [int(bank.debit[h]), int(bank.credit[h])] for h in chart}
    shots = {}
    for mode, gates in (("science", (1, 4)), ("cal", (2, 8))):
        for gate in gates:
            key = f"{mode}/{gate}"
            shots[key] = shot(bank, chart, k, r, chain, mode, gate)
            print(key, "arrivals", len(shots[key]["received"]), flush=True)
    shots["mute"] = shot(bank, chart, k, r, chain, "science", 1, True)
    return dict(k=k, r=r, route=chain, clocks=roster, shots=shots)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions")
    CLOCK["LAB"]["archive"](HERE / "watch.json.gz", run(), bool(sys.argv[1:]))

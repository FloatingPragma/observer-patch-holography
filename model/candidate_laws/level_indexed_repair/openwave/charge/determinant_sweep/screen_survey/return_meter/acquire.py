"""Let the launch or its paid substitute return, then bid after a third-neighbour clock."""

from dataclasses import replace
from collections import deque
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "acquire.py"))
LAW = SURVEY["spec"]["LAW"]
from continuation import advance_reserved, reserve
from engine import Settlement

MOUNTED = run_path(str(LAW / "experiments/particle_identification/matter"
                            / "signed/repeated_incidence/acquire.py"))["mounted"]
ARMS = ("circuit", "last_payer", "stopped", "no_launch")


def acquire(base, route, lane, mode):
    track = [2*home + (lane ^ (i % 2)) for i, home in enumerate(route)]
    source, first, last = track[0], track[1], track[-1]
    clock, = set(map(int, base.near[source])) - {first, last}
    assert clock // 2 not in route and base.active[clock]
    hands = np.zeros_like(base.hand)
    stocks = np.zeros_like(base.stock)
    for i, home in enumerate(route):
        for k in (0, 1):
            u = 2*home + k
            v = 2*route[(i+1) % len(route)] + 1-k
            hands[u] = base.near[u].tolist().index(v)
            stocks[u] = 1
    stocks[clock] = 1
    hands[clock] = base.near[clock].tolist().index(source)
    if mode in ("last_payer", "stopped", "dated_substitute"):
        stocks[first] = 0
    opening = replace(base, stock=stocks, hand=hands, mask=np.zeros_like(base.mask))
    detour = []
    if mode == "dated_substitute" and first == 0:
        # Shortest legal reporting path between Ada and the returning payer,
        # avoiding every intervening register of the original walk and the clock.
        queue = deque([(first,)])
        seen = set(track) | {clock}
        seen.remove(last)
        while queue:
            path = queue.popleft()
            if path[-1] == last:
                detour = [*path, source]
                break
            for v in sorted(map(int, base.near[path[-1]])):
                if v < base.sink and base.active[v] and v not in seen:
                    seen.add(v)
                    queue.append((*path, v))
        assert detour
    budget = {u: 5 for u in detour}
    budget.update({source: 5, clock: 1, last: 1, track[-2]: 1})
    bank = reserve(Settlement(opening).advance(), budget)
    log = []

    def fund(u):
        version = int(bank.debit[u] + bank.credit[u])
        advance_reserved(bank, [u], limit=0)
        log.append(["grant", u, version])

    def event(step):
        old = bank.debit.copy()
        result = step()
        fired = np.flatnonzero(bank.debit != old)
        assert len(fired) <= 1
        if len(fired):
            u = int(fired[0])
            door = int(bank.words(u)[-1])
            v = int(base.near[u, door])
            incoming = int(bank.words(v)[-1])
            assert 3 <= incoming < 6 and base.priority[v, incoming-3] == u
            log.append(["paid", u, v, door, incoming])
        return result

    def free_until(receiver):
        for _ in range(4*len(track)+8):
            event(lambda: advance_reserved(bank, limit=1))
            if bank.credit[receiver]:
                return
            assert not bank.settled
        raise AssertionError("Free flight failed to reach the enrolled receiver")

    if mode != "no_launch":
        fund(source)
        free_until(source if mode == "circuit" else first)
    if mode in ("stopped", "last_payer", "dated_substitute"):
        event(lambda: advance_reserved(bank))
        assert bank.settled
    if mode == "last_payer":
        fund(last)
        free_until(source)
    steering_refusals = []
    if mode == "dated_substitute":
        if last == 0:
            # A separately released predecessor dates Ada's last payment.
            fund(track[-2])
            free_until(source)
        else:
            assert first == 0
            for u, v in zip(detour, detour[1:]):
                while True:
                    dest = int(base.near[u, bank.hand[u]])
                    status = event(lambda: MOUNTED(bank, [u]))
                    if status == 8:
                        steering_refusals.append([len(log), u])
                        fund(u)
                        assert event(lambda: MOUNTED(bank, [u])) == 0
                    else:
                        assert status == 0
                    if v == dest:
                        break
    source_cut = list(bank.journal(source))
    witness_cut = list(bank.journal(first))
    fund(clock)
    assert event(lambda: MOUNTED(bank, [clock])) == 0
    prices, refusals = [], []
    for _ in range(3):
        price = 0
        while True:
            status = event(lambda: MOUNTED(bank, [source]))
            if status == 0:
                break
            assert status == 8 and price < 2
            refusals.append([len(log), int(bank.debit[source]+bank.credit[source])])
            fund(source)
            price += 1
        prices.append(price)
    result = dict(log=log, sourceCut=source_cut, witnessCut=witness_cut, prices=prices,
                  refusals=refusals, sourceBook=list(bank.journal(source)),
                  books={str(int(u)): bank.words(int(u)).tobytes().hex()
                         for u in np.flatnonzero(bank.debit+bank.credit)})
    if mode == "dated_substitute":
        result.update(detour=detour, steeringRefusals=steering_refusals)
    return result


def campaign(level, extra=False):
    base = SURVEY["prepare"](level, stock=1)
    drain, = np.flatnonzero(~base.active[:base.sink:2])
    survey = SURVEY["spec"]["Survey"](level, int(drain))
    cases = []
    for corners, contour in survey.pairs():
        # Keep the original launcher unless its third neighbour belongs to the
        # guide or a tested receiver door goes to the absorber.
        cut = next(i for i, h in enumerate(contour)
                   if all(v < base.sink and base.active[v] for v in base.near[2*h])
                   and any(v//2 not in contour for v in base.near[2*h]))
        rotated = contour[cut:]+contour[:cut]
        for sense in (1, -1):
            route = rotated if sense == 1 else [rotated[0], *rotated[:0:-1]]
            for lane in (0, 1):
                if extra and (corners != [0, 1] or lane != 1):
                    continue
                arms = ("dated_substitute",) if extra else ARMS
                rows = {arm: acquire(base, route, lane, arm) for arm in arms}
                cases.append(dict(corners=corners, rotation=cut, sense=sense, lane=lane,
                                  route=route, runs=rows))
    return cases


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for extra, filename in ((False, "books.json.gz"), (True, "dated.json.gz")):
        result = {level: campaign(level, extra) for level in (1, 2)}
        output = HERE / filename
        data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] and not output.exists():
            output.write_bytes(gzip.compress(data, mtime=0))
        assert gzip.decompress(output.read_bytes()) == data
    print("Reproduced 192 ordinary comparisons and 4 dated substitutes.")

"""Bea's next reply from only the three neighbours' dispatch prefixes."""
from bisect import bisect_left
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from journals import acquire, first_thin


def earlier(opening, streams, first):
    """Each stream is read once, stopping at the last issue of the short intake."""
    peers = list(map(int, opening.priority[0]))
    positions = dict.fromkeys(peers, 0)
    balance = dict.fromkeys(peers, 3)  # spendable above the one kept
    door = {}
    back = {u: list(opening.near[u]).index(0) for u in peers}
    height = 0
    while True:
        paid = []
        for u in peers:
            incoming = []
            op = int(next(streams[u])) & 7
            while op >= 3:
                incoming.append(op-3)
                op = int(next(streams[u])) & 7
            assert list(opening.priority[u]).index(0) in incoming
            balance[u] += len(incoming)
            count = min(3, balance[u])
            door.setdefault(u, op)
            for i in range(count):
                if i:
                    op = int(next(streams[u])) & 7
                assert op == door[u]
                door[u] = (op+1) % 3
                if op == back[u]:
                    paid.append(u)
            positions[u] += count + len(incoming)
            balance[u] -= count
        if len(paid) < 3:
            break
        height += 3
    # A full intake leaves Ada's first door unchanged. At each neighbour
    # allow every subset of payments from its other working contacts.
    addresses = {int(opening.near[0, (first+i) % 3]) for i in range(len(paid))}
    replies = {}
    for u in peers:
        others = sum(int(v >= 0 and v != 0) for v in opening.priority[u])
        need = (back[u] - door[u]) % 3 + 1
        replies[u] = sorted({balance[u] + (u in addresses) + n >= need for n in range(others+1)})
    candidates = set()
    if 7 in addresses and replies[7] == [True]:
        for signs in product(*(replies[u] for u in peers[:peers.index(7)])):
            candidates.add(height + len(paid) + 1 + sum(signs))
    return dict(launch=height+1, paid=paid, cut=positions, balance=balance,
                door=door, pays_back=replies, predictions=sorted(candidates))


def verify(seed, flipped):
    bank = acquire(seed, flipped)
    streams = {int(u): iter(bank.words(u)) for u in bank.a.priority[0]}
    p = earlier(bank.a, streams, int(bank.words(0)[0] & 7))
    # Recheck on physically truncated input streams before revealing Ada.
    cuts = {u: iter(bank.words(u)[:n]) for u, n in p['cut'].items()}
    assert p == earlier(bank.a, cuts, int(bank.words(0)[0] & 7))
    print(seed, flipped, p['launch'], p['predictions'], flush=True)
    assert p['launch'] == first_thin(bank.words(0))
    turn = bisect_left(bank.front[1, :bank.credit[7]], p['launch'])+1
    actual = bisect_left(bank.front[0, :bank.credit[0]], turn)+1
    assert turn <= bank.credit[7] and actual <= bank.credit[0]
    assert not p['predictions'] or actual in p['predictions']
    p.update(seed=seed, reversed_priority=flipped, turn=turn, observed=actual)
    return p


def main():
    runs = [verify(1477, False)]
    runs.extend(verify(s, flip) for s in range(20270101, 20270110) for flip in (False, True))
    path = HERE / 'prefix.json'
    if sys.argv[1:] == ['--record']:
        path.write_text('[\n' + ',\n'.join(json.dumps(p) for p in runs) + '\n]\n')
    assert json.loads(path.read_text()) == json.loads(json.dumps(runs))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()

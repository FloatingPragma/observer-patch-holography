"""Compare six successive two-payment intervals on the same release."""

from collections import Counter
from dataclasses import replace
import gzip
import json
import sys

import numpy as np
from acquire import HERE, Settlement, apparatus, neighbors, words


def expose(v, j, sign, wide):
    mesh, loc, ring, _ = apparatus(202, v, wide, False)
    hand = mesh.hand.copy()
    for i, h in enumerate(ring):
        k = neighbors(202, h).index(ring[(i + sign) % 5])
        for lane in range(2):
            hand[loc(2 * h + lane)] = k
    stock = mesh.stock.copy()
    stock[loc(2 * ring[j])] += 1
    bank = Settlement(replace(mesh, stock=stock, hand=hand))
    tickets = []
    for visit in range(12):
        previous = bank.debit.copy()
        bank.advance(limit=1)
        senders = np.flatnonzero(previous != bank.debit)
        if not len(senders):
            assert bank.stock[-1] == 1
            break
        (u,) = map(int, senders)
        h = mesh.names[u // 2]
        w = int(bank.words(u)[-1])
        native = neighbors(202, h)[w & 7]
        target = mesh.near[u, w & 7]
        if target == mesh.sink:
            assert native % 257 == 139
            credit = None
        else:
            assert (
                mesh.names[target // 2] == native
                and int(bank.words(target)[-1]) >> 3 == 0
            )
            credit = int(bank.credit[target])
        tickets.append(
            dict(
                sender=2 * h + u % 2,
                receiver=2 * native + 1 - u % 2,
                debit=int(bank.debit[u]),
                receipt=credit,
            )
        )
    return dict(tickets=tickets, words=words(bank))


def score(cases):
    scores = Counter()
    for key, case in cases.items():
        v, j, s = map(int, key.split("/"))
        _, _, ring, _ = apparatus(202, v, False, False)
        tickets = case["tickets"]
        for n, t in enumerate(tickets[:10], 1):
            assert t["sender"] == 2 * ring[(j + (n - 1) * s) % 5] + (n - 1) % 2
            assert (
                t["receiver"] == 2 * ring[(j + n * s) % 5] + n % 2 and t["receipt"] == 1
            )
        assert len(tickets) >= 11 and tickets[10]["debit"] == 2
        assert tickets[10]["receiver"] != 2 * ring[(j + 11 * s) % 5] + 1
        detector = 2 * ring[(j + 12 * s) % 5]
        unchanged = (
            len(tickets) == 12
            and tickets[11]["receipt"] is not None
            and tickets[11]["receiver"] == detector
        )
        scores["sixthCorrect" if unchanged else "sixthChanged"] += 1
        if any(t["receipt"] is None for t in tickets):
            scores["collector"] += 1
        elif tickets[-1]["receiver"] // 2 in ring:
            scores["inRing"] += 1
        else:
            scores["elsewhere"] += 1
    return scores


if __name__ == "__main__":
    cases = {}
    for v in range(12):
        for j in range(5):
            for sign in (-1, 1):
                c = expose(v, j, sign, False)
                assert c == expose(v, j, sign, True)
                cases[f"{v}/{j}/{sign}"] = c
    result = score(cases)
    data = json.dumps(
        dict(cases=cases, score=result), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "repeats.json.gz"
    if "--write" in sys.argv:
        path.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(path.read_bytes())
    print(result)

"""Reacquire fixed positively funded queries through the canonical repair law."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402


def release(parent, site):
    bank = reserve(parent, [site])
    advance_reserved(bank, [site])
    assert bank.settled
    return bank


def version(bank, site):
    return int(bank.credit[site] + bank.debit[site])


def arm(parent, bank, receivers):
    # Include both endpoints of all working payments incident to a named receiver.
    homes = set(receivers)
    for h in receivers:
        homes.update(int(i) for i in parent.a.near[h] if i < parent.a.sink and i >= 0)
    sites = {}
    for h in sorted(homes):
        begin = version(parent, h)
        near = [int(i) for i in parent.a.near[h]]
        priority = [int(i) for i in parent.a.priority[h]]
        record = dict(
            entry=begin,
            credit=int(parent.credit[h]),
            words=bank.words(h)[begin:].tobytes().hex(),
            near=near,
            priority=priority,
            sent=parent.sent[h].tolist(),
            received=[
                int(parent.sent[v, list(parent.a.near[v]).index(h)])
                if 0 <= v < parent.a.sink
                else 0
                for v in priority
            ],
        )
        if h == 0:
            record["retainedBeaCredit"] = bank.front[
                0, parent.credit[0] : bank.credit[0]
            ].tolist()
        sites[str(h)] = record
    return sites


def experiment(level, seed, donors, paths, readers):
    opening = prepare(level, seed=seed)
    root = Settlement(opening).advance()
    assert root.settled
    result = dict(
        level=level,
        seed=seed,
        bea=opening.bea,
        cold=root.fingerprint(),
        readers=readers,
        branches={},
    )
    for donor in donors:
        prepared = release(root, donor)
        data = {"source": arm(root, prepared, readers)}
        cache = {(): prepared}
        for path in paths:
            for depth, number in enumerate(path, 1):
                prefix = path[:depth]
                if prefix not in cache:
                    parent = cache[prefix[:-1]]
                    child = release(parent, number)
                    data["/".join(map(str, prefix))] = arm(parent, child, readers)
                    cache[prefix] = child
        result["branches"][str(donor)] = data
    return result

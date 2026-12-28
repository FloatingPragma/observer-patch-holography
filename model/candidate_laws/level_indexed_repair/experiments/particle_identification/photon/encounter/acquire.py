"""Resolve two independent, dated direction marks before and after the shared intake."""

import argparse
from collections import Counter
from dataclasses import replace
from functools import cache
import json

import numpy as np
from geometry import FACE, HERE, address, links, select
from patch_addresses import M
from engine import PAIRS
from continuation import reserve, advance_reserved
from engine import Settlement


def pages(bank, perm, u):
    result = []
    for k, code in enumerate(bank.page[perm[u]].tolist()):
        if code:
            credit, author = divmod(code, 1 << 32)
            result.append([*PAIRS[k], int(perm[author - 1]), credit])
    return result


@cache
def geometry():
    return select()


@cache
def base_arrays(reversed_priority):
    base = M
    _, _, junction, virgin = geometry()
    perm = np.arange(base.sink + 1, dtype=np.int32)
    perm[[0, 1, junction, junction + 1]] = [junction, junction + 1, 0, 1]
    names = base.names.copy()
    names[0], names[junction // 2] = names[junction // 2], names[0]
    near = perm[base.near[perm]]
    priority = np.full_like(near, -1)
    for u in np.flatnonzero(base.active):
        valid = [int(v) for v in base.near[u] if v != base.sink]
        order = sorted(valid, key=address, reverse=reversed_priority)
        priority[perm[u], : len(valid)] = perm[order]
    return replace(
        base,
        names=names,
        near=near,
        priority=priority,
        sources=perm[base.sources].tolist(),
        bea=int(perm[virgin]),
        active=base.active[perm],
        stock=base.stock[perm],
        hand=base.hand[perm],
        mask=base.mask[perm],
    ), perm


def preparation(setting, keys, reversed_priority):
    base, perm = base_arrays(reversed_priority)
    mesh = replace(
        base, stock=base.stock.copy(), hand=base.hand.copy(), mask=base.mask.copy()
    )
    guide, other, junction, virgin = geometry()
    for f, sign in ((FACE, 1), (other, -1)):
        for i, u in enumerate(f):
            mesh.hand[perm[u]] = links(u).index(f[(i + sign) % 6])
        mesh.mask[perm[f[0]]] = 4
        flip = f == other and keys == "same"
        mesh.mask[perm[f[2]]] = 2 if flip else 1
        mesh.mask[perm[f[4]]] = 1 if flip else 2
    for u, v in zip(guide[1:], guide[2:]):
        mesh.hand[perm[u]] = links(u).index(v)
    mesh.hand[perm[junction]] = links(junction).index(virgin)
    mesh.hand[perm[virgin]] = (links(virgin).index(junction) + 1) % 3
    starts = {
        "A": [FACE[0]],
        "B": [other[0]],
        "both": [FACE[0], other[0]],
        "stagger": [FACE[0]],
    }[setting]
    for u in starts:
        mesh.stock[perm[u]] += 1
    return mesh, perm


def events(setting, keys, reversed_priority):
    guide, second, junction, virgin = geometry()
    mesh, perm = preparation(setting, keys, reversed_priority)
    bank = Settlement(mesh)
    if setting == "stagger":
        bank = reserve(bank, [int(perm[second[0]])])
    ticks, all_edges = [], []
    stagger = None
    desired = 2 if setting in ("both", "stagger") else 1
    while bank.debit[0] < desired:
        before_credit, before_debit = bank.credit.copy(), bank.debit.copy()
        active_senders = np.flatnonzero(bank.stock[mesh.active] > 1)
        assert len(active_senders) <= 2
        eligible = [int(i) for i in np.flatnonzero((bank.stock > 1) & mesh.active)]
        sent_pages = {i: pages(bank, perm, int(perm[i])) for i in eligible}
        bank.advance(limit=1)
        assert not bank.settled
        changed = np.flatnonzero(
            (bank.credit != before_credit) | (bank.debit != before_debit)
        )
        # There are at most two movable units. Check that every new notebook
        # entry comes from a genuine physical side in the complete sphere.
        arrival_batch = []
        for i in changed:
            u = int(perm[i])
            assert links(u)
            start = int(before_credit[i] + before_debit[i])
            for offset, word in enumerate(bank.words(i)[start:]):
                op = int(word) & 7
                if op >= 3:
                    sender = int(perm[bank.priority[i, op - 3]])
                    if u == junction:
                        arrival_batch.append(
                            [
                                sender,
                                int(before_credit[i]) + offset + 1,
                                int(word) >> 3,
                                sent_pages[int(perm[sender])],
                            ]
                        )
                else:
                    v = int(perm[bank.near[i, op]])
                    assert v == links(u)[op] and links(v)
                    j = int(perm[v])
                    accepted = list(bank.words(j)[before_credit[j] + before_debit[j] :])
                    assert any(
                        (int(w) & 7) >= 3
                        and bank.priority[j, (int(w) & 7) - 3] == i
                        and (int(w) >> 3) == (int(word) >> 3)
                        for w in accepted
                    )
                    ordinal = int(bank.sent[i, op])
                    edge = [u, op, ordinal, v, int(before_credit[i]), int(word) >> 3]
                    all_edges.append(edge)
                    if u == junction:
                        ticks.append(
                            dict(
                                paidAt=int(before_credit[i]),
                                to=v,
                                side=op,
                                ordinal=ordinal,
                                payload=int(word) >> 3,
                                offered=sent_pages[int(i)],
                                recipientRetains=pages(bank, perm, v),
                                recipientCredit=int(bank.credit[j]),
                            )
                        )
        if arrival_batch:
            ticks.append(
                dict(
                    receipts=arrival_batch,
                    spendable=int(bank.stock[0] - 1),
                    held=pages(bank, perm, junction),
                )
            )
        if setting == "stagger" and stagger is None and bank.credit[perm[FACE[1]]] == 1:
            stagger = dict(triggerSite=FACE[1], credit=1, grantAt=second[0])
            advance_reserved(bank, [int(perm[second[0]])], limit=0)
        assert len(all_edges) < 40
    # Decode the first six physical transfers on each independently enrolled
    # source face. Their alternating sets of corner readers each count all six.
    laps = {}
    for name, face, sg in (("A", FACE, 1), ("B", second, -1)):
        if setting in ("A", "B") and name != setting:
            continue
        directed = [e for e in all_edges if e[0] in face and e[3] in face][:6]
        assert len(directed) == 6 and directed[0][0] == face[0]
        local = Counter()
        for u, _, _, v, _, _ in directed:
            assert v == face[(face.index(u) + sg) % 6]
            local[u] += sg
            local[v] += sg
        laps[name] = [sum(local[u] for u in face[start::2]) for start in (0, 1)]
    if setting == "both":
        assert [s.get("spendable") for s in ticks if "receipts" in s] == [2]
        assert [s["paidAt"] for s in ticks if "paidAt" in s] == [2, 2]
    if setting == "stagger":
        assert [s.get("spendable") for s in ticks if "receipts" in s] == [1, 1]
        assert [s["paidAt"] for s in ticks if "paidAt" in s] == [1, 2]
    return dict(
        laps=laps,
        junctionFrames=ticks,
        edges=all_edges,
        stagger=stagger,
        junctionBook=list(bank.journal(0)),
        virginBook=list(bank.journal(mesh.bea)),
    )


def experiment():
    guide, face2, j, v = geometry()
    exposures = {
        f"{setting}-{keys}-{order}": events(setting, keys, order == "reverse")
        for keys in ("distinct", "same")
        for order in ("physical", "reverse")
        for setting in ("A", "B", "both", "stagger")
    }
    support = sorted(
        {u for arm in exposures.values() for e in arm["edges"] for u in (e[0], e[3])}
    )
    return dict(
        positiveFace=FACE,
        negativeFace=face2,
        positiveApproach=guide,
        junction=j,
        namedNewReceiver=v,
        setup={k: address(k) for k in support},
        exposures=exposures,
    )


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--record", action="store_true")
    opts = cmd.parse_args()
    data = experiment()
    raw = json.dumps(data, separators=(",", ":")) + "\n"
    target = HERE / "receipts.json"
    if opts.record:
        target.write_text(raw)
    else:
        assert target.read_text() == raw
    for key, arm in data["exposures"].items():
        if key.startswith("both"):
            print(key, arm["junctionFrames"])

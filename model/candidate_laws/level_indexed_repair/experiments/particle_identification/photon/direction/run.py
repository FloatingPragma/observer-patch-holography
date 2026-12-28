"""Native handoffs, local first-lap circulation and acknowledged detector pages."""

import argparse
from dataclasses import replace
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW))
from engine import PAIRS, Settlement, prepare

FACE = [11, 24, 43, 64, 41, 22]
PATH = [11, 2, 1, 4, 13, 4]
FAMILIES = {"near": (24, 22), "far": (43, 41)}


@lru_cache(maxsize=2)
def cold_mesh(seed):
    return prepare(202, 1, seed=seed, stock=1)


def instrument(seed, sign, family, tags):
    cold = cold_mesh(seed)
    base = replace(
        cold, stock=cold.stock.copy(), hand=cold.hand.copy(), mask=cold.mask.copy()
    )
    base.stock[11] += 1
    dirs = sign
    for i, u in enumerate(FACE):
        base.hand[u] = base.near[u].tolist().index(FACE[(i + dirs) % 6])
    for u, v in zip(PATH[1:-1], PATH[2:]):
        base.hand[u] = base.near[u].tolist().index(v)
    early, late = FAMILIES[family]
    assert all(base.mask[x] == 0 for x in set(FACE + PATH))
    if tags != "blank":
        base.mask[11] = 4
        if tags == "together":
            base.mask[early] = 3
        else:
            base.mask[early], base.mask[late] = (1, 2) if tags == "forward" else (2, 1)

    # The C service records its two designated readers at 0 and an odd slot.
    # Move only their array names; working physical links and labels are kept.
    perm = np.arange(base.sink + 1, dtype=np.int32)
    perm[[0, 1, 4, 5]] = [4, 5, 0, 1]
    names = base.names.copy()
    names[0], names[2] = names[2], names[0]
    priority = base.priority[perm]
    mesh = replace(
        base,
        names=names,
        bea=int(perm[13]),
        sources=perm[base.sources].tolist(),
        near=perm[base.near[perm]],
        priority=np.where(priority < 0, -1, perm[priority]),
        active=base.active[perm],
        stock=base.stock[perm],
        hand=base.hand[perm],
        mask=base.mask[perm],
    )
    assert mesh.address(0) == base.address(4)
    assert mesh.address(mesh.bea) == base.address(13)
    return mesh, perm


def pages(bank, perm, u):
    out = []
    for i, code in enumerate(bank.page[perm[u]].tolist()):
        if code:
            credit, address = divmod(code, 1 << 32)
            out.append([*PAIRS[i], int(perm[address - 1]), credit])
    return out


def read_local_lap(bank, perm):
    scores = []
    for i, u in enumerate(FACE):
        p = perm[u]
        left, right = FACE[i - 1], FACE[(i + 1) % 6]
        score = 0
        for word in bank.words(p):
            op = int(word) & 7
            if op < 3:
                neighbour = int(perm[bank.near[p, op]])
                score += (neighbour == right) - (neighbour == left)
            else:
                neighbour = int(perm[bank.priority[p, op - 3]])
                score += (neighbour == left) - (neighbour == right)
        scores.append(score)
    return [sum(scores[::2]), sum(scores[1::2])]


def through_collection(bank, perm, versions, expected_pair):
    bank.advance()
    assert bank.settled
    indices = versions.copy()
    u = int(perm[2])
    sites = set()
    route = sha256()
    count = 0
    while u != bank.a.sink:
        sites.add(u)
        word = int(bank.words(u)[indices[u]])
        indices[u] += 1
        side = word & 7
        assert side < 3
        v = int(bank.near[u, side])
        route.update(f"{int(perm[u])},{side},{int(perm[v])}\n".encode())
        count += 1
        if v != bank.a.sink:
            receipt = int(bank.words(v)[indices[v]])
            indices[v] += 1
            assert receipt >> 3 == word >> 3 and (receipt & 7) >= 3
            assert bank.priority[v, (receipt & 7) - 3] == u
        u = v
    assert np.array_equal(indices, bank.debit + bank.credit)
    exterior = sorted(int(perm[u]) for u in sites if int(perm[u]) not in FACE)
    # Every exterior register first receives after the mask has reached 7
    # (or 0 in the blank control, which can collect other standard tags later).
    # For nonblank inputs no fresh pair can form there, and an existing
    # carried page survives at all later visits.
    if expected_pair:
        assert all(
            [row[:2] for row in pages(bank, perm, u)] == [expected_pair]
            for u in exterior
        )
    return dict(
        paymentsFrom2ThroughCollection=count,
        distinctExteriorStations=len(exterior),
        routeSHA256=route.hexdigest(),
    )


def run(seed, sign, family, tags):
    mesh, perm = instrument(seed, sign, family, tags)
    bank = Settlement(mesh)
    tickets, snapshots = [], {}
    source = FACE[0]
    while bank.credit[0] < 2:
        u = perm[source]
        debit = int(bank.debit[u])
        bank.advance(limit=1)
        assert not bank.settled
        if bank.debit[u] == debit:
            continue
        assert bank.debit[u] == debit + 1
        word = int(bank.words(u)[-1])
        side = word & 7
        assert side < 3
        v = bank.near[u, side]
        target = int(perm[v])
        receipt = int(bank.words(v)[-1])
        assert (receipt & 7) >= 3 and bank.priority[v, (receipt & 7) - 3] == u
        assert word >> 3 == receipt >> 3
        assert bank.stock[v] == 2 and np.all(bank.stock[mesh.active] >= 1)
        assert (bank.stock[mesh.active] - 1).sum() == 1
        tickets.append(
            [
                source,
                int(bank.credit[u]),
                side,
                int(bank.sent[u, side]),
                target,
                int(bank.credit[v]),
                word >> 3,
            ]
        )
        if len(tickets) == 6:
            lap = read_local_lap(bank, perm)
            assert lap == [6 * sign] * 2
        if target in PATH[1:]:
            snapshots[len(tickets)] = [
                target,
                int(bank.credit[v]),
                pages(bank, perm, target),
            ]
        if source == 11 and target == 2:
            outlet_versions = (bank.debit + bank.credit).copy()
            mechanics = sha256(
                bank.stock.tobytes()
                + bank.hand.tobytes()
                + bytes([int(bank.progress[0]) % 2])
            ).hexdigest()
        source = target
        assert len(tickets) <= 17
    ordered = FACE if sign == 1 else [FACE[0], *FACE[:0:-1]]
    expected = ordered + ([] if sign == 1 else FACE) + PATH
    assert expected == [tickets[0][0], *[t[4] for t in tickets]]
    direct = tickets[-5]
    assert direct[0] == 11 and direct[2:5] == [2, 1, 2]
    ans = pages(bank, perm, 4)
    assert ans == pages(bank, perm, 13)
    reporting = list(bank.witnesses())
    if tags in ("forward", "swapped"):
        expected_pair = [0, 2] if ((sign == 1) == (tags == "forward")) else [1, 2]
        assert len(ans) == 1 and ans[0][:2] == expected_pair
        assert set(ack["AdaAcknowledgementCredit"] for ack in reporting) == {2}
    else:
        assert ans == [] and reporting == []
    result = dict(
        lapFromEachGroup=lap,
        tickets=tickets,
        carriedPages=snapshots,
        first4=next(v for v in snapshots.values() if v[0] == 4),
        journal4=list(bank.journal(0)),
        journal13=list(bank.journal(mesh.bea)),
        commonPages=ans,
        acknowledged=reporting,
        mechanicsAtOutlet=mechanics,
    )
    result["continuation"] = through_collection(
        bank, perm, outlet_versions, ans[0][:2] if ans else None
    )
    return result


def experiment():
    out = {}
    for seed in (1499, 1501):
        for family in FAMILIES:
            for tags in ("forward", "swapped", "together", "blank"):
                arms = [run(seed, sign, family, tags) for sign in (1, -1)]
                compact4 = [
                    [
                        {k: v for k, v in e.items() if k != "acknowledged"}
                        for e in a["journal4"]
                    ]
                    for a in arms
                ]
                assert compact4[0] == compact4[1]
                assert arms[0]["journal13"] == arms[1]["journal13"]
                assert arms[0]["mechanicsAtOutlet"] == arms[1]["mechanicsAtOutlet"]
                assert arms[0]["continuation"] == arms[1]["continuation"]
                assert arms[0]["tickets"][-5][6] == arms[1]["tickets"][-5][6]
                for arm in arms:
                    assert all(
                        t[6] == (0 if tags == "blank" else 7)
                        for t in arm["tickets"][-5:]
                    )
                if tags in ("forward", "swapped"):
                    assert arms[0]["commonPages"] != arms[1]["commonPages"]
                else:
                    assert arms[0]["journal4"] == arms[1]["journal4"]
                out[f"{seed}-{family}-{tags}"] = dict(
                    positive=arms[0], negative=arms[1]
                )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    data = experiment()
    raw = json.dumps(data, separators=(",", ":")) + "\n"
    target = HERE / "readings.json"
    if args.record:
        target.write_text(raw)
    else:
        assert target.read_text() == raw
    print(len(data), "paired exposures, two directions per pair")
    for name, trial in data.items():
        if name.startswith("1499"):
            print(name, [arm["commonPages"] for arm in trial.values()])

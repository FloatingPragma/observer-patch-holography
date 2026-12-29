"""Enroll the source and a later analyzer choice on two paid preparation lines."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1] / "static_response"
SPATIAL = STATIC / "return_spectrum/independent_clock/spatial_work"
LAB = run_path(str(SPATIAL / "acquire.py"))
API, SMALL, PAY = (LAB[k] for k in ("API", "SMALL", "PAY"))
S = API["S"]


def arm(mesh, ids, ring, opening, setup, x, y, marks, science):
    names = {v: int(k) for k, v in ids.items()}
    routes = [[[ids[u] for u in path] for path in pair] for pair in setup["routes"]]
    witness = ids[setup["witness"]]
    source, motor = ring[0], ring[6]
    origins = [p[0][0] for p in routes]
    catch = routes[0][1][-1]
    allsites = {u for pair in routes for path in pair for u in path}
    watched = sorted(allsites | set(ring) | {witness})
    assert all(
        p[0][0] == p[1][0] and p[0][-1] == motor and p[1][-1] == catch for p in routes
    )
    left, right = ({u for pair in routes for u in pair[j]} for j in (0, 1))
    assert left & right == set(origins) and witness not in allsites
    assert allsites & set(ring[:12]) == {motor}
    masks = np.zeros_like(mesh.mask)
    masks[origins] = marks
    masks[witness] = 8
    hands = opening.copy()
    stock = np.zeros_like(mesh.stock)
    stock[list(allsites | set(ring[:12]))] = 1
    stock[[motor, catch]] = 0

    def aim(u, v):
        return mesh.near[u].tolist().index(v)

    # All branches of the two delivery trees point towards their respective lab.
    # Each marked origin can pay the science branch, then the reference branch.
    aimed = {}
    for first, second in routes:
        for path in (first, second):
            for u, v in zip(path[1:], path[2:]):
                assert aimed.setdefault(u, v) == v
                hands[u] = aim(u, v)
        z = first[0]
        assert (aim(z, first[1]) + 1) % 3 == aim(z, second[1])
        hands[z] = aim(z, second[1])
    hands[origins[x]] = aim(origins[x], routes[x][0][1])
    hands[catch] = aim(catch, witness)
    cold = S.Settlement(replace(mesh, hand=hands, stock=stock, mask=masks)).advance()
    assert cold.settled and not len(cold.tape)
    power = 36
    budget = [origins[x], *origins, source, *([motor] * (power + 1))]
    bank = S.reserve(cold, budget)

    def fund(b, u):
        S.advance_reserved(b, [u], limit=0)

    def ticket(b, u):
        t = PAY(b, u)
        if t is None:
            return None
        v = int(b.near[u, t[2] & 7])
        assert t[2] >> 3 == t[3] >> 3
        assert int(b.priority[v, (t[3] & 7) - 3]) == u
        return [names[u], names[v], *t[2:]]

    def deliver(path):
        fund(bank, path[0])
        out = []
        for u, v in zip(path, path[1:]):
            row = ticket(bank, u)
            assert row is not None and row[1] == names[v]
            out.append(row)
        return out

    def words():
        return {
            str(names[u]): bank.words(u).tobytes().hex()
            for u in watched
            if bank.credit[u] + bank.debit[u]
        }

    def prices():
        result = []
        for u in ring[:6]:
            child = S.reserve(bank, [u] * 3)
            spent, jobs = 0, []
            for _ in range(3):
                while (row := ticket(child, u)) is None:
                    fund(child, u)
                    spent += 1
                jobs.append([spent, *row])
            result.append(jobs)
        return result

    def pages(u):
        return [
            [k, int(w) >> 32, names[(int(w) & 0xFFFFFFFF) - 1]]
            for k, w in enumerate(bank.page[u])
            if w
        ]

    def detector_state(u):
        return dict(
            words=bank.words(u).tobytes().hex(),
            stock=int(bank.stock[u]),
            hand=int(bank.hand[u]),
            labels=int(bank.mask[u]),
            pages=pages(u),
            known=bank.known[u].tolist(),
        )

    source_prep = deliver(routes[x][0])
    assert bank.stock[motor] == 1 and bank.mask[motor] == marks[x]
    S.advance_reserved(bank, [motor] * power, limit=0)
    turns, retirements, gates, dates = [], [], {}, []
    reference = None
    for _ in range(100):
        old_motor, old_source = int(bank.debit[motor]), int(bank.debit[source])
        bank.advance(limit=1)
        if bank.debit[motor] != old_motor:
            assert bank.debit[motor] == old_motor + 3
            turns.append([int(bank.credit[source]), int(bank.debit[source])])
            for v in bank.near[motor]:
                assert bank.stock[v] >= 1
                retirements.append(
                    [
                        names[int(v)],
                        int(bank.credit[v]),
                        int(bank.debit[v]),
                        int(bank.stock[v]),
                        int(bank.stock[mesh.sink]),
                    ]
                )
                bank.stock[v] -= 1
                bank.stock[mesh.sink] += 1
            if len(turns) == 1 and science:
                fund(bank, source)
        if bank.debit[source] != old_source:
            assert bank.debit[source] == old_source + 1
            dates.append(len(turns))
        # Late choice uses only the first science issue; clock-only blanks use tick 2.
        if reference is None and (dates or (not science and len(turns) == 2)):
            prior = words()
            assert not bank.credit[catch]
            reference = deliver(routes[y][1])
            assert bank.stock[catch] == 1 and bank.mask[catch] == marks[y]
            ready = [detector_state(catch), detector_state(witness)]
        arrived = int(bank.credit[source]) - len(turns)
        if (
            science
            and len(turns)
            and arrived == bank.debit[source]
            and arrived in (0, 1)
            and str(arrived) not in gates
        ):
            gates[str(arrived)] = prices()
        if bank.credit[witness] or (not science and len(turns) == power // 3):
            break
    else:
        raise AssertionError("Unfinished readout")
    assert reference is not None
    assert ticket(bank, catch) is None
    assert bank.debit[catch] == int(science)
    assert sum(len(bytes.fromhex(v)) for v in words().values()) == int(
        bank.credit.sum() + bank.debit.sum()
    )
    return dict(
        source=source_prep,
        reference=reference,
        beforeChoice=prior,
        ready=ready,
        books=words(),
        turns=turns,
        retires=retirements,
        prices=gates,
        dates=dates,
        stock=[int(bank.stock[catch]), int(bank.stock[witness])],
        catcherPages=pages(catch),
        witnessPages=pages(witness),
    )


def run(level, shot):
    raw = json.loads(
        gzip.decompress(
            (
                STATIC / ("books.json.gz" if level == 202 else "small.json.gz")
            ).read_bytes()
        )
    )
    layout = json.loads((HERE / "layouts.json").read_text())[f"{level}/{shot}"]
    if level == 202:
        mesh, ids, _ = API["LAB"]["apparatus"](6)
    else:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        ids = {u: u for u in range(mesh.sink)}
    loc = [ids[k] for k in raw["sites"]]
    names = {v: int(k) for k, v in ids.items()}
    watched = (
        set(raw["sites"])
        | {layout["witness"]}
        | {u for pair in layout["routes"] for path in pair for u in path}
    )
    chart = {
        str(k): [
            [names.get(int(v)) for v in row]
            for row in (mesh.near[ids[k]], mesh.priority[ids[k]])
        ]
        for k in watched
    }
    initial = np.zeros_like(mesh.hand)
    initial[loc[:12]] = raw["initial"]
    for old in raw["groups"]["far/0"][:shot]:
        for i, words in old.items():
            u = loc[int(i)]
            initial[u] = (
                int(initial[u]) + sum(w < 3 for w in bytes.fromhex(words))
            ) % 3
    cases = {}
    for science in (True, False):
        for x in range(3):
            for y in range(3):
                if not science and x != y:
                    continue
                key = f"{x}/{y}/" + ("on" if science else "off")
                cases[key] = arm(
                    mesh, ids, loc, initial, layout, x, y, [1, 2, 4], science
                )
    return dict(chart=chart, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions and optional --record for a missing archive.")
    result = {
        f"{level}/{shot}": run(level, shot) for level in (1, 202) for shot in (22, 152)
    }
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Reproduced every native preparation, three-tick survey, late choice and receiver book on both ring mountings."
    )

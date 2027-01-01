"""Pay six test jobs between grants four and five of each controlled inquiry."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
N, W, P, Z = CREW = A["T"]["LAB"]["CREW"]
B = A["RIG"]["LAB"]
ORDERS = ("PNNWWPNNWP", "NNNNWWWPPP")


def run(base, lab, commands, order):
    buyers = sorted(set(map(int, lab["chart"])) - set(CREW))
    assert len(buyers) == 6
    scope = set(CREW) | set(buyers)
    for u in buyers:
        scope.update(v for v in lab["chart"][str(u)][0] if v is not None)
    size = (len(commands) + 1) * 80
    bank = B["clone"](base.b, base.ids, space=size, roster=sorted(scope))
    bank.front = np.pad(bank.front, ((0, 0), (0, size)))
    assert not bank.mask.any()
    app = B["Lab"](bank, base.ids)
    ids = app.ids
    graph = {
        str(v): [
            [app.names.get(int(x)) if x != bank.a.sink else None for x in side[ids[v]]]
            for side in (bank.near, bank.priority)
        ]
        for v in scope
    }
    assert all(graph[k] == v for k, v in lab["chart"].items())
    before = app.price_state(scope)
    old = bank.debit + bank.credit
    origin = int(bank.stock[bank.a.sink])
    tickets = []

    def clear(letter, retain=False):
        u = CREW["NWPZ".index(letter)]
        app.funds(u, 1)
        while u in CREW:
            i = ids[u]
            assert bank.stock[i] == 2
            app.command([i])
            u = app.names[int(bank.near[i, int(bank.hand[i] - 1) % 3])]
        assert u in buyers
        if not retain:
            app.park(u)

    def probe():
        for c in order[:4]:
            clear(c, True)
        requested = 0
        for j, u in enumerate(buyers):
            i = ids[u]
            assert bank.stock[i] in (1, 2)
            if bank.stock[i] == 1:
                requested |= 1 << j
                app.funds(u, 1)
            # First job goes to the named worker. Two additional jobs restore the hand.
            k = int(bank.hand[i])
            destinations = graph[str(u)][0]
            assert destinations[k] in CREW
            app.command([i])
            app.park(destinations[k])
            app.command([-i - 1, 2, i, i])
            for h in (1, 2):
                v = destinations[(k + h) % 3]
                if v is not None:
                    app.park(v)
        tickets.append(requested)
        for c in order[4:]:
            clear(c)

    clear("W")
    commissioned = app.price_state(scope)
    probe()
    for word in commands:
        for c in word:
            clear(c)
        probe()
    assert commissioned == app.price_state(scope)
    assert int(bank.stock[bank.a.sink]) - origin == 1 + 24 * len(tickets) + 28 * len(
        commands
    )
    front = {}
    for side, v in enumerate((N, W)):
        series = bank.front[side, : bank.credit[ids[v]]].tolist()
        front[str(v)] = [b - a for a, b in pairwise([0] + series)]
    return dict(
        graph=graph,
        before=before,
        words=app.pages(old),
        front=front,
        requested=bytes(tickets).hex(),
    )


def acquire(label):
    base, flight, setup = A["initial"](label)
    lab = A["T"]["LAB"]["read"]("books.json.gz")[label]
    assert (flight, setup) == (lab["flight"], lab["preparation"])
    raw = decompress((HERE.parents[1] / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == A["T"]["B"]["TRIALS"][1][2]
    data = json.loads(raw)
    commands = [
        "".join(u + "N" * 6 for u in (d, e, e)) + reset
        for (d, e), reset in zip(data["pairs"], data[label]["resets"], strict=True)
    ]
    out = {}
    for order in ORDERS:
        result = run(base, lab, commands, order)
        print(label, order, len(result["requested"]) // 2, flush=True)
        out[order] = result
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing file.")
    data = {label: acquire(label) for label in ("5/1", "6/-1")}
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "jobs.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(archive.read_bytes()) == raw
    print(sha256(raw).hexdigest())

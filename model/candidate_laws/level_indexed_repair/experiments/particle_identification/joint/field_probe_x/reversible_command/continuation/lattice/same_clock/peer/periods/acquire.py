"""Three serial drives. Cash out only after the last science transfer."""

import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
N, W, P, Z = CREW = A["T"]["LAB"]["CREW"]
DEVICE = A["RIG"]["LAB"]


def trial(base, graph, order, repeats):
    buyers = sorted(set(map(int, graph)) - set(CREW))
    scope = set(CREW) | set(buyers)
    for u in buyers:
        scope.update(v for v in graph[str(u)][0] if v is not None)
    b = DEVICE["clone"](base.b, base.ids, space=1024, roster=sorted(scope))
    b.front = np.pad(b.front, ((0, 0), (0, 1024)))
    app = DEVICE["Lab"](b, base.ids)
    ids = app.ids
    assert not b.mask.any()
    chart = {
        str(u): [
            [app.names[int(x)] if x >= 0 and x != b.a.sink else None for x in a[ids[u]]]
            for a in (b.near, b.priority)
        ]
        for u in scope
    }
    assert all(chart[k] == v for k, v in graph.items())
    old = b.credit + b.debit
    start = app.price_state(scope)
    sink = int(b.stock[b.a.sink])

    def grant(letter):
        u = CREW["NWPZ".index(letter)]
        app.funds(u, 1)
        while u in CREW:
            assert b.stock[ids[u]] == 2
            app.command([ids[u]])
            u = app.ticket(u)[1]
        assert u in buyers
        return u

    app.park(grant("W"))
    opening = app.price_state(scope)
    for letter in order * repeats:
        grant(letter)
    # No buyer issues during the entire drive. Each later test is a real
    # job to that buyer's own neighbouring worker, followed by a full reset.
    requests = {}
    for u in buyers:
        i = ids[u]
        k = int(b.hand[i])
        dest = chart[str(u)][0]
        assert dest[k] in CREW
        req = []
        for _ in range(repeats):
            fresh = int(b.stock[i] == 1)
            req.append(str(fresh))
            app.funds(u, fresh)
            app.command([i])
            app.park(dest[k])
            app.command([-i - 1, 2, i, i])
            for j in (1, 2):
                v = dest[(k + j) % 3]
                if v is not None:
                    app.park(v)
        requests[str(u)] = "".join(req)
    assert app.price_state(scope) == opening
    assert int(b.stock[b.a.sink]) - sink == 1 + 18 * repeats
    marks = {
        str(u): b.front[j, : b.credit[ids[u]]].tolist() for j, u in enumerate((N, W))
    }
    return chart, start, dict(words=app.pages(old), requested=requests, front=marks)


def acquire(label):
    base, flight, setup = A["initial"](label)
    lab = A["T"]["LAB"]["read"]("books.json.gz")[label]
    assert (flight, setup) == (lab["flight"], lab["preparation"])
    data = {}
    for repeats in (12, 24):
        for command in ("WWP", "WPW", "ZZP"):
            graph, start, d = trial(base, lab["chart"], command, repeats)
            assert data.setdefault("graph", graph) == graph
            assert data.setdefault("start", start) == start
            data[f"{command}-{repeats}"] = d
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    out = acquire("5/1")
    assert out == acquire("6/-1")
    data = json.dumps(out, sort_keys=True, indent=2) + "\n"
    archive = HERE / "records.json"
    if sys.argv[1:]:
        with archive.open("x") as stream:
            stream.write(data)
    assert archive.read_text() == data
    print("Two mounts, six histories apiece, identical measured records.")

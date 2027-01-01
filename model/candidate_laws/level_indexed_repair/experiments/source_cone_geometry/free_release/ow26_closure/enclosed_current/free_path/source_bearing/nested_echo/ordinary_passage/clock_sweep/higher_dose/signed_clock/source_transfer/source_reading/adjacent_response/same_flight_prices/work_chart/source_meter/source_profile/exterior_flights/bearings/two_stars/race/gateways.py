"""When one indirect payment refutes a common clock for every signed event."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "third.py"))
R, F = T["R"], T["F"]
PORTS = (0, 1, 7)
LIMIT = (162, 12, 12, 469, 128, 12, 12, 330, 148, 125, 12, 12, 12)
STRICT = (21, 1, 2, 68, 20, 1, 1, 47, 24, 19, 1, 1, 1)


def clock(row, h):
    seen = Counter()
    values = [(0,) * 6]
    peer = R["journal"](row, 25 - h)[0]["owner"]
    tickets = {}
    for i, e in enumerate(R["journal"](row, h)[1:], 1):
        assert e["version"] == i and e["gateway"] in PORTS
        seen[e["kind"], e["gateway"]] += 1
        count = tuple(seen[k, j] for k in ("credit", "debit") for j in PORTS)
        assert sum(count[:3]) == R["tick"](e) and sum(count) == i
        values.append(count)
        if e["peer"] == peer:
            key = json.dumps(e["contact"])
            assert key not in tickets
            tickets[key] = e
    return values, tickets


def gap(x, y, s):
    # Y minus X for a delivery to Y, negated for a delivery to X.
    return (s,) + tuple(-s * a for a in x) + tuple(s * b for b in y)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def combine(terms):
    return tuple(sum(n * v[i] for n, v in terms) for i in range(13))


def peers(row):
    x, a = clock(row, 7)
    y, b = clock(row, 18)
    assert len(a) == 91 and a.keys() == b.keys()
    direct = {}
    for key, u in a.items():
        v = b[key]
        assert u["owner"] == v["peer"] and u["peer"] == v["owner"]
        assert {u["kind"], v["kind"]} == {"credit", "debit"}
        s = 1 if u["kind"] == "debit" else -1
        index = (s, R["tick"](u), R["tick"](v))
        assert index not in direct
        direct[index] = gap(x[u["version"]], y[v["version"]], s)
    assert min(dot(STRICT, r) for r in direct.values()) == 1
    assert min(dot(LIMIT, r) for r in direct.values()) == 0
    spread = combine(
        [
            (10, direct[-1, 19, 8]),
            (105, direct[-1, 88, 47]),
            (59, direct[1, 93, 53]),
            (92, direct[1, 103, 62]),
            (36, direct[-1, 142, 106]),
        ]
    )
    assert spread == (0, -408, -25, 12, 0, 0, 0, 0, 0, 0, -12, -12, -12)
    missed = gap(x[195], y[112], 1)
    contradiction = combine(
        [
            (1, direct[1, 33, 15]),
            (1, direct[-1, 47, 24]),
            (1, direct[-1, 74, 39]),
            (1, direct[-1, 105, 64]),
            (2, missed),
        ]
    )
    assert contradiction == (0, -1, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0)
    # If only receipt counts enter, the direct gaps use the
    # preceding credits. The following five suffice even without the relay.
    no_debits = combine(
        [
            (1, direct[1, 58, 30]),
            (2, direct[-1, 74, 39]),
            (1, direct[1, 100, 59]),
            (1, direct[1, 103, 62]),
            (1, direct[-1, 113, 73]),
        ]
    )
    assert no_debits[:4] == (0,) * 4 and no_debits[7:10] == (0,) * 3
    return dot(STRICT, missed)


def relay(row, first, opening, roster):
    page = first["books"]
    assert first["grant"] == [7, sum(opening["opening"]["7"][2:4]), 1]
    path = F["R"]["route"](7, page, roster, opening["sink"])[0]
    # Locate the five transfers on the workers' own clocks. Their order
    # is certified by the intermediate books, without counting visits.
    hops = list(zip(path, path[1:]))
    pos = Counter()
    take = {(7, 16), (16, 33), (33, 52), (52, 35), (35, 18)}
    pairs = {}
    for u, v in hops:
        s, r = pos[u], pos[v]
        assert roster[u][0][bytes.fromhex(page[str(u)])[s]] == v
        pos[u] += 1
        if v == opening["sink"]:
            continue
        code = bytes.fromhex(page[str(v)])[r]
        assert 3 <= code < 6 and roster[v][1][code - 3] == u
        pos[v] += 1
        if (u, v) in take:
            pairs[u, v] = s + 1, r + 1
    assert all(pos[int(u)] == len(bytes.fromhex(w)) for u, w in page.items())
    chain = [7, 16, 33, 52, 35, 18]
    versions = []
    for u, v in zip(chain, chain[1:]):
        s, r = pairs[u, v]
        versions.append(
            (
                s + sum(opening["opening"][str(u)][2:4]),
                r + sum(opening["opening"][str(v)][2:4]),
            )
        )
    assert versions[0][0] == 195 and versions[-1][1] == 112
    assert all(a[1] < b[0] for a, b in zip(versions, versions[1:]))
    for h in chain:
        if str(h) not in row["journals"]:
            assert h == 35
            continue
        start = sum(opening["opening"][str(h)][2:4])
        events = R["journal"](row, h)
        for j, op in enumerate(bytes.fromhex(page[str(h)]), start + 1):
            u = roster[h][op >= 3][op % 3]
            e = events[j]
            assert e["kind"] == ("credit" if op >= 3 else "debit")
            if str(u) in row["journals"]:
                assert e["peer"] == R["journal"](row, u)[0]["owner"]
    assert T["received"](row, 18, 56)["version"] == 112
    return versions


def verify(data, routes):
    raw = decompress((HERE / "third.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == T["DIGEST"]
    extra = json.loads(raw)
    prior = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    trains = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"]
    for label, panel in data.items():
        opening = prior[label]
        roster = {int(k): v for k, v in opening["roster"].items()}
        for donor, ref in product((33, 52), (7, 33)):
            base = panel[f"21-{donor}-1"]
            links = relay(base, trains[label]["train"]["shots"][0], opening, roster)
            row, _ = T["extend"](
                base, extra[label][f"{donor}/{ref}"], ref, roster, opening["sink"]
            )
            delay = peers(row)
            assert delay == -21
            assert links == [(195, 165), (168, 101), (102, 69), (70, 73), (76, 112)]
        print(label, "91 direct tickets on each arm, relay gap", delay)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    R["main"](verify)

"""Reconstruct eight local paid phases and the complete unchanged science words."""

import gzip
import json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE / "paths.py"))["FLIGHT"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def edges(pages, roster):
    sent, got = Counter(), Counter()
    for key, raw in pages.items():
        u = int(key)
        for word in bytes.fromhex(raw):
            assert word < 6
            if word < 3:
                sent[u, roster[key][0][word]] += 1
            else:
                got[roster[key][1][word - 3], u] += 1
    assert sent == got
    return sent


def join(prefix, suffix):
    return {
        u: prefix.get(u, "") + suffix.get(u, "") for u in prefix.keys() | suffix.keys()
    }


def science_walk(pages, roster):
    """With one live surplus the two signed entries determine its next position."""
    orders = {int(u): iter(bytes.fromhex(w)) for u, w in pages.items()}
    u = 7
    path = [u]
    while (door := next(orders[u], None)) is not None:
        assert door < 3
        v = roster[str(u)][0][door]
        assert next(orders[v]) == 3 + roster[str(v)][1].index(u)
        path.append(v)
        u = v
    assert all(next(events, None) is None for events in orders.values())
    return path


def check():
    jobs = load(HERE / "books.json.gz")
    campaign = load(FLIGHT / "books.json.gz")
    cases = load(FLIGHT.parent / "books.json.gz")
    (key,) = [
        k for k, v in cases["cases"].items() if v["funding"] == {"12": 1, "25": 4}
    ]
    assert jobs["key"] == key
    roster = cases["enrolled"] | campaign["roster"]
    bare = campaign["flights"][key]["7"]
    edges(bare, roster)
    full = science_walk(bare, roster)
    assert len(full) == 69
    initial = jobs["initial"]
    assert initial == {"5": [146, 243], "7": [93, 93]}
    phase = {5: [], 7: []}
    previous = {}
    for obs in jobs["cuts"]:
        h = obs["home"]
        k = str(h)
        prefix = obs["prefix"]
        start_credit, start_debit = initial[k]
        local = bytes.fromhex(prefix[k])
        assert local[-1] >= 3
        credit = start_credit + sum(x >= 3 for x in local)
        debit = start_debit + sum(x < 3 for x in local)
        assert (credit, debit) == (
            obs["credit"],
            obs["debit"],
        ) and credit - start_credit == len(phase[h]) + 1
        path = science_walk(prefix, roster)
        assert path == full[: len(path)] and path[-1] == h
        assert join(prefix, obs["free_remainder"]) == bare
        for name, buy in obs["offers"].items():
            assert (buy["fresh"], buy["parked"], buy["refused"]) == {
                "present": (0, 0, 0),
                "replacement": (1, 1, 1),
                "extra": (1, 0, 0),
            }[name]
            ticket = edges(buy["issue"], roster)
            assert ticket.total() == 1
            ((u, v),) = ticket
            assert u == h and v == full[len(path)]
            (next_door,) = bytes.fromhex(buy["issue"][k])
            assert next_door == roster[k][0].index(v)
            assert all(
                buy["remaining"][addr].startswith(w) for addr, w in buy["issue"].items()
            )
            combined = join(prefix, buy["remaining"])
            assert (combined == bare) == (name != "extra")
            edges(combined, roster)
        if h in previous:
            prev_cut, prev_debit, prev_door = previous[h]
            between = local[prev_cut:]
            assert [w for w in between if w < 3] == [prev_door]
            assert next_door == (prev_door + 1) % 3 and debit - prev_debit == 1
        phase[h].append((next_door, v, len(path) - 1))
        previous[h] = len(local), debit, next_door
    assert phase == {
        5: [(2, 0, 2), (0, 12, 14), (1, 14, 16), (2, 0, 18)],
        7: [(1, 16, 4), (2, 18, 6), (0, 0, 10), (1, 16, 20)],
    }
    # The outer two spans give (y+z)/w < k < x/(u+v).
    # One full turn at each home reduces the necessary inequality to x+w>1.
    x, w = phase[5][0], phase[7][2]
    assert x[0] != w[0] and x[1] == w[1] == 0
    assert F(1, 3) * F(1, 3) == F(1, 9) < F(4, 9) == F(2, 3) * F(2, 3)
    x, y, z, u, v, w = [
        F(3 if dest == 0 else 1, 5) for h in (5, 7) for _, dest, _ in phase[h][:3]
    ]
    assert ((y + z) / w, x / (u + v)) == (F(2, 3), F(3, 2))
    assert (y + z) / w < 1 < x / (u + v)
    print("5 at 147–150 sold doors 2,0,1,2; 7 at 94–97 sold doors 1,2,0,1.")
    print(
        "16 matched purchases preserved all 68 bare transfers; 8 extra grants changed the words."
    )
    print(
        "Equal thirds fail (1/9 versus 4/9); no common positive weights by numbered door pass."
    )
    print(
        "A shared-receiver weighting 3/5 to observer 0 passes for scales 2/3 < k < 3/2."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

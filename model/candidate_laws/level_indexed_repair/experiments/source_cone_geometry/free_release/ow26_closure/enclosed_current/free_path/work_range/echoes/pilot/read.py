"""Match the reference payments locally, then recover the undisturbed science word."""

from pathlib import Path
from runpy import run_path
from fractions import Fraction
from math import sqrt

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE.parent / "read.py"))
W = E["W"]
load = E["load"]


def separate(rec, roster, sink):
    p, k = rec["relay"], rec["driver"]
    books, parents = E["signed"](rec["books"], roster, sink)
    child = {s: t for t, s in parents.items()}
    drop = set()
    pilot = []
    relayed = []
    outs = {
        u: [(u, i) for i, (kind, peer, bit) in enumerate(w) if kind == "out"]
        for u, w in books.items()
    }
    for first, reply, peers in rec["turns"]:
        drive = outs[k][first : first + 3]
        respond = outs[p][reply : reply + len(peers)]
        assert len(respond) == len(peers) and len(drive) == 3
        drive_recv = [child[d] for d in drive]
        assert {v for v, j in drive_recv} == set(roster[k][0])
        assert [child[z][0] for z in respond] == peers
        stroke = next(z for z in drive_recv if z[0] == p)
        assert stroke[1] < respond[0][1] and all(z[1] > stroke[1] for z in respond)
        relayed.append((stroke, tuple(respond)))
        if rec["full"]:
            assert set(peers) == set(roster[p][0]) and len(peers) == 3
        drop.update(drive + drive_recv + respond + [child[r] for r in respond])
        pilot.extend(child[r][1] for r in respond if child[r][0] == 1)
    assert pilot == sorted(set(pilot))
    filtered = {}
    others = []
    for u, genes in rec["books"].items():
        science = bytes(
            b for i, b in enumerate(bytes.fromhex(genes)) if (int(u), i) not in drop
        )
        if science:
            filtered[u] = science.hex()
    # The remaining science route can stop between two payments. Follow
    # each outgoing ticket, matching it with the original input word.
    cur = 1
    route = [1]
    indices = {
        u: [i for i in range(len(w)) if (u, i) not in drop] for u, w in books.items()
    }
    while indices.get(cur):
        j = indices[cur].pop(0)
        assert books[cur][j][0] == "out"
        v = books[cur][j][1]
        route.append(v)
        if v == sink:
            break
        recv, idx = child[cur, j]
        assert recv == v and idx == indices[v].pop(0)
        if cur == 1 or v == 1:
            others.append((cur, v, j if cur == 1 else idx))
        cur = v
    assert all(not x for x in indices.values())
    times = [(u, v, sum(t < idx for t in pilot)) for u, v, idx in others]
    return route, times, pilot, filtered, relayed


def main():
    original = load(HERE.parent / "books.json.gz")
    native = original["routes"]["treated/1"]
    bare_roster = {int(u): v for u, v in original["roster"].items()}
    prefix = W["S"]["route"](1, native["books"], bare_roster, original["sink"])[0]
    assert prefix[:7] == [1, 6, 1, 2, 1, 4, 1]
    observations = {}
    for file in ("books.json.gz", "extended.json.gz"):
        archive = load(HERE / file)
        roster = {int(u): v for u, v in archive["roster"].items()}
        assert roster[1][0] == bare_roster[1][0] and set(roster[1][0]) == {2, 4, 6}
        for key, row in archive["cases"].items():
            p, k, launch = row["relay"], row["driver"], row["launch"]
            assert k == min(set(roster[p][0]) - {1, 2, 4, 6, archive["sink"]})
            path, times, pilot, clean, strokes = separate(row, roster, archive["sink"])
            obs = tuple(pilot)
            assert row["release"][0] == launch
            assert row["release"][1] == pilot[launch - 1] + 1
            if row["full"]:
                assert len(strokes) == len(obs) == launch + 4
                if row["science"]:
                    expected = [
                        (1, 6, launch),
                        (6, 1, launch + 1),
                        (1, 2, launch + 1),
                        (2, 1, launch + 2),
                        (1, 4, launch + 2),
                        (4, 1, launch + 3),
                    ]
                    assert times[:6] == expected and path == prefix[: len(path)]
                    assert all(
                        native["books"][u].startswith(w) for u, w in clean.items()
                    )
                    # All named bins are strict, with a received next mark.
                    assert times[5][2] < len(obs)
                else:
                    assert path == [1] and clean == {} and times == []
                observations[key] = (len(obs), row["books"][str(k)])
            elif key.endswith("extended"):
                assert path == ([1, 6, 1, 2, 1, 4, k] if row["science"] else [1])
                assert len(pilot) == (7 if row["science"] else 6)
                assert times[:4] == (
                    [(1, 6, 2), (6, 1, 2), (1, 2, 2), (2, 1, 2)]
                    if row["science"]
                    else []
                )
            else:
                assert len(pilot) == 2 and path == (
                    [1, 6, 1, 2] if row["science"] else [1]
                )
            print(
                key, "marked receipts", len(pilot), "science", path, "dates", times[:6]
            )
    for p, k in ((4, 13), (6, 17)):
        for launch in (2, 3):
            assert (
                observations[f"{p}/{launch}/1/full"]
                == observations[f"{p}/{launch}/0/full"]
            )
    prices = E["prices"](load(HERE.parents[1] / "bids.json.gz")["202/1477"])
    for size in (24, 96):
        squares = [prices["treated", size, 1, u] for u in (6, 2, 4)]
        assert squares[2] < squares[0]
        sigma = sum(sqrt(float(q)) for q in squares)
        print(
            "Work bid",
            size,
            "three squared ranges",
            squares,
            "upper time price",
            2 / sigma,
        )
    assert prices["treated", 96, 1, 4] / prices["treated", 96, 1, 6] == Fraction(96, 97)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

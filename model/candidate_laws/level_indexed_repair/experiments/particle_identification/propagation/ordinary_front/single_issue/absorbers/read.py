"""Reconstruct the transfers and read each target's job on its own witness's clock."""

from collections import defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FRONT = run_path(str(HERE.parent / "read.py"))
PEERS = run_path(str(HERE.parents[3] / "photon/path_parity/read.py"))["peers"]
ROUTES = (
    [155, 148, 243, 246, 245, 202, 219, 222, 221, 196, 387, 390],
    [155, 138, 143, 136, 1553, 1648, 1655, 1652, 1659, 1642, 1647, 1640],
)
TARGET = (390, 1640)
WATCH = (385, 1577)
PILOT = (192, 1582)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def run():
    archive = load(HERE / "books.json.gz")
    old = load(HERE.parent.parent / "books.json.gz")
    roster = {int(k): r for k, r in archive["roster"].items()}
    live = set(roster)
    assert live == set((158, *WATCH, *PILOT)).union(*ROUTES)
    for u, (doors, slots) in roster.items():
        assert [doors, slots] == old["charts"][str(u)] and tuple(doors) == tuple(
            PEERS(u)
        )
    assert set(ROUTES[0]) & set(ROUTES[1]) == {155}
    assert FRONT["physical_ball"](PEERS, 390, 22)[1640] == 22
    dist = FRONT["physical_ball"](PEERS, 158, 12)
    for route in ROUTES:
        assert [dist[u] for u in route] == list(range(1, 13))
    assert len(archive["rows"]) == 12
    for toward, extra in ((148, 0), (138, 0), (138, 1)):
        for grant in (0, 1):
            for bit in (0, 1):
                key = f"{toward}/{extra}/{grant}/{bit}"
                shot = archive["rows"][key]
                stock = {u: int(u not in (*TARGET, *WATCH)) for u in live}
                stock[158] += grant
                stock[155] += extra
                marks = {u: int(u == 158) * bit for u in live}
                assert not (live - {158}) & set(old["sources"])
                hand = {
                    u: roster[u][0].index(v)
                    for path in (
                        (158, 155, toward),
                        *(r[1:] for r in ROUTES),
                        *zip(TARGET, WATCH),
                        *zip(PILOT, WATCH),
                    )
                    for u, v in zip(path, path[1:])
                }
                log = defaultdict(list)
                for t in range(1, 15):
                    arrivals = defaultdict(list)
                    for u in sorted(live):
                        if u % 2 != (t - 1) % 2 or stock[u] < 2:
                            continue
                        words = bytearray()
                        for _ in range(min(3, stock[u] - 1)):
                            k = hand[u]
                            v = roster[u][0][k]
                            words.append(8 * marks[u] + k)
                            stock[u] -= 1
                            hand[u] = (k + 1) % 3
                            arrivals[v].append((roster[v][1].index(u), marks[u]))
                        log[str(u)].append([t, words.hex()])
                    for v, updates in arrivals.items():
                        words = bytearray()
                        for k, m in sorted(updates):
                            words.append(8 * m + 3 + k)
                            stock[v] += 1
                            marks[v] |= m
                        log[str(v)].append([t, words.hex()])
                assert dict(log) == shot["science"] and max(stock.values()) <= 1
                occupied = tuple(stock[u] for u in TARGET)
                expected = (
                    int(grant and (toward == 148 or extra)),
                    int((grant or extra) and toward == 138),
                )
                assert occupied == expected and sum(occupied) == grant + extra
                assert [marks[u] for u in TARGET] == [
                    int(bool(n and bit and grant)) for n in occupied
                ]
                price = []
                for bid in (0, 1, 2):
                    job = shot["jobs"][str(bid)]
                    words = defaultdict(bytearray)
                    results = []
                    for i, (u, v) in enumerate(zip(TARGET, WATCH)):
                        if bid + stock[u] <= 1:
                            assert job["tickets"][i] is None
                            results.append(False)
                            continue
                        x = 8 * marks[u] + hand[u]
                        y = 8 * marks[u] + 3 + roster[v][1].index(u)
                        assert job["tickets"][i] == [str(u), str(v), x, y, 1, 1]
                        words[u].append(x)
                        words[v].append(y)
                        results.append(True)
                    for i, (p, v) in enumerate(zip(PILOT, WATCH)):
                        x = hand[p]
                        y = 3 + roster[v][1].index(p)
                        assert job["close"][i] == [
                            str(p),
                            str(v),
                            x,
                            y,
                            1,
                            int(results[i]) + 1,
                        ]
                        words[p].append(x)
                        words[v].append(y)
                    assert job["books"] == {str(u): w.hex() for u, w in words.items()}
                    heard = [
                        [roster[w][1][(x & 7) - 3] for x in words[w]] for w in WATCH
                    ]
                    assert heard == [
                        ([u] if ok else []) + [p]
                        for u, p, ok in zip(TARGET, PILOT, results)
                    ]
                    price.append(results)
                assert [next(b for b in range(3) if price[b][i]) for i in range(2)] == [
                    2 - n for n in occupied
                ]
                if bit:
                    print(
                        key,
                        "deposits",
                        occupied,
                        "source bits",
                        tuple(marks[u] for u in TARGET),
                    )
    print(
        "One surplus buys at most one first absorption; one source plus one relay surplus buys both on one release. Two independent pilots close every price test."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()

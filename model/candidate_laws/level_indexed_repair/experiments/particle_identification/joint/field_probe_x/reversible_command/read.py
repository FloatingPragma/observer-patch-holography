"""Check the optical cut, funded inverse operations, forecast and each buyer's tickets."""

from collections import Counter
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
OLD = (
    HERE.parents[2]
    / "energy/rest_pair/optical_x/mobile_meter/fork_balance/forks.json.gz"
)
N, W, P, Z = 33358336, 32670721, 33363969, 33358343
SITE = {"W": W, "N": N, "P": P, "Z": Z}
BUY = {W: 32670726, P: 33360896, Z: 33358338}
WORDS = {
    "idle": (),
    "plus": (1,),
    "minus": (2,),
    "plus_minus": (1, 2),
    "minus_plus": (2, 1),
}


def get(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def audit(stop, at, current, isolated=False):
    graph = {int(u): v for u, v in stop["chart"].items()}
    crew = set(SITE.values())
    exterior = set(graph) - crew
    assert len(exterior) == 6 and graph[N][0] == [P, Z, W]
    assert {v for u in crew for v in graph[u][0]} == set(graph)
    prep = stop["preparation"]
    local = {int(u): list(b) for u, b in prep["stock_before"].items()}
    assert local[at][0] == 2
    local[at][0] -= 1

    def ticket(t, counters):
        u, v, a, b, d, c = t
        assert a < 3 and 3 <= b < 6 and d > 0 and c > 0 and graph[u][0][a] == v
        if v in graph:
            assert graph[v][1][b - 3] == u
        for k, value in (((u, "debit"), d), ((v, "credit"), c)):
            assert k not in counters or value == counters[k] + 1
            counters[k] = value

    # The only legal source work is separately enumerated. Every setup or
    # command payout is escrowed at its destination before other work.
    counters = {}
    for action, payload in prep["prep"]:
        if action in ("fund", "withdraw"):
            local[payload][0] += 1 if action == "fund" else -1
        else:
            assert action == "turn"
            u, v, a, _, _, _ = payload
            ticket(payload, counters)
            assert local[u] == [1, a]
            local[u][1] = (a + 1) % 3
    start = {u: [s, h] for u, (s, h) in local.items()}
    assert start == {int(u): v for u, v in prep["start"].items()}
    assert all(s == 1 for s, _ in start.values())
    for u in graph:
        wanted = (
            W
            if u == N
            else N
            if u in crew
            else next(v for v in graph[u][0] if v in crew)
        )
        assert graph[u][0][start[u][1]] == wanted
    claimed = {}
    for key, row in stop["rows"].items():
        mode, word = key.split("/")
        b = {u: v.copy() for u, v in start.items()}
        if mode != "parked":
            b[at][0] += 1
        assert b == {int(u): v for u, v in row["before"].items()}
        ticks = counters.copy()
        oriented = 0
        for m, tickets in zip(
            (3,) if isolated else WORDS[word], row["command"], strict=True
        ):
            payers = (
                [P] * 3
                if isolated
                else ([P] * 3 if current and m == 1 else []) + [N] * m
            )
            for u, t in zip(payers, tickets, strict=True):
                ticket(t, ticks)
                v = t[1]
                assert t[0] == u and t[2] == b[u][1] and b[u][0] >= 1
                b[u][1] = (b[u][1] + 1) % 3
                oriented += int((u, v) == (P, N)) - int((u, v) == (N, P))
        if isolated:
            assert word == "turn_p" and oriented == 1
        if current:
            assert (
                oriented
                == {
                    "idle": 0,
                    "plus": 1,
                    "minus": -1,
                    "plus_minus": 0,
                    "minus_plus": 0,
                }[word]
            )
        assert b == {int(u): v for u, v in row["after"].items()}
        for t in row["science"]:
            u, v, a, _, _, _ = t
            ticket(t, ticks)
            assert [w for w in crew if b[w][0] > 1] == [u]
            assert a == b[u][1]
            b[u][0] -= 1
            b[u][1] = (a + 1) % 3
            b[v][0] += 1
        assert all(b[u][0] == 1 for u in crew) and b == {
            int(u): v for u, v in row["stopped"].items()
        }
        free = []
        assert set(map(int, row["offers"])) == exterior
        for address, (status, denied, t, pages) in row["offers"].items():
            u = int(address)
            cost = int(b[u][0] < 2)
            assert (status, denied) == ((8, {}) if cost else (0, None))
            ticket(t, ticks.copy())
            assert t[0] == u and t[2] == b[u][1] and t[1] in crew
            assert pages == {str(u): f"{t[2]:02x}", str(t[1]): f"{t[3]:02x}"}
            if not cost:
                free.append(u)
        arm = {
            "turn_p": W,
            "idle": W,
            "plus": P,
            "minus": Z,
            "plus_minus": W,
            "minus_plus": W,
        }[word]
        predicted = BUY[arm if at == N else at]
        assert free == ([] if mode == "parked" else [predicted])
        claimed[key] = Counter(free)
    for word in ("turn_p",) if isolated else WORDS:
        assert stop["rows"]["catch/" + word] == stop["rows"]["fresh/" + word]
    if isolated:
        return
    for mode in ("parked", "catch", "fresh"):
        idle = stop["rows"][mode + "/idle"]
        for word in ("plus_minus", "minus_plus"):
            restored = stop["rows"][mode + "/" + word]
            assert idle["after"] == restored["after"]
            assert [t[:4] for t in idle["science"]] == [
                t[:4] for t in restored["science"]
            ]
            assert all(
                restored["offers"][v][:2] == idle["offers"][v][:2]
                and restored["offers"][v][2][:4] == idle["offers"][v][2][:4]
                and restored["offers"][v][3] == idle["offers"][v][3]
                for v in restored["offers"]
            )
    return {
        u: claimed["catch/plus"][u]
        - claimed["parked/plus"][u]
        - claimed["catch/minus"][u]
        + claimed["parked/minus"][u]
        for u in exterior
    }


def main():
    old = get(OLD)
    base = get(HERE / "books.json.gz")
    physical = get(HERE / "current.json.gz")
    isolated = get(HERE / "equal_cost.json.gz")
    assert set(base) == set(physical) == {"5/1", "6/-1"}
    for k, g in physical.items():
        measured = {}
        assert (
            isolated[k]["flight"] == g["flight"]
            and isolated[k]["alternate"] == g["alternate"]
        )
        for name, at in SITE.items():
            kind = "Z" if name == "Z" else "P"
            key = "alternate" if name == "Z" else "flight"
            flight = old[k + "/" + kind]["flight"]
            assert g[key] == base[k][key] == flight
            num = {"W": 6, "N": 7, "P": 8, "Z": 8}[name]
            assert flight["tickets"][num - 1][1] == at
            arm, original = g["stops"][name], base[k]["stops"][name]
            assert (
                arm["preparation"] == original["preparation"]
                and arm["chart"] == original["chart"]
            )
            measured[name] = audit(arm, at, True)
            assert audit(original, at, False) == measured[name]
            separate = isolated[k]["stops"][name]
            assert (
                separate["preparation"] == arm["preparation"]
                and separate["chart"] == arm["chart"]
            )
            audit(separate, at, False, True)
            for mode in ("parked", "catch", "fresh"):
                a = separate["rows"][mode + "/turn_p"]
                b = original["rows"][mode + "/plus_minus"]
                for r, orientation in ((a, 1), (b, -1)):
                    tickets = [t for part in r["command"] for t in part]
                    assert (
                        len(tickets) == 3
                        and sum(
                            int(t[:2] == [P, N]) - int(t[:2] == [N, P]) for t in tickets
                        )
                        == orientation
                    )
                assert all(a[q] == b[q] for q in ("before", "after", "stopped"))
                assert [t[:4] for t in a["science"]] == [t[:4] for t in b["science"]]
                assert all(
                    a["offers"][v][:2] == b["offers"][v][:2]
                    and a["offers"][v][2][:4] == b["offers"][v][2][:4]
                    and a["offers"][v][3] == b["offers"][v][3]
                    for v in a["offers"]
                )
        for u, d in measured["N"].items():
            assert d == int(u == BUY[P]) - int(u == BUY[Z])
            w, n, p, z = [measured[k][u] for k in ("W", "N", "P", "Z")]
            assert (w, p, z) == (0, 0, 0)
            assert (w + p - 2 * n, n - z) == (-2 * d, d)
        print(
            k,
            "opposite N–P current, both inverses, all six buyers and held scope passed.",
        )
    print(
        "Plus minus inverse at the P-branch buyer: W,N,P,Z = 0,1,0,0. The Z-branch buyer gives the opposite."
    )


if __name__ == "__main__":
    assert __debug__
    main()

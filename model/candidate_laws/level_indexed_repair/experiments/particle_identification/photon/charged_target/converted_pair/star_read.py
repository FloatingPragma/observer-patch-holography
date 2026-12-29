"""Decode a six-valued star inventory directly from P's framed incoming payments."""

from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
load, peers, inbound = (BASE[k] for k in ("load", "peers", "inbound"))
U, S, M, Z = 32676887, 32676884, 32676880, 32676882
P, K, N, B = 32674317, 32674318, 32676893, 32676891
STAR = (U, S, M, Z)
H = dict(zip(STAR, (3, 1, 1, 1), strict=True))
LEAVES = (S, M, Z)


def local_value(u, stock, door):
    return H[u] * stock + sum(H[u] - H.get(v, 0) for v in peers(u)[:door])


@cache
def structure():
    """Identify the phase for each recurrent window; allow every initial hand."""
    sides = {u: peers(u) for u in STAR}
    assert set(sides[U]) == set(LEAVES)
    assert all(set(sides[v]) & set(STAR) == {U} for v in LEAVES)
    assert set(peers(P)) & set(STAR) == {Z} and set(peers(K)).isdisjoint(STAR)
    for u in STAR:
        assert (3 * H[u] - sum(H.get(v, 0) for v in sides[u])) % 6 == 0
        # Each legal payment keeps the inventory even at the door wrap.
        for j, v in enumerate(sides[u]):
            assert (
                local_value(u, 1, (j + 1) % 3) - local_value(u, 2, j) + H.get(v, 0)
            ) % 6 == 0

    def shot(h):
        doors = list(h)
        u = Z
        while u in H:
            i = STAR.index(u)
            v = sides[u][doors[i]]
            doors[i] = (doors[i] + 1) % 3
            u = v
        return tuple(doors), int(u == P)

    charge = BASE["BASE"]["BASE"]["CHARGE"]
    q, offsets = charge["calibrate"](load(HERE.parents[2] / "charge/books.json.gz"))
    for u in STAR:
        assert H[u] % 3 == q.get(u, 0)
        for k in range(3):
            assert (local_value(u, 0, k) - offsets[u][k]) % 3 == 0
    all_h = list(product(range(3), repeat=4))
    assert len(all_h) == 81 and sum(H.values()) == 6
    steps = {h: shot(h) for h in all_h}
    f = {
        h: sum(local_value(u, 1, j) for u, j in zip(STAR, h, strict=True)) % 6
        for h in all_h
    }
    patterns = {}
    for start in all_h:
        hand = start
        bits = []
        for _ in range(54):
            new, hit = steps[hand]
            assert (f[new] - f[hand]) % 6 == 1
            bits.append(hit)
            hand = new
        window = tuple(bits[18:36])
        assert window == tuple(bits[36:]) and len(window) == 18
        assert patterns.setdefault(window, f[start]) == f[start]
    assert len(patterns) == 36 and set(patterns.values()) == set(range(6))
    return patterns


def decode(raw):
    """Read absolute F mod 6 on the cut; the four priming grants contribute six."""
    assert (3 + inbound(P).index(Z), 3 + inbound(P).index(K)) == (5, 3)
    shots = []
    count = 0
    for word in bytes.fromhex(raw):
        if word == 3:
            shots.append(count)
            count = 0
        else:
            assert word == 5 and not count
            count = 1
    assert count == 0 and len(shots) == 54 and shots[18:36] == shots[36:54]
    return structure()[tuple(shots[18:36])]


def from_payer(u, v):
    p = inbound(v)
    return 3 + (p[::-1] if v == M else p).index(u)


def pump_contacts(books):
    sent = Counter()
    got = Counter()
    for name, raw in books.items():
        u = int(name)
        for w in bytes.fromhex(raw):
            if w < 3:
                sent[u, peers(u)[w]] += 1
            else:
                assert 3 <= w < 6
                pr = inbound(u)
                v = (pr[::-1] if u == M else pr)[w - 3]
                got[v, u] += 1
    assert sent == got
    return sent


def optical_read(rows):
    previous = load(HERE / "phase.json.gz")
    assert len(rows) == 6
    result = {}
    for turn in (1, -1):
        for case in ("flight", "last", "blank"):
            key = f"{turn}/{case}"
            row = rows[key]
            raw = row["books"]
            assert raw == (previous["flights"][key] or "")
            path = BASE["BASE"]["decode_prefix"](raw, B if case == "last" else 1940)
            if case != "blank":
                assert path[-5:] == [B, S, B, 32676894, N]
            edges = Counter(zip(path, path[1:]))
            ent = Counter(
                {k: n for k, n in edges.items() if k[0] not in H and k[1] in H}
            )
            assert ent == (Counter({(B, S): 1}) if case != "blank" else Counter())
            phases = {k: decode(row[k]) for k in ("base", "paid", "one", "two")}
            assert (phases["paid"] - phases["base"]) % 6 == sum(
                H[v] * n for (_, v), n in ent.items()
            ) % 6
            for n, k in enumerate(("one", "two"), 1):
                words = row["pump"][k]
                assert words == previous["trials"][f"{key}/0/5"][f"{Z}/{n}"]["books"]
                es = pump_contacts(words)
                inc = {
                    edge: a
                    for edge, a in es.items()
                    if edge[0] not in H and edge[1] in H
                }
                assert inc == {(N, Z): n}
                assert (phases[k] - phases["paid"]) % 6 == sum(
                    H[v] * x for (_, v), x in inc.items()
                ) % 6
            result[key] = phases
    return result


def local_panel(panel):
    assert set(map(int, panel)) == set(STAR) | {P}
    result = {}
    for raw_u, (free, rescue, last) in panel.items():
        u = int(raw_u)
        assert rescue in (1, 2) and (not free or rescue == 1)
        tasks = free + [last]
        first = tasks[0][0]
        for j, (k, got) in enumerate(tasks):
            v = peers(u)[k]
            assert k == (first + j) % 3 and got == from_payer(u, v)
        result[u] = (len(free) + 2 - rescue, first)
    return result


def relay_read(rows):
    assert len(rows) == 9
    result = {}
    for rot in range(3):
        order = LEAVES[rot:] + LEAVES[:rot]
        a, b, _ = order
        for change in (-1, 0, 1):
            row = rows[f"{rot}/{change}"]
            f = {k: decode(row[k]) for k in ("opening", "capture", "returned")}
            states = {k: local_panel(row["prices"][k]) for k in f}
            for k, state in states.items():
                assert f[k] == sum(local_value(u, *state[u]) for u in STAR) % 6
            observed = states["opening"].copy()
            assert {u: x[0] for u, x in observed.items()} == {
                U: 2,
                a: 1 + int(change == 1),
                b: 1 + int(change != -1),
                order[2]: 1,
                P: 1 - change,
            }
            assert all(peers(u)[observed[u][1]] == U for u in LEAVES)
            assert peers(U)[observed[U][1]] == a

            def pay(receipt, u, v):
                n, h = observed[u]
                m, j = observed[v]
                assert n >= 2 and peers(u)[h] == v
                assert receipt == [u, v, h, from_payer(u, v)]
                observed[u] = (n - 1, (h + 1) % 3)
                observed[v] = (m + 1, j)

            receipts = iter(row["relay"])
            for donor in (a, b):
                if observed[donor][0] == 1:
                    pay(next(receipts), U, donor)
                pay(next(receipts), donor, U)
            assert next(receipts, None) is None and observed == states["capture"]
            assert observed[U][0] == 3 + change
            for receipt in row["payout"]:
                pay(receipt, U, peers(U)[observed[U][1]])
            assert observed[U][0] == 1 and observed == states["returned"]
            assert len(set(f.values())) == 1
            result[rot, change] = f
        refcut = local_panel(rows[f"{rot}/0"]["prices"]["capture"])
        for change in (-1, 1):
            cut = local_panel(rows[f"{rot}/{change}"]["prices"]["capture"])
            ds = {
                u: (local_value(u, *cut[u]) - local_value(u, *refcut[u])) % 6
                for u in STAR
            }
            assert {u: v for u, v in ds.items() if v} == {U: change % 6}
        for k in ("opening", "capture", "returned"):
            ref = result[rot, 0][k]
            for delta in (-1, 1):
                assert (result[rot, delta][k] - ref) % 6 == delta % 6
    return result


def verify(data):
    assert set(data) == {"relay", "optical"}
    return relay_read(data["relay"]), optical_read(data["optical"])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    r, o = verify(load(HERE / "star.json.gz"))
    print("P reads six phases from 36 post-warm patterns of 81 openings.")
    print(
        "All nine carried signs and all six optical preparations match their registered cuts."
    )

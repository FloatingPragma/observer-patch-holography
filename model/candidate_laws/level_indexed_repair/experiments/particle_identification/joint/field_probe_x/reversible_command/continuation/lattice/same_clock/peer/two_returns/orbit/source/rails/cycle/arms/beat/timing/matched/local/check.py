"""Predict the three station response and audit the full native books and meters."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "check.py"))
BEAT = BASE["BEAT"]
load = BASE["T"]["load"]
stopped = BASE["stopped"]
P, H, C1, M, C3 = 0, 1, 6, 7, 10
PEERS = BASE["PEERS"]
HASH = "bf01c53c756c2d2ba5433000ff38528107b93d6c7e61555fbcdbdc337edccf47"
MENU = "aAbBcC"


def dose(x):
    return "abc".index(x.lower())


def block(x):
    """One exact return. Only the previous H intake and the three doors matter."""
    cash = [1, 0, 0]
    turn = [2, 1, 0]
    income = [0, 0, 0]
    out = [0, 0, 0]
    bits = []
    early, g = x.islower(), dose(x)

    def pay(u):
        hit = 0
        for _ in range(min(cash[u], 3)):
            d = turn[u]
            turn[u] = (d + 1) % 3
            cash[u] -= 1
            out[u] += 1
            if d == 0 and u == 0:
                hit += 1
            elif d == 0 or (d == 2 and u < 2):
                v = u + (1 if d == 2 else -1)
                income[v] += 1
                cash[v] += 1
        return hit

    for i in range(18 - g):
        bits.append(str(pay(0)))
        pay(2)
        if i == 0:
            assert income[1] == 1
            cash[1] += early
        if i == 1:
            assert cash == [0, 1, 0] and out[0] == 2
            assert turn[1] == (0 if early else 2)
            cash[0] += g
        pay(1)
        cash[0] += 1
        income[0] += 1
        if i == 0 and not early:
            assert out[1] == 1
            cash[1] += 1
    assert (cash, turn) == ([1, 0, 0], [2, 1, 0])
    assert income == [21 - g, 8, 3] and out == [21, 9, 3]
    q = int(g + early >= 2)
    assert bits[2:4] == [str(q), str(1 - q)] and bits.count("1") == 7
    return "".join(bits)


def dictionary():
    words = {x: block(x) for x in MENU}
    assert words["a"] == words["A"] and words["c"] == words["C"]
    kinds = set(words.values())
    assert len(kinds) == 4
    assert len({w[:5] for w in kinds}) < len({w[:6] for w in kinds}) == 4
    for k in (13, 14):
        starts = {w[:k] for w in kinds}
        inside = {
            (w + v)[i : i + k]
            for w, v in product(kinds, repeat=2)
            for i in range(1, len(w))
        }
        assert bool(starts & inside) == (k == 13)
    return words


def replay(lab, row, pages):
    """Predict the local funding entries from H's counted purchases and check the tapes."""
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in doors] for doors in lab["near"]]
    take = [[ids.index(v) for v in q if v >= 0] for q in lab["priority"]]
    stock, hand = lab["stock"] + [0], lab["hand"][:]
    words = [bytearray() for _ in send]
    code = row["code"]
    clocks = (P,) + (PEERS if all(dose(x) == 0 for x in code) else (H, M))
    known = [[0] * len(clocks) for _ in send]
    histories = {v: [] for v in clocks}
    lanes = [[u for u in range(11) if ids[u] % 2 == side] for side in (0, 1)]
    grants, cuts, bills = [], dict(row["cuts"]), row["bills"]
    assert set(cuts) == {0, 1, len(code) - 1} and len(bills) == len(code)
    j = i = step = 0
    s = 5
    goal = 2048 + len(code) + sum(map(dose, code))

    def grant(u, n):
        if n:
            grants.append([u, len(words[u]), [n]])
            stock[u] += n

    while stock[-1] < goal:
        paid = set()
        for u in lanes[step % 2]:
            for _ in range(min(3, stock[u] - 1)):
                v = send[u][hand[u]]
                words[u].append(hand[u])
                hand[u] = (hand[u] + 1) % 3
                paid.add((u, v))
                stock[u] -= 1
                stock[v] += 1
        for v in range(11):
            for slot, u in enumerate(take[v]):
                if (u, v) in paid:
                    words[v].append(3 + slot)
                    known[v] = list(map(max, known[v], known[u]))
                    if v in clocks:
                        known[v] = known[v][:]
                        known[v][clocks.index(v)] = len(histories[v]) + 1
                        histories[v].append(known[v])
        step += 1
        assert step < 5000
        j += (H, P) in paid
        if i == len(code):
            continue
        x = code[i]
        if (H, P) in paid and j == s:
            assert [stock[u] - 1 for u in (C1, M, C3)] == [1, 0, 0]
            for u, parent, target in ((C1, H, 2), (M, C1, 1), (C3, M, 0)):
                assert (hand[u] - send[u].index(parent)) % 3 == target
        if (H, P) in paid and j == s + 1 and x.isupper():
            assert sum(v < 3 for v in words[M]) == 2 + 9 * i
            grant(M, 1)
        if (P, H) not in paid:
            continue
        if j == s and x.islower():
            assert len(histories[M]) == 2 + 8 * i
            grant(M, 1)
        if j == s + 1:
            assert sum(v < 3 for v in words[C1]) == 7 + 21 * i
            assert [stock[u] - 1 for u in (C1, M, C3)] == [0, 1, 0]
            if i == 0:
                prefix = bytes(words[C1])
            if i in cuts:
                assert [pages[k] for k in cuts[i]] == [
                    stopped(u, stock, hand, send, take) for u in range(11)
                ]
            grant(C1, dose(x))
        if j in (s + 2, s + 3):
            assert pages[bills[i][j - s - 2]] == stopped(H, stock, hand, send, take)
            if j == s + 3:
                s += 18 - dose(x)
                i += 1
    assert stock[:11] == [1] * 11 and i == len(code)
    assert sorted(grants) == row["grants"] and [w.hex() for w in words] == row["words"]
    for k, v in enumerate(clocks[1:], 1):
        assert row[str(v)] == [
            [a[k] for a in histories[P]],
            [a[0] for a in histories[v]],
        ]
    return prefix


def read(lab, row, pages, words):
    def buyer(peer, u=P):
        return BEAT["buyer"](
            lab, dict(words=row["words"], front=row[str(peer)]), u, 670
        )

    r, (a, b) = buyer(H)
    _, (c, d) = buyer(H, H)
    m, _ = buyer(M)
    # Calibrate P's other two branches only on the unperturbed opening.
    _, (aa, bb) = BEAT["buyer"](lab, lab, P, 8)
    assert a == b == d == (aa * 84)[:670] and aa == bb
    # u[j] is P's date at issue j. v[j] is P's date at direct receipt j.
    rank = [lab["ids"].index(t) for t in lab["priority"][P]]
    before = sum(rank.index(x) < rank.index(H) for x in (2, 4))
    u, v = [None], [None]
    t = 0
    for z in bytes.fromhex(row["words"][P]):
        if z < 3:
            if lab["near"][P][z] == lab["ids"][H]:
                u.append(t)
        else:
            t += 1
            if rank[z - 3] == H:
                v.append(t)
    h = 0
    for j in range(1, 671):
        bit = aa[(j - 1) % 8]
        assert u[j] == h and v[j] == h + 1 + before * bit
        h += 1 + 2 * bit
    # P recovers the C branch from its local B and H's marks alone.
    strip = "".join(str(r[j + 1] - r[j] - 1 - b[j - 1]) for j in range(1, 671))
    assert strip == "".join(map(str, c))
    s = 5
    starts = set()
    cuts = dict(row["cuts"])
    for i, x in enumerate(row["code"]):
        starts.add(s)
        early, g = x.islower(), dose(x)
        if i in cuts:
            # No source label is needed when the one-job ticket is available.
            ticket = pages[cuts[i][M]]
            assert len(bytes.fromhex(ticket["7"])) == 1
            k = int("6" in ticket)
            assert k == early and ("10" in ticket) == (not k)
        else:
            k = int(early)
        q = int(k + g >= 2)
        assert strip[s - 1 : s - 1 + 18 - g] == words[x]
        assert strip[s + 1 : s + 3] == str(q) + str(1 - q)
        for n, branch in ((3, 1 + q), (4, 2)):
            mark = r[s] + n + sum(bb[(s - 1 + h) % 8] for h in range(n)) + branch
            assert mark == r[s + n]
            jobs = len(bytes.fromhex(pages[row["bills"][i][n - 3]]["1"]))
            assert jobs == 1024 + mark - 3 * (s + n - 1)
        # First newer M date to reach P after the common mark. Also check
        # P's own date as seen on that particular M receipt, on a separate run.
        new = s + (3 if q else 4) + (x == "C") * 2
        stamp = 8 * i + (4 if x in "BC" else 3)
        sent = s + (2 if x in "BC" else 0)
        assert set(m[s + 2 : new]) == {8 * i + 1} and m[new] == stamp
        reverse = row["7"][1]
        assert reverse[stamp - 1] == u[sent]
        span = new - sent + 1 + 2 * sum(aa[(j - 1) % 8] for j in range(sent, new))
        span += before * aa[(new - 1) % 8]
        assert v[new] - reverse[stamp - 1] == span
        assert reverse[8 * i + 3] == u[s + 2 + (x == "A")]
        assert (
            reverse[8 * i + 2]
            == u[s + (2 if x in "BC" and not lab["reverse_priority"] else 0)]
        )
        s += 18 - g

    # Check every complete 14-group view, including all internal boundaries.
    prefixes = {w[:14] for w in words.values()}
    matches = {j for j in range(5, s - 13) if strip[j - 1 : j + 13] in prefixes}
    assert matches == starts
    return len(starts)


def main():
    words = dictionary()
    labs = [
        r
        for r in load(HERE.parents[2] / "free.json.gz", BEAT["HASH"])
        if r["side"] == r["extension"] == 2
    ]
    assert len(labs) == 4
    trials = 0
    for lab, case in zip(labs, load(HERE / "local.json.gz", HASH), strict=True):
        rows, pages = case["records"], case["pages"]
        assert len(rows) == 8
        assert [row["code"] for row in rows[:6]] == [x * 24 for x in MENU]
        for row in rows[-2:]:
            z = row["code"]
            assert len(z) == 37 and set(zip(z, z[1:])) == set(product(MENU, repeat=2))
        assert rows[-1]["code"] == rows[-2]["code"].swapcase()
        assert len({replay(lab, row, pages) for row in rows}) == 1
        for row in rows:
            trials += read(lab, row, pages, words)
        for g in range(3):
            a, b = rows[2 * g : 2 * g + 2]
            for (_, aa), (_, bb) in zip(a["cuts"], b["cuts"], strict=True):
                assert [i for i in range(11) if aa[i] != bb[i]] == [M]
            assert (a["1"] == b["1"]) == (g != 1)
            assert (a["words"][H] == b["words"][H]) == (g != 1)
            assert (a["7"][0] == b["7"][0]) == (g == 0)
        a, b = rows[:2]
        assert [i for i in range(11) if a["words"][i] != b["words"][i]] == [C1]
        assert all(a[str(k)][0] == b[str(k)][0] for k in PEERS)
        different = [
            i + 1
            for i, (x, y) in enumerate(zip(a["7"][1], b["7"][1], strict=True))
            if x != y
        ]
        assert different == list(range(4, 8 * 24, 8)) and not set(different) & set(
            a["7"][0]
        )
    print(words)
    print(trials, "cycles including 296 mixed, two H meters per cycle and 96 full cuts")
    assert trials == 872


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

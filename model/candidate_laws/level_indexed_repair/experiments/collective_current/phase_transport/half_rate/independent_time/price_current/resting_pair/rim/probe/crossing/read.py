"""Verify all new tickets, isolate the dormant doors and count the archived comparisons."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
Q, F, J, R, WHO, U, C, X, H, V, Y, D, P, S = (
    LAB[k] for k in "Q F J R WHO U C X H V Y D P S".split()
)
RING = J["RING"]
CHART = F["layout"]()[0]
BOOK = J["B"]
OPENINGS = BOOK["load"](R["LAB"] / "aliases.json.gz", BOOK["OPENINGS"])
LEFT, RIGHT = (U, X, C, H), (V, Y, D)


def offer(state, w):
    n, d = state[w]
    if not n:
        return None
    b = CHART[w][0][d]
    state[w] = n - 1, (d + 1) % 3
    if b in state:
        m, e = state[b]
        state[b] = m + 1, e
    return b


def signature(state, group):
    """A legal complete drain bounds every prefix on the same group."""
    local = {w: state[w] for w in group}
    heard = set()
    for _ in range(1000):
        for w in group:
            if local[w][0]:
                heard.add(w)
                assert offer(local, w) is not None
                break
        else:
            return tuple(state[w] if w in heard else (0, None) for w in group)
    raise AssertionError("drain did not finish")


def isolated(state):
    return signature(state, LEFT), signature(state, RIGHT)


def shortest(pair):
    """Breadth first over all fixed requests on seven accounts, no extra funding."""
    queue = deque([(pair, 0)])
    seen = {pair}
    first = {}
    while queue:
        states, n = queue.popleft()
        for w in RING:
            a, b = (dict(zip(RING, s, strict=True)) for s in states)
            x, y = offer(a, w), offer(b, w)
            if x != y:
                first.setdefault("recipient", n + 1)
            if bool(x) != bool(y):
                first.setdefault("success", n + 1)
            nxt = tuple(a.values()), tuple(b.values())
            if nxt not in seen:
                seen.add(nxt)
                queue.append((nxt, n + 1))
    assert first == dict(recipient=6, success=8)
    return len(seen)


def read_test(state, pre, plan, sample):
    local = state.copy()
    pages = pre.copy()
    if plan.startswith("+"):
        n, d = local[D]
        local[D] = n + 1, d
    route = []
    jobs, edits = sample
    for letter, ticket in zip(plan.removeprefix("+"), jobs, strict=True):
        a = WHO[letter]
        word = local[a][1]
        b = offer(local, a)
        route.append(b)
        if b is None:
            assert ticket is None
            continue
        slot = 3 + CHART[b][1].index(a)
        assert ticket == [
            a,
            b,
            word,
            slot,
            1 + sum(t < 3 for t in pages[a]),
            1 + sum(t >= 3 for t in pages[b]),
        ]
        assert pages[a].count(word) == pages[b].count(slot)
        pages[a] += bytes([word])
        pages[b] += bytes([slot])
    assert edits == {
        str(w): p[len(pre[w]) :].hex() for w, p in pages.items() if p != pre[w]
    }
    return tuple(route)


def next_service(state, pre, books):
    """Compute the next local issues and credits, including exterior neighbours."""
    after = {}
    for w in RING:
        n, d = state[w]
        if w in (U, X, V, D):
            part = bytes((d + j) % 3 for j in range(min(n, 3)))
        else:
            part = bytes(
                3 + j
                for j, v in enumerate(CHART[w][1])
                if (CHART[v][0].index(w) - state[v][1]) % 3 < state[v][0]
            )
        after[w] = pre[w] + part
        assert books[w].startswith(after[w]), (w, part, books[w][len(pre[w]) :][:4])
    return after


def load(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return loads(raw)


def cut(keys, start, site, extra, arm, books, lengths, case=54):
    pre, status = Q["recover"](CHART, keys, start, site, extra, arm, books, lengths)
    seven = {w: status[w] for w in RING}
    assert J["release"](RING, OPENINGS[case][0], pre) == tuple(seven.values())
    return pre, status, seven


def archive():
    records = []
    for extra, (name, digest) in Q["TESTS"].items():
        keys, start, rows = load(HERE.parent / name, digest)
        assert keys == sorted(CHART) and len(keys) == 166
        for (site, i, stops), (owner, arm, books) in zip(
            rows, Q["histories"](extra), strict=True
        ):
            assert (site, i) == (owner, arm)
            for k, (lengths, _) in zip(range(5, 11), stops, strict=True):
                pre, status, first = cut(keys, start, site, extra, i, books, lengths)
                past = list(Q["intakes"](CHART, pre[U]))
                assert P in past[-1] and sum(P in g for g in past) == k
                after = next_service(status, pre, books)
                second = dict(
                    zip(RING, J["release"](RING, OPENINGS[54][0], after), strict=True)
                )
                companion = next(
                    S in g
                    for g in Q["intakes"](CHART, books[U][len(after[U]) :])
                    if P in g
                )
                records.append(
                    (
                        (extra if site is not None else 0, site, i, k),
                        first,
                        second,
                        companion,
                    )
                )
    return records


def groups(records, j, together):
    table = defaultdict(Counter)
    for row in records:
        key = row[0]
        match = (key[0], key[2], key[3]) if together else ()
        state = row[j]
        table[match, isolated(state)][signature(state, RING)] += 1
    split = [v for v in table.values() if len(v) > 1]
    return (
        len(table),
        sum(len(v) for v in table.values()),
        len(split),
        sum(sum(v.values()) for v in split),
        sum(
            a * b
            for v in split
            for i, a in enumerate(v.values())
            for b in list(v.values())[:i]
        ),
    )


def verify():
    keys, rows = load(
        LAB["FILE"], "e79481563d020eaf93e8bb96d8397025e57fde6f212a2eab499189163e71b75f"
    )
    assert keys == sorted(CHART) and len(keys) == 166
    assert [r[:2] for r in rows] == [
        [i, v] for i in (54, 71, 84) for v in (62094, 65244)
    ]
    prior = {}
    history = defaultdict(list)
    target = None
    for case, site, start, before, lengths, pages, samples in rows:
        assert list(samples) == list(LAB["PLANS"])
        books = F["decode"](keys, pages)
        early, prev, _ = cut(keys, start, site, 6, 3, books, before, case)
        pre, status, state = cut(keys, start, site, 6, 3, books, lengths, case)
        past = list(Q["intakes"](CHART, early[U]))
        assert past[-1] == (P,) and sum(P in g for g in past) == 9
        assert pre[U] == early[U] + bytes([CHART[U][0].index(S)])
        assert next_service(prev, early, books) == {w: pre[w] for w in RING}
        h = int(site == 65244)
        assert tuple(state.values()) == (
            (0, 0),
            (1, 1),
            (0, 1),
            (3, 0),
            (0, 0),
            (1, 2),
            (0, h),
        )
        assert [CHART[D][0][z] for z in pre[D] if z < 3][-3:] == [
            [65173, C, Y],
            [C, Y, 65173],
        ][h]
        history[site].append(tuple(pre[w] for w in RING))
        if not h:
            prior[case] = start, pre, state
            target = state
        else:
            a, b, c = prior[case]
            assert a == start and [w for w in RING if pre[w] != b[w]] == [D]
            assert isolated(c) == isolated(state)
            assert signature(c, RING) != signature(state, RING)
            assert shortest((tuple(c.values()), tuple(state.values()))) == 160
        joint = 65173 if not h else C
        routes = {
            plan: read_test(status, pre, plan, sample)
            for plan, sample in samples.items()
        }
        assert routes == {
            "CHHVYYDC": (U, 64786, V, Y, 65252, D, joint, X if h else None),
            "CHVHYYDC": (U, 64786, None, V, 65252, None, None, None),
            "HHVYYD": (64786, V, Y, 65252, D, joint),
            "XXC": (None, None, U),
            "DD": (None, None),
            "DDCXDCD": (None, None, U, None, None, None, None),
            "HHHCXCXU": (64786, V, X, U, C, X, 65155, P),
            "YDVDY": (65252, None, None, None, None),
            "+D": (joint,),
        }
        future = list(Q["intakes"](CHART, books[U][len(pre[U]) :]))
        assert future[:2] == [(C, S), (S, P) if h else (P,)]
    assert [len(set(v)) for v in history.values()] == [3, 3]
    print(
        "Distinct seven-book prefixes by site:", [len(set(v)) for v in history.values()]
    )
    print(
        "Six releases, 54 native tests. Earliest recipient and payment differences: requests 6 and 8."
    )
    return target


def check_archive(target):
    records = archive()
    assert len(records) == len({r[0] for r in records}) == 2184
    funded = [row for row in records if row[0][0]]
    assert len(funded) == 2160
    assert groups(records, 1, False) == (54, 54, 0, 0, 0)
    assert groups(funded, 1, True) == (338, 338, 0, 0, 0)
    assert groups(records, 2, False) == (42, 48, 5, 769, 6358)
    assert groups(funded, 2, True) == (270, 278, 8, 87, 139)
    panel = Counter()
    for key, first, second, f in records:
        if isolated(second) == isolated(target):
            state = second.copy()
            recipient = [offer(state, WHO[w]) for w in "CHHVYYDC"]
            panel[second[V], second[D], recipient[-1], f] += 1
    assert panel == {
        ((0, 0), (0, 0), None, False): 494,
        ((0, 0), (0, 1), X, True): 6,
        ((0, 0), (0, 0), None, True): 5,
        ((0, 2), (0, 1), None, True): 3,
        ((0, 2), (0, 0), None, False): 3,
    }
    print(
        "2,184 stops per choice. Pooled isolated classes splitting on connection: 0/54 then 5/42."
    )
    print(
        "511 matched stops. All six successes and eight refusals have S with the next P."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks require assertions")
    check_archive(verify())

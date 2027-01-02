"""Check every order against the incoming and outgoing records, then read the free clocks."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
T = run_path(str(HERE.parent / "read.py"))
Q = A["Q"]
DIGEST = "513bbd8f3d398bd8b75bd0649929cff6a9e5ffe282b11d5ff40c340c74fab4d1"


def at_cut(book, initial):
    n, d = initial
    n -= 1
    for op in book:
        if op < 3:
            assert op == d and n > 0
            n -= 1
            d = (d + 1) % 3
        else:
            assert op < 6
            n += 1
    return n, d


def pay(chart, clients, opening, steps, sample):
    """All four workers ask for the remaining issues in the opened turns."""
    stock = {}
    outputs = {}
    late = {}
    for w in clients:
        prefix = b"".join(frame[w] for frame in steps)
        stock[w] = at_cut(prefix, (opening[w][0] + 1, opening[w][1]))
        outputs[w] = bytes(t for t in prefix if t < 3)
        late[w] = stock[w][0]
    log, pages = sample
    appointments = iter(log)
    bought = Counter()
    fresh = defaultdict(bytearray)

    def offer(w):
        n, d = stock[w]
        reply = 8 if n == 0 else 0
        assert next(appointments) == [w, 0, reply]
        if reply:
            return False
        v = chart[w][0][d]
        assert v not in stock
        fresh[w].append(d)
        fresh[v].append(3 + chart[v][1].index(w))
        stock[w] = (n - 1, (d + 1) % 3)
        return True

    for w in clients:
        for _ in range(6 - len(outputs[w])):
            if not offer(w):
                assert next(appointments) == [w, 1, 0]
                bought[w] += 1
                stock[w] = (1, stock[w][1])
                assert offer(w)
    for w in clients:
        assert not offer(w)
        assert stock[w] == (0, opening[w][1])
        assert outputs[w] + fresh[w] == bytes((opening[w][1] + i) % 3 for i in range(6))
    assert next(appointments, None) is None
    assert {str(v): ops.hex() for v, ops in fresh.items()} == pages
    return bought, late


def marks(page, chart, reader):
    u, c, p, s = reader
    result = []
    for incoming, chunk in groupby(page, lambda w: w % 8 >= 3):
        if incoming:
            contacts = tuple(chart[u][1][w % 8 - 3] for w in chunk)
            target = (s, p)[len(result) % 2]
            valid = (
                contacts.count(target) == 1
                and set(contacts) <= {target, c}
                and contacts.count(c) <= 1
            )
            result.append(int(c in contacts) if valid else None)
    return result


def frame(chart, changes):
    pages = {v: bytes.fromhex(changes.get(str(v), "")) for v in chart}
    assert len(changes) == sum(bool(p) for p in pages.values())
    sent, received = {}, {}
    for v, page in pages.items():
        for op in page:
            payload, slot = divmod(op, 8)
            assert slot < 6
            if slot < 3:
                q = chart[v][0][slot]
                if q in chart:
                    sent.setdefault((v, q), []).append(payload)
            else:
                q = chart[v][1][slot - 3]
                if q in chart:
                    received.setdefault((q, v), []).append(payload)
    assert sent == received
    return pages


def samples():
    raw = decompress(A["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    archive = iter(json.loads(raw))
    free = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    for level, scan, t, initial, times in A["openings"]():
        _, readers, circuits, chart, _ = layouts[level]
        books, _ = Q["validate_release"](chart, circuits, t, free[f"{level}/{scan}"][t])
        start = dict(zip(sorted(chart), initial, strict=True))
        layout = A["roles"](readers, circuits, chart)
        clients = tuple(w for _, u, v in layout for w in (u, v))
        assert len(set(clients)) == 4
        for k in (1, len(times)):
            sphere, r, key, number, branches = next(archive)
            assert (sphere, r, key, number) == (level, scan, t, k)
            words = T["CHECK"](chart, books, times[k - 1][0], readers[1], k)
            opening = {w: at_cut(words[w], start[w]) for w in clients}
            for funding, (history, purchase) in zip(A["FOUR"], branches, strict=True):
                assert len(history) == 20
                steps = [frame(chart, m) for m in history]
                charged, late = pay(chart, clients, opening, steps[:4], purchase)
                if not any(funding):
                    for w in words:
                        assert books[w].startswith(
                            words[w] + b"".join(s[w] for s in steps)
                        )
                for j, (source, u, v) in enumerate(layout):
                    z = int(
                        3 + chart[u][1].index(readers[j + 1][1])
                        in next(
                            list(g)
                            for inside, g in groupby(
                                reversed(words[u]), lambda s: s >= 3
                            )
                            if inside
                        )
                    )
                    y = at_cut(words[source], start[source])[0] - 1
                    assert (
                        y
                        == len(
                            next(
                                list(g)
                                for inside, g in groupby(
                                    reversed(words[source]), lambda s: s >= 3
                                )
                                if inside
                            )
                        )
                        - 1
                    )
                    assert all(
                        steps[i][u]
                        and all((w % 8 >= 3) == bool(i % 2) for w in steps[i][u])
                        for i in range(4)
                    )
                    assert all(
                        steps[i][v]
                        and all((w % 8 >= 3) == bool(i % 2) for w in steps[i][v])
                        for i in range(4)
                    )
                    assert z in (0, 1) and y in (0, 1)
                    heard = marks(b"".join(s[u] for s in steps), chart, readers[j + 1])
                    yield (
                        (level, scan, t, k, j),
                        funding,
                        z,
                        y,
                        charged[u],
                        charged[v],
                        late[u],
                        late[v],
                        heard,
                    )
    assert next(archive, None) is None


def rhythm(z, y):
    """Marks after the release primary, assuming the original recurrence."""
    if z == y:
        return ([y, 1 - z, 1 - y, z] * 3)[:10]
    return [y, z] * 5


def check():
    tables = defaultdict(dict)
    costs = Counter()
    guesses = Counter()
    errors = Counter()
    miss = Counter()
    for case, funding, z, y, u, v, after_u, after_v, word in samples():
        level, scan, t, k, j = case
        own = funding[j]
        assert u == 2 - z and v == 2 - own
        assert after_v == 1 + own and after_u == 2 - (own | y)
        # The two sites have no direct link. Their later marginal prices
        # for three more isolated jobs depend only on spendable balances.
        cost_late = 6 - after_v - after_u
        assert cost_late == 3 + y - own * y
        assert len(word) == 10 and word[:2] == [y | own, 1 - (y | own)]
        assert (case, funding) not in costs
        costs[case, funding] = u + v
        tables[level, scan, t, k, funding][j] = (z, y, word)
        predicted = rhythm(z, y | own)
        guesses[j, *funding, word == predicted] += 1
        errors[j, *funding] += sum(i != b for i, b in zip(word, predicted, strict=True))
        miss[j, *funding] += word.count(None)
    assert len(tables) == 2048
    assert guesses == {
        (0, 0, 0, True): 512,
        (1, 0, 0, True): 512,
        (0, 1, 0, True): 256,
        (0, 1, 0, False): 256,
        (1, 1, 0, True): 512,
        (0, 0, 1, True): 128,
        (0, 0, 1, False): 384,
        (1, 0, 1, True): 256,
        (1, 0, 1, False): 256,
        (0, 1, 1, False): 512,
        (1, 1, 1, True): 256,
        (1, 1, 1, False): 256,
    }
    assert sum(errors.values()) == 7040 and miss[0, 1, 1] == sum(miss.values()) == 768
    print(
        "Original ten-mark forecasts",
        sum(n for key, n in guesses.items() if key[-1]),
        "of",
        len(costs),
        "missed marks",
        sum(errors.values()),
        "including",
        sum(miss.values()),
        "off pattern",
    )
    grouped = Counter()
    delays = Counter()
    controls = Counter()
    periods = Counter()
    learned = {}
    complete = 0
    for (level, scan, t, k, funding), arms in sorted(
        tables.items(), key=lambda pair: pair[0][3]
    ):
        place = (level, scan, t, k)
        assert sum(
            costs[(*place, j), (0, 0)] - costs[(*place, j), funding] for j in range(2)
        ) == sum(funding)
        grouped[t[0] == "-", funding] += 1
        for j in range(2):
            z, y, word = arms[j]
            original = tables[(*place, (0, 0))][j][2]
            assert original == rhythm(z, y)
            if sum(funding) == 1 and funding[j]:
                assert word == [1, 0] * 5
                difference = [x - p for x, p in zip(word, original, strict=True)]
                periods[
                    next(s for s in range(1, 11) if difference[s:] == difference[:-s])
                    if any(difference)
                    else 0
                ] += 1
            if funding == (1, 0) and j == 1:
                assert word == original
            if funding == (0, 1) and j == 0:
                controls[word == original] += 1
            if funding == (1, 1) and j == 0:
                delays[next(i for i, b in enumerate(word, 1) if b != i % 2)] += 1
        # Retrospective transfer of the complete word including off-pattern
        # marks. No launch labels enter the key. Only the two first local
        # bits and the prices on each arm are needed.
        inputs = tuple(
            (arms[j][0], arms[j][1], costs[(*place, j), funding]) for j in range(2)
        )
        outputs = tuple(tuple(arms[j][2]) for j in range(2))
        if level == 202 and scan == 0 and k == 1:
            assert learned.setdefault(inputs, outputs) == outputs
        else:
            assert learned[inputs] == outputs
            complete += 1
    assert len(learned) == 64 and complete == 1792
    assert controls == {True: 128, False: 384}
    assert delays == {4: 64, 6: 256, 8: 192}
    assert periods == {0: 256, 2: 256, 4: 512}
    print("Purchases by earlier set and grants", grouped)
    print("Contrast periods (zero denotes no contrast)", periods)
    print("First change at U on adding the second source", delays)
    print("Joint ten-mark responses predicted on the remaining copies", complete)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

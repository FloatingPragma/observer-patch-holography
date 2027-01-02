"""A fixed return question and separate full job assays. See LOAD_ECHO.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RUN = run_path(str(HERE / "acquire_load_echo.py"))
CHECK = run_path(str(HERE / "third_grant.py"))
DIGEST = "3ae6fccb215443e9fbfc75b053581d4bc4f1913f5ee4d08399b10db58cb0c10e"


def unpack(rows):
    books = {u: bytes.fromhex(w) for u, w in rows}
    assert len(rows) == len(books)
    return books


def inventory(rows, slots, links, loads, doors, empty):
    """The simultaneous top-up only runs through the first paying lane."""
    issued = Counter()
    received = Counter()
    jobs = {}
    for u, word in unpack(rows).items():
        assert word
        if u in loads:
            assert len(word) == 1 and word[0] % 8 == doors[u]
            v = links[u][doors[u]]
            jobs[u] = v
            issued[u, v, word[0] // 8] += 1
        else:
            for w in word:
                assert 3 <= w % 8 < 6
                v = slots[u][w % 8 - 3]
                received[v, u, w // 8] += 1
    assert issued == received and jobs.keys() == loads - empty
    return jobs


def decode(rows, slots, links):
    """A single launch with no second surplus, no implicit launch tick."""
    streams = {u: iter(w) for u, w in unpack(rows).items()}
    u = 649
    chain = [u]
    while (k := next(streams[u], None)) is not None:
        assert k % 8 < 3
        v = links[u][k % 8]
        assert next(streams[v]) == k - k % 8 + 3 + slots[v].index(u)
        chain.append(v)
        u = v
    assert all(next(w, None) is None for w in streams.values())
    return chain


def reading(chain):
    assert chain[:3] == [649, 732, 653]
    mark = chain.index(736, 2)
    stop = chain.index(732, mark + 1)
    return (chain[2 : stop + 1].count(732), chain[stop - 1]), (1, mark, stop)


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress(RUN["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    assert sha256((HERE / "LOAD_ECHO_PLAN.md").read_bytes()).hexdigest() == RUN["PLAN"]
    _, links, hand, _, loads, _, stored = RUN["A"]["load"]()
    assert len(loads) == 265
    assert [rev for rev, _ in stored] == [False, True]
    answers = {}
    for (rev, trials), (key, rows) in zip(stored, json.loads(raw), strict=True):
        assert rev == key
        slots = {
            u: sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        start = CHECK["A"]["start"](links, hand, loads, trials, "low", False)
        assert len(loads - start[1]) == 186
        assert [((j, k), tuple(arm)) for j, k, arm, *_ in rows] == list(
            product(RUN["STAGES"], RUN["SETTINGS"])
        )
        comparisons = {}
        for j, k, arm, prep, first, pulse, last in rows:
            doors, empty = (t.copy() for t in start)
            for grant, books in zip(
                RUN["schedule"](tuple(arm), j, k), prep, strict=True
            ):
                CHECK["block"](links, rev, doors, empty, grant, books)
            before = inventory(first, slots, links, loads, doors, empty)
            assert len(before) == 186 + k + len(arm)
            chain = decode(pulse, slots, links)
            result, legs = reading(chain)
            assert set(chain) & start[1] == {122} and chain[-1] == 122
            fast = bool(k and 1852 in arm)
            assert (result, legs) == (
                ((1, 653), (1, 3, 9)) if fast else ((3, 821), (1, 27, 31))
            )
            assert answers.setdefault(fast, chain) == chain
            prior = Counter()
            for step in prep:
                for u, w in unpack(step).items():
                    prior[u] += sum(b % 8 >= 3 for b in w)
            assert prior[732] == 3 * int(fast)
            assert prior[653] == int(fast)
            assert links[653][doors[653]] == (736 if fast else 732)
            local = unpack(pulse)[732]
            assert local[:3] == bytes(
                [
                    3 + slots[732].index(649),
                    links[732].index(653),
                    3 + slots[732].index(653),
                ]
            )
            CHECK["block"](links, rev, doors, empty, [649], pulse)
            after = inventory(last, slots, links, loads, doors, empty)
            assert after.keys() == before.keys() | {122}
            assert all(after[s] == before[s] for s in before.keys() & start[1])
            if k:
                y = 1350 in arm
                t = arm[-1] if arm and arm[-1] != 1350 else None
                changed = set(before) & start[1]
                expect = {1350, 1852, 1854 if j == 5 else 2136}
                if k == 5:
                    expect.update((1354, 720))
                if y:
                    expect.add(1354 if k == 3 else 1598)
                if t:
                    expect.add(720 if k == 3 else 900)
                assert changed == expect
                comparisons[j, k, y, t] = before, after, result

        for j, k, y in product(range(2, 6), (3, 5), (False, True)):
            v, d, e = [comparisons[j, k, y, x] for x in (1852, 720, None)]
            assert d[2] == e[2] != v[2]
            for i in (0, 1):
                assert v[i].keys() == d[i].keys()
                assert d[i].keys() - e[i].keys() == {720 if k == 3 else 900}
                assert v[i][720 if k == 3 else 900] == d[i][720 if k == 3 else 900]
            assert v[0][720 if k == 3 else 900] == (807 if k == 3 else 809)
            assert sum(v[0][u] != d[0][u] for u in v[0]) == (20 if k == 3 else 21)
        print(
            "Reversed",
            rev,
            "54 isolated pulses, 108 inventories, 16 matched occupied sets.",
        )
    assert [len(answers[k]) - 1 for k in (False, True)] == [95, 29]


if __name__ == "__main__":
    check()

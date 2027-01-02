"""Predict the later job after an extra payment at 11. See PRICE_TURN.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "price.py"))
B = P["B"]
PLAN = "b2bc00f1439f221ae7f7ef5beefcf20556a1b8de0bd4dfb9ba8cdb645a2ae896"
FILE = HERE / "price_turn.json.gz"
RAW = "5434d866c06518eaa6aa5b0575b0a0bebda4791ef74e7f187fe51ee90398ea0e"
SHORT = [9, 17, 11, 3, 3, 15, 13, 5, 19, 11, 5, 7]
COMP = [3, 3, 5, 5, 7, 9, 11, 13, 15, 17, 19]
Z = [
    5,
    4,
    4,
    5,
    4,
    5,
    4,
    4,
    4,
    4,
    4,
    5,
    4,
    4,
    4,
    4,
    4,
    4,
    4,
    4,
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    3,
    2,
    2,
    2,
    2,
    2,
    2,
]
ORD = [352] * 2 + [252] * 4 + [202] * 4 + [252] * 2 + [202] * 8 + [152] * 12 + [102] * 6
ALT = [((1, 1, 13), (1, 2, 13)), ((1, 4, 10), (4, 10, 10)), ((1, 12, 20), (10, 12, 20))]
PAIRS = [
    ((1, 1, 13), (2, 4, 13)),
    ((1, 7, 17), (7, 10, 17)),
    ((1, 10, 17), (10, 10, 17)),
    ((1, 15, 35), (10, 15, 35)),
    ((1, 16, 28), (10, 16, 28)),
    ((1, 17, 28), (10, 17, 28)),
    ((1, 18, 21), (2, 18, 21)),
    ((9, 12, 27), (12, 24, 24)),
    ((9, 16, 18), (9, 18, 27)),
    ((31, 33, 35), (31, 35)),
]


def balance():
    d = P["D"]
    for seq, grants in ((Z, [11] + COMP), (ORD, [1, 0] * 300 + [32] * 2 + P["TAIL"])):
        v = Counter(grants)
        assert len(seq) == 38
        for i, z in enumerate(seq):
            assert v[i] == 3 * z - sum(Zj for j, Zj in enumerate(seq) if i in d[j])
        assert len(grants) == sum(z for i, z in enumerate(seq) if 38 in d[i])
    print(sum(Z) * 3)


def native():
    assert sha256((HERE / "PRICE_TURN_PLAN.md").read_bytes()).hexdigest() == PLAN
    tools = run_path(str(HERE / "acquire_price.py"))
    law, read = tools["L"], tools["A"]

    def sample(base, p, turn, bids, repeat=False):
        tail = P["TAIL"]
        extra = ([11] + COMP) if turn else []
        if repeat:
            extra = sorted(SHORT) + SHORT * 2
        b = law["reserve"](
            base, list(p) + [0, 1] * 300 + [32] * 2 + tail + extra + list(bids) + [26]
        )
        bus = []

        def track(batch=(), stop=lambda: False):
            law["advance_reserved"](b, batch, limit=0)
            while not b.settled and not stop():
                mark = b.words(11).size
                law["advance_reserved"](b, limit=1)
                for x in b.words(11)[mark:]:
                    if x < 251:
                        continue
                    u = int(b.a.priority[11, x - 251])
                    frame = (
                        [
                            int(b.direct[0]),
                            int(b.direct[3]),
                            int(b.first[1]),
                            int(b.first[3]),
                        ]
                        if u == 0
                        else []
                    )
                    bus.append(
                        [
                            u,
                            int(b.mask[u]),
                            *map(int, b.known[u]),
                            *map(int, b.page[u]),
                            *frame,
                        ]
                    )

        def clear(batch):
            law["advance_reserved"](b, batch)
            assert b.settled

        for u in p:
            track([u])
        n = b.words(11).size
        start = b.credit.copy()
        init = b.debit.copy()
        code = 251 + list(b.a.priority[11]).index(0)
        track([1] * 300, lambda: b.credit[0] - start[0] >= 2)
        track([0] * 300, lambda: b.credit[32] - start[32] >= 54)
        track([32] * 2, lambda: b.words(11)[n:].tobytes().count(code) >= 113)
        cut = b.words(11).size
        assert b.words(11)[n:].tobytes().count(code) == 113
        track([11] if turn else [])
        if turn:
            assert b.funding_log[11, cut] == (1,)
        track(tail)
        assert b.settled
        words = b.words(11)[n:].tobytes().hex()
        reports = b.front[1, start[11] : b.credit[11]].tolist()
        journal = json.dumps(
            list(b.journal(11)), sort_keys=True, separators=(",", ":")
        ).encode()
        rec = [cut - n, words, reports, sha256(journal).hexdigest(), bus]
        if turn:
            clear(COMP)
        assert (b.debit - init)[:38].tolist() == [
            3 * (a + z * turn) for a, z in zip(ORD, Z)
        ]
        assert int(b.credit[11] - start[11]) == 756 + 13 * turn
        if repeat:
            record = []
            for seq in (SHORT, sorted(SHORT), SHORT):
                before = read["cut"](b)
                for u in seq:
                    clear([u])
                record.append(read["since"](b, before))
            rec = record
        before = read["cut"](b)
        for u in bids:
            clear([u])
        paid = read["since"](b, before)
        before = read["cut"](b)
        clear([26])
        assert not b.remaining
        return [rec, paid, read["since"](b, before)]

    blocks = []
    seed = P["opening"]()
    bids = {p: P["minimum"](B["prepare"](seed[0], p)) for pair in PAIRS for p in pair}
    for rev in (False, True):
        base = law["Settlement"](
            law["prepare"](0, placement=1, stock=4, seed=1744, reverse_priority=rev)
        ).advance()
        rows = []
        for pair in PAIRS:
            for p in pair:
                rows.append(
                    [
                        p,
                        bids[p],
                        *[sample(base, p, turn, bids[p]) for turn in (0, 1)],
                        sample(base, p, 0, bids[p], True),
                    ]
                )
        blocks.append([rev, read["since"](base, [0] * 38), rows])
    return json.dumps(blocks, sort_keys=True, separators=(",", ":")).encode()


def lower_bounds():
    def iterate(at, depth):
        g = [300 * int(i in at) for i in range(38)]
        x = g.copy()
        for _ in range(depth):
            x = [g[i] + sum(x[j] // 3 for j in P["D"][i] if j < 38) for i in range(38)]
        return x

    assert iterate([1], 5)[0] >= 6
    grants = iterate([0, 1], 11)
    assert grants[32] >= 56 and grants[0] // 3 >= 191
    assert Counter(SHORT) == Counter(COMP + [11])


def seven(word, slots):
    w = bytes.fromhex(word)
    # Read only 11. The contiguous run of receipts contains the pilot.
    code = 251 + slots[11].index(0)
    starts = []
    for i, x in enumerate(w):
        if x == code:
            while i > 0 and w[i - 1] >= 251:
                i -= 1
            starts.append(i)
    bins = [w[a:b] for a, b in zip(starts[126:133], starts[127:134])]
    assert len(bins) == 7
    return tuple(
        tuple(q.count(251 + slots[11].index(u)) for q in bins) for u in (14, 18)
    ) + (tuple(sum(x < 251 for x in q) for q in bins),)


def audit():
    balance()
    lower_bounds()
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == RAW
    blocks = json.loads(raw)
    assert len(blocks) == 2
    seed = P["opening"]()
    results = {}
    for pair in PAIRS:
        for p in pair:
            h, ordinary = P["experiment"](seed, p)
            changed, turned = P["experiment"](seed, p, True)
            assert B["prepare"](changed, COMP) == h == B["prepare"](h, SHORT)
            results[p] = (h, P["minimum"](h), ordinary, turned)
    for r, (rev, cold, rows) in enumerate(blocks):
        assert r == rev and len(rows) == 20
        slots, _, _ = P["X"]["initial"](1744, rev, cold)
        signatures = []
        for p, (prep, bids, ordinary, turned, repeat) in zip(
            (p for g in PAIRS for p in g), rows, strict=True
        ):
            h, bid, unchanged, changed = results[p]
            assert list(p) == prep and list(bid) == bids
            paid, job = P["probe"](h, bids, slots)
            assert min(P["count"](job)) >= 3
            for arm, ref in ((ordinary, unchanged), (turned, changed)):
                (cut, hexword, reports, _, bus), actual, probe = arm
                w, f, _, _, held = ref[r]
                assert (hexword, reports) == (w.hex(), list(f))
                assert w[:cut].count(251 + slots[11].index(0)) == 113
                assert w[cut - 1] >= 251 > w[cut]
                assert len(bus) == len(held[1]) + len(f)
                assert (actual, probe) == (paid, job)
            before, after = ordinary[0], turned[0]
            cut = before[0]
            assert cut == after[0] and before[1][: cut * 2] == after[1][: cut * 2]
            assert repeat[1:] == [paid, job]
            records = repeat[0]
            assert len(records) == 3 and records[0] == records[2]
            for seq, pages in zip((SHORT, sorted(SHORT)), records):
                assert P["probe"](h, seq, slots)[0] == pages
            signatures.append([bytes.fromhex(record["11"]) for record in records[:2]])

        counts = Counter()
        for i, pair in enumerate(PAIRS):
            a, b = rows[i * 2 : i * 2 + 2]
            o, t = a[2][0], b[2][0]
            assert o[:4] == t[:4]
            counts["equal packets"] += o[4] == t[4]
            if i >= 8:
                assert o[4] == t[4]
            u, v = [bytes.fromhex(k[3][0][1]) for k in (a, b)]
            assert u != v
            first = next(j for j, (x, y) in enumerate(zip(u, v), 1) if x != y)
            counts["different gaps"] += (
                seven(u.hex(), slots)[2] != seven(v.hex(), slots)[2]
            )
            counts["different streams"] += (
                seven(u.hex(), slots)[:2] != seven(v.hex(), slots)[:2]
            )
            counts["different prices"] += len(a[1]) != len(b[1])
            counts["different lists"] += a[1] != b[1]
            (x, ctrl), (y, other) = signatures[i * 2 : i * 2 + 2]
            assert len(x) == len(y) == 28
            diff = next(j for j, (lhs, rhs) in enumerate(zip(x, y), 1) if lhs != rhs)
            counts["sorted distinguishes"] += ctrl != other
            assert diff < 18
            print(rev, pair, a[1], b[1], first, diff)
        print(rev, counts)
        assert (
            counts["equal packets"] == 8
            and counts["different prices"] == 2
            and counts["different lists"] == 5
        )
        assert counts["sorted distinguishes"] == 2 and not counts["different gaps"]
        for p in PAIRS[8]:
            print(
                p,
                [
                    P["count"](P["probe"](results[p][0], bid, slots)[1])
                    for bid in ([], [18])
                ],
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] == ["--native"]:
        assert native() == decompress(FILE.read_bytes())
        print("Native trials agree.")
    else:
        audit()

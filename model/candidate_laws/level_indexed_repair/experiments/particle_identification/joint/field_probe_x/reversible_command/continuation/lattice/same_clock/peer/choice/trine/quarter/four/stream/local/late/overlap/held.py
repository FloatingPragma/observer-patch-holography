"""A fresh receiver-only prefix followed by a paid forecast at all stations."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "decode.py"))
OPS = run_path(str(HERE.parents[1] / "acquire.py"))
G = D["GRAPH"]
IDS = D["IDS"]
PAID = 48000
PILOT = 190
CUT = 1924
OPEN = HERE / "prefix.json.gz"
FROZEN = HERE / "forecast.json"
FULL = HERE / "held.json.gz"


def fresh(rev, reverse):
    ids, a = OPS["setup"](202, rev, 1479)
    assert ids == IDS and a.bea == 5
    b, _ = OPS["release"](a, ids, OPS["PULSES"]["B"], reverse)
    assert b.settled and all(b.debit[i] for i in ids)
    assert [[(ids + [a.sink]).index(v) for v in a.near[u]] for u in ids] == list(
        map(list, G)
    )
    return b


def prefix(base):
    b = OPS["reserve"](base, {0: PAID})
    OPS["advance_reserved"](b, {0: PAID}, limit=0)
    while b.debit[0] - base.debit[0] < 3 * (CUT + 1):
        b.advance(limit=1)
    assert b.credit[27] - base.credit[27] < PILOT
    word = b.words(0)[len(base.words(0)) : -2].tolist()
    order = b.a.priority[0].tolist()
    counts = iter(b.front[0, base.credit[0] : b.credit[0]].tolist())
    first = None
    marks = []
    debits = 0
    for c in word:
        if c < 3:
            debits += 1
        else:
            a = next(counts)
            keep = order[c - 3] == 5 and debits <= 375 * 3
            if keep and first is None:
                first = a
            marks.append((a - first) % 2 if keep else None)
    return dict(priority=order, word=bytes(word).hex(), marks=marks)


def layout(rev):
    row = next(
        r
        for r in json.loads(decompress(D["PARENT"].read_bytes()))
        if r["reverse"] == rev
    )
    return [[IDS.index(j) for j in d if j >= 0] for d in row["order"]]


def predict(h, rev, extra):
    # The receiver simulates the known service on its inferred starting doors.
    order = layout(rev)
    hand = list(h)
    money = [PAID] + [0] * 22
    entries = [bytearray() for _ in IDS]
    bill = [0] * 22
    replies = [0] * 22
    marks = []
    granted = False
    visits = [[i for i, u in enumerate(IDS) if u % 2 == lane] for lane in (0, 1)]
    while any(money[:22]):
        for lane in visits:
            arrivals = {}
            for u in lane:
                for _ in range(min(3, money[u])):
                    k = hand[u]
                    v = G[u][k]
                    hand[u] = (k + 1) % 3
                    entries[u].append(k)
                    money[u] -= 1
                    if v == 22:
                        bill[u] += 1
                    else:
                        arrivals.setdefault(v, []).append(order[v].index(u))
            for v, senders in arrivals.items():
                for slot in sorted(senders):
                    entries[v].append(3 + slot)
                    replies[v] += 1
                    money[v] += 1
                    if v == 0 and order[0][slot] == 11:
                        marks.append(replies[11])
            if extra and not granted and replies[19] >= PILOT:
                assert replies[19] == PILOT
                money[19] += 1
                granted = True
    assert sum(bill) == PAID + extra
    return dict(words=[w.hex() for w in entries], bill=bill, reported=marks)


def seal(trial):
    return dict(
        words=[sha256(bytes.fromhex(w)).hexdigest() for w in trial["words"]],
        bill=trial["bill"],
        reports=sha256(json.dumps(trial["reported"]).encode()).hexdigest(),
    )


def compare(before, after):
    def first(a, b):
        return next(
            (i for i, (u, v) in enumerate(zip(a, b), 1) if u != v),
            None if len(a) == len(b) else min(len(a), len(b)) + 1,
        )

    return dict(
        first_entries=[
            first(bytes.fromhex(a), bytes.fromhex(b))
            for a, b in zip(before["words"], after["words"], strict=True)
        ],
        direct_mark=first(before["reported"], after["reported"]),
    )


def freeze(rows):
    tables = D["tables"]()
    frozen = []
    for rev, row in enumerate(rows):
        h = D["read"](row, tables)
        a, b = [predict(h, rev, x) for x in [False, True]]
        for r in (a, b):
            assert r["words"][0].startswith(row["word"])
        print(rev, compare(a, b), a["bill"], flush=True)
        frozen.append(dict(baseline=seal(a), test=seal(b), change=compare(a, b)))
    return frozen


def encode(data):
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def prepare(record=False):
    rows = [prefix(fresh(r, False)) for r in (False, True)]
    if record:
        with OPEN.open("xb") as f:
            f.write(compress(encode(rows), mtime=0))
    assert encode(rows) == decompress(OPEN.read_bytes())
    result = json.dumps(freeze(rows), sort_keys=True, indent=2).encode() + b"\n"
    if record:
        with FROZEN.open("xb") as f:
            f.write(result)
    assert result == FROZEN.read_bytes()
    print("frozen", sha256(result).hexdigest(), flush=True)


def actual(b, rev, reverse, extra):
    money = {0: PAID}
    if extra:
        money[27] = 1
    t = OPS["reserve"](b, money)
    if extra:
        OPS["advance_reserved"](t, {0: PAID}, limit=0)
        while t.credit[27] - b.credit[27] < PILOT:
            assert not t.settled
            t.advance(limit=1, reverse=reverse)
        assert t.credit[27] - b.credit[27] == PILOT
        OPS["advance_reserved"](t, {27: 1}, reverse=reverse)
    else:
        OPS["advance_reserved"](t, money, reverse=reverse)
    assert t.settled and not t.remaining
    words = [t.words(u)[len(b.words(u)) :].tobytes() for u in IDS]
    bill = [
        sum(w.count(k) for k, v in enumerate(G[i]) if v == 22)
        for i, w in enumerate(words)
    ]
    credit = t.front[0, b.credit[0] : t.credit[0]] - b.credit[5]
    order = layout(rev)[0]
    senders = (order[v - 3] for v in words[0] if v >= 3)
    marks = [int(v) for u, v in zip(senders, credit, strict=True) if u == 11]
    return dict(words=[w.hex() for w in words], bill=bill, reported=marks)


def check_trial(pair, goal):
    a, b = pair
    assert compare(a, b) == goal["change"]
    for name, trial in zip(("baseline", "test"), pair, strict=True):
        assert seal(trial) == goal[name], name


def measure(record=False):
    expected = json.loads(FROZEN.read_bytes())
    rows = []
    for rev, goal in enumerate(expected):

        def run(reverse):
            start = fresh(bool(rev), reverse)
            return [actual(start, rev, reverse, extra) for extra in (False, True)]

        trial = run(False)
        assert trial == run(True)
        check_trial(trial, goal)
        rows.append(trial)
        print("both traversals agree", rev, goal["change"], flush=True)
    if record:
        with FULL.open("xb") as f:
            f.write(compress(encode(rows), mtime=0))
    assert encode(rows) == decompress(FULL.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--freeze"], ["--record"]):
        raise SystemExit("Enable assertions. --freeze and --record create once.")
    if sys.argv[1:] != ["--record"]:
        prepare(bool(sys.argv[1:]))
    if sys.argv[1:] != ["--freeze"]:
        measure(bool(sys.argv[1:]))

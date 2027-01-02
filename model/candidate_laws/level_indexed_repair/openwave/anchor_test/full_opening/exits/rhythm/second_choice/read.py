"""A local choice and the minimum cost of reading both answers at 4720."""

from collections import Counter, defaultdict
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
SHELLS = LAW / "openRSI/thermal/shells"
W = run_path(str(SHELLS / "paid_return.py"))
B = 4720
FOUR = (5636, 5873, 3142, 6114)
JOINT = (2, 2, 12)
READ = {"02c": "00", "a2c": "00", "acc": "11", "b2a": "10", "b2c": "11", "cac": "01"}
sink, links, hand, book = W["N"]["read"]()
slots = {u: sorted(v for v in links[u] if v != sink) for u in links}
initial = {u: (hand[u] + sum(book[u][:3])) % 3 for u in links}
assert slots[B] == [4505, 4509, 4941]


def run(h, times, reverse=False):
    # One release. Test each local threshold only at a committed service cut.
    surplus = {h: 1}
    doors = {}
    words = defaultdict(list)
    side = h % 2
    paid = 0
    while surplus:
        incoming = defaultdict(list)
        for u, x in list(surplus.items()):
            if u % 2 != side:
                continue
            assert x <= 3
            del surplus[u]
            d = doors.get(u, initial[u])
            for _ in range(x):
                v = links[u][d]
                words[u].append(d)
                d = (d + 1) % 3
                if v != sink:
                    assert u % 2 != v % 2
                    incoming[v].append(u)
            doors[u] = d
        for v, payers in incoming.items():
            surplus[v] = surplus.get(v, 0) + len(payers)
            words[v].extend(
                3 + slots[v].index(u) for u in sorted(payers, reverse=reverse)
            )
        while paid < len(times) and len(words[B]) >= times[paid]:
            surplus[B] = surplus.get(B, 0) + 1
            paid += 1
        side = 1 - side
    assert paid == len(times)
    return {u: bytes(w) for u, w in words.items() if w}


def data(name, digest):
    raw = decompress((SHELLS / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def check(panel, h, answers, rev, old):
    # Match the actual native replies at credits 331 and 333.
    for j, position, payer in [(2, 3, 4505), (4, 4, 4941)]:
        w = panel[h, j]
        assert run(h, (2 * j - 1,), rev)[B] == w
        payers = [slots[B][x - 3] for x in w if x >= 3]
        assert (payers[position] == payer) == bool(int(answers[h][j // 2 - 1]))
    assert run(h, (), rev)[B] == old[h][B][0]
    assert len(panel[h, 2]) == 13 and Counter(panel[h, 2]) == Counter(panel[h, 4])


def restricted(answers, rev):
    # A one-unit command is chosen from local entries only. Before the grant
    # the twelve entries are common, so each deterministic choice fixes a cut.
    for j in range(1, 13):
        ws = {h: run(h, (j,), rev)[B] for h in FOUR}
        assert len({tuple(sorted(Counter(w).items())) for w in ws.values()}) == 1
        kind = 0 if j <= 6 else (1 if j <= 8 else None)
        for a in FOUR:
            for b in FOUR:
                assert (ws[a] == ws[b]) == (
                    kind is None or answers[a][kind] == answers[b][kind]
                )
        for axis in (0, 1):
            # Balanced pools conditional on either axis.
            for sign in "01":
                subset = [h for h in FOUR if answers[h][axis] == sign]
                assert len(subset) == 2
                assert len({ws[h] for h in subset}) == (
                    1 if kind in (axis, None) else 2
                )
    read = {"ba1": "00", "bc1": "01", "ab1": "10", "bac": "11", "bca": "11"}
    words = {h: run(h, (1, 1), rev)[B] for h in FOUR}
    assert len({tuple(sorted(Counter(w).items())) for w in words.values()}) == 1
    for h, w in words.items():
        assert read["".join("012abc"[w[i - 1]] for i in (9, 11, 12))] == answers[h]
    print("Four pooled preparations, twelve one-unit questions and one joint readout")


def lower(answers, rev):
    # Any zero-error first choice is fixed on the identical untouched words.
    for j in range(1, 13):
        a, b = {7: (5628, 5873), 8: (3142, 5638)}.get(j, (3142, 5628))
        assert answers[a] != answers[b]
        x = run(a, (j,), rev)[B]
        assert x == run(b, (j,), rev)[B] and len(x) == 13
        exceptions = [
            k for k in range(j, 14) if run(a, (j, k), rev)[B] != run(b, (j, k), rev)[B]
        ]
        assert exceptions == ([6] if j in (2, 3) else [])
        if exceptions:
            c, d = (5636, 6114) if j == 2 else (5873, 6114)
            assert answers[c] != answers[d]
            for site in (a, b, c, d):
                single = run(site, (j,), rev)[B]
                assert single[:6] == x[:6]
                assert run(site, (j, 6), rev)[B][:6] == x[:6]
            assert run(c, (j, 6), rev)[B] == run(d, (j, 6), rev)[B]


def decode(w):
    return READ["".join("012abc"[w[i - 1]] for i in (11, 13, 18))]


def experiment():
    paths = W["R"]["selection"](links, hand, book, sink)
    q = W["N"]["filtered"](paths)
    assert len(q) == 28
    original = data("relay_pair.json.gz", W["R"]["DIGEST"])
    paid = data("paid_return.json.gz", W["DIGEST"])
    assert len(original) == len(paid) == 2
    for priority, (unpaid, (rev, trials)) in enumerate(
        zip(original, paid, strict=True)
    ):
        assert priority == rev
        old = {
            h: {u: (bytes(x % 8 for x in bytes.fromhex(t)), a) for u, t, a in row}
            for h, row in unpaid
        }
        pool = [h for h in q if all(old[h][v] == old[5873][v] for v in (5170, B))]
        # Check the unstripped signed bytes as well, including each mask.
        for h, row in unpaid:
            if h in pool:
                for u, t, _ in row:
                    if u in (5170, B):
                        assert all(x // 8 == 31 for x in bytes.fromhex(t))
        panel = {}
        for h, j, n, _, suffix in trials:
            if h in pool and n == 1:
                raw = bytes.fromhex(dict(suffix)[B])
                assert all(x // 8 == 31 for x in raw)
                panel[h, j] = bytes(
                    (x % 8 if x % 8 < 3 or not rev else 8 - x % 8) for x in raw
                )
        if rev:
            for h in pool:
                for v in (5170, B):
                    t, a = old[h][v]
                    old[h][v] = bytes((x if x < 3 else 8 - x) for x in t), a
        eleven = [h for h in pool if len(panel[h, 2]) == 13]
        assert len(pool) == 19 and len(eleven) == 11
        answers = {}
        for h in eleven:
            p = q[h]
            early = 3502 in p or 5162 in W["N"]["pay"](p, 4937)[:2]
            late = W["N"]["order"](p) == W["N"]["X"]
            answers[h] = str(int(early)) + str(int(late))
            check(panel, h, answers, rev, old)
        assert [answers[h] for h in FOUR] == ["00", "01", "10", "11"]
        assert len({tuple(sorted(Counter(panel[h, 2]).items())) for h in eleven}) == 1
        assert len({panel[h, 2] for h in eleven}) == 2
        assert len({panel[h, 4] for h in eleven}) == 2
        for j in (2, 4):
            for h in eleven:
                for k in eleven:
                    assert (panel[h, j] == panel[k, j]) == (
                        answers[h][j // 2 - 1] == answers[k][j // 2 - 1]
                    )
        restricted(answers, rev)
        lower(answers, rev)
        for h in eleven:
            w = run(h, JOINT, rev)[B]
            assert len(w) == 23 and decode(w) == answers[h]
        assert run(3323, JOINT, rev)[B] == run(3142, JOINT, rev)[B]
        assert panel[3323, 2][7] != panel[3142, 2][7]
        print(
            "Reverse priority",
            rev,
            "11 matched releases",
            Counter(answers.values()),
            "two excluded, three suffice",
        )
    return eleven


def schedules(eleven):
    return [(h, JOINT) for h in [*eleven, 3323]] + [
        (h, t) for h in eleven for t in [(1, 1), *((j,) for j in range(1, 13))]
    ]


def check_new(eleven):
    raw = decompress((HERE / "contacts.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "96e9c364f3af26bf3bbb7dd40f0da7bc1896261a7c12aabadc0504375b01b2e8"
    )
    for rev, rows in zip((False, True), json.loads(raw), strict=True):
        for (h, times), (site, when, w) in zip(schedules(eleven), rows, strict=True):
            assert (h, times) == (site, tuple(when))
            assert bytes.fromhex(w) == encoded(h, times, rev)
    return raw


def encoded(h, times, rev):
    word = run(h, times, rev)[B]
    return bytes(248 + (8 - x if rev and x >= 3 else x) for x in word)


def native(eleven):
    """New acquisitions, optional. Compare each signed posting at B."""
    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    receipts = []
    initial_load = {732: 8192, 2124: 8192}
    for rev in (False, True):
        opening = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        for back in (False, True):
            base = reserve(Settlement(opening).advance(reverse=back), initial_load)
            advance_reserved(base, initial_load, reverse=back)
            assert base.settled and base.credit[B] == 329
            start = len(base.words(B))
            jobs = schedules(eleven)
            rows = []
            for h, times in jobs:
                lab = reserve(base, [h] + [B] * len(times))
                advance_reserved(lab, [h], limit=0, reverse=back)
                for k, n in Counter(times).items():
                    while lab.credit[B] + lab.debit[B] < start + k:
                        assert not lab.settled
                        advance_reserved(lab, limit=1, reverse=back)
                    assert lab.credit[B] + lab.debit[B] == start + k
                    advance_reserved(lab, [B] * n, limit=0, reverse=back)
                advance_reserved(lab, reverse=back)
                assert lab.settled and not lab.remaining
                raw = lab.words(B)[start:].tobytes()
                assert raw == encoded(h, times, rev)
                rows.append([h, times, raw.hex()])
            if back:
                assert receipts[-1] == rows
            else:
                receipts.append(rows)
            print(
                "Native priority, traversal", rev, back, len(jobs), "agree", flush=True
            )

    return json.dumps(receipts, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions. Use --native for the simulator or --record to create a missing archive."
        )
    chosen = experiment()
    if sys.argv[1:] == ["--record"]:
        raw = native(chosen)
        with (HERE / "contacts.json.gz").open("xb") as stream:
            stream.write(compress(raw, mtime=0))
        print(sha256(raw).hexdigest())
    else:
        archived = check_new(chosen)
        if sys.argv[1:]:
            assert archived == native(chosen)

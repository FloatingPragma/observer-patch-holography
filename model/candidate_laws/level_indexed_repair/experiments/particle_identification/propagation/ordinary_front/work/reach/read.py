"""Replay complete journals, half-service digests and independent work assays (stdlib)."""

from collections import Counter, deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from struct import iter_unpack
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
LOW = bytes(i & 7 for i in range(256))


def chart(sources):
    profile = run_path(str(PI / "families/face_returns/bounded_charge/profile.py"))
    patch = profile["PATCH"]
    assert sha256(patch.read_bytes()).hexdigest() == profile["DIGEST"]
    with ZipFile(patch) as z:
        raw = profile["array_bytes"](z, "homes", "<U123", (3226,)).decode("utf-32le")
        names = [int(raw[i : i + 123].rstrip("\0")) for i in range(0, len(raw), 123)]
        triangle = tuple(
            iter_unpack("<iii", profile["array_bytes"](z, "near", "<i4", (3227, 3)))
        )
    sink = 2 * len(names)
    protected = {0, triangle[0][1], *(s // 2 for s in sources)}
    live = [v // 2 % 257 != 139 or v // 2 in protected for v in range(sink)]
    out = [
        tuple(
            2 * h + 1 - v % 2 if h < len(names) and live[2 * h] else sink
            for h in triangle[v // 2]
        )
        for v in range(sink)
    ]
    incoming = [sorted(u for u in row if u < sink) for row in out]
    sends = [
        [
            (v, 1 << incoming[v].index(u)) if v < sink and live[u] else (sink, 0)
            for v in row
        ]
        for u, row in enumerate(out)
    ]
    names = [str(2 * h + r) for h in names for r in (0, 1)] + [None]
    return names, live, sends, incoming


def distances(s, sends):
    dist = {s: 0}
    todo = deque([s])
    while todo:
        u = todo.popleft()
        for v, k in sends[u]:
            if k and v not in dist:
                dist[v] = dist[u] + 1
                todo.append(v)
    return dist


class Run:
    def __init__(self, count, hands, sources, live, sends, incoming, archive):
        self.record = archive
        self.funds = [4 * int(b) for b in live] + [0]
        self.funds[sources[1]] = count
        n = len(live)
        self.books = [bytearray() for _ in range(n)]
        self.hand = bytearray(hands)
        self.marks = bytearray(n)
        for i, s in enumerate(sources):
            self.marks[s] = 1 << i
        self.credit = [0] * n
        self.send = sends
        self.incoming = incoming
        self.digest = sha256()
        self.first = [0] * n
        self.first_credit = [0] * n
        self.first[sources[1]] = -1
        self.payments = 0
        self.did_pay = False

    def step(self, t):
        n = len(self.books)
        incoming = bytearray(n + 1)
        counts = bytearray(n // 2)
        books = self.books
        hand = self.hand
        funds = self.funds
        marks = self.marks
        send = self.send
        for u in range((t - 1) % 2, n, 2):
            available = funds[u] - 1
            if available <= 0:
                continue
            count = min(3, available)
            counts[u // 2] = count
            funds[u] -= count
            k = hand[u]
            receivers = send[u]
            page = books[u]
            tag = marks[u] << 3
            for _ in range(count):
                page.append(tag + k)
                v, slot = receivers[k]
                incoming[v] |= slot
                funds[v] += 1
                k = (k + 1) % 3
            hand[u] = k
        credit = self.credit
        payers = self.incoming
        for v in range(t % 2, n, 2):
            slots = incoming[v]
            if not slots:
                continue
            for k, u in enumerate(payers[v]):
                if slots & (1 << k):
                    tag = marks[u]
                    books[v].append((tag << 3) + 3 + k)
                    credit[v] += 1
                    marks[v] |= tag
                    if self.first[v] == 0 and tag & 2:
                        self.first[v] = t
                        self.first_credit[v] = credit[v]
        self.digest.update(counts)
        count = sum(counts)
        self.payments += count
        self.did_pay = bool(count)
        return incoming

    def check_cut(self, row, names):
        u = row["station"]
        c = self.credit[u]
        d = len(self.books[u]) - c
        assert [c, d] == [row["credit"], row["issue"]]
        k = self.hand[u]
        expected = []
        for i in range(max(0, self.funds[u] - 1)):
            v, slot = self.send[u][k]
            x = (self.marks[u] << 3) + k
            if slot:
                r = slot.bit_length() - 1
                ci = self.credit[v] + 1 + sum(a[1] == names[v] for a in expected)
                y = (self.marks[u] << 3) + 3 + r
            else:
                y = ci = None
            expected.append([names[u], names[v], x, y, d + i + 1, ci])
            k = (k + 1) % 3
        assert row["price"] == expected

    def finish(self):
        archive = self.record
        assert self.digest.hexdigest() == archive["halfService"]
        assert sha256(b"".join(self.books)).hexdigest() == archive["finalTape"]
        assert self.payments == archive["payments"]
        for u, raw in archive["raw"].items():
            assert raw == self.books[int(u)].hex()


def verify():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    previous = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    sources = archive["sources"]
    names, live, sends, inc = chart(sources)
    n = len(live)
    s = sources[1]
    assert [names[u] for u in sources] == previous["sources"]
    active = [i for i, b in enumerate(live) if b]
    dist = distances(s, sends)
    assert len(dist) == len(active) == 6426
    hands = bytes.fromhex(archive["initialHands"])
    cold, hot = runs = [
        Run(v, hands, sources, live, sends, inc, archive["arms"][str(v)])
        for v in (0, 4)
    ]
    gates = [{v["at"]: v for v in run.record["cuts"].values()} for run in runs]
    first = [0] * n
    first_work = [0] * n
    step = 0
    quiet = 0
    assert cold.record["steps"] == hot.record["steps"]
    for t in range(1, hot.record["steps"] + 1):
        a, b = [run.step(t) for run in runs]
        quiet = 0 if cold.did_pay or hot.did_pay else quiet + 1
        assert quiet < 2 or t == hot.record["steps"]
        for i in range(t % 2, n, 2):
            if a[i] != b[i] and first[i] == 0:
                first[i] = t
            if first_work[i] == 0 and max(0, hot.funds[i] - 1) != max(
                0, cold.funds[i] - 1
            ):
                first_work[i] = t
        for run, chosen in zip(runs, gates, strict=True):
            if t in chosen:
                run.check_cut(chosen[t], names)
        step = t
    assert quiet == 2 and step == 4896
    for run in runs:
        run.finish()
    report = [i for i in active if i != s]
    assert all(hot.first[i] >= dist[i] and cold.first[i] >= dist[i] + 2 for i in report)
    assert all(first[i] == 0 or first[i] >= dist[i] + 2 for i in report if dist[i] >= 2)
    groups = Counter(
        (
            hot.first[i] == dist[i],
            0 < first[i] <= hot.first[i],
            0 < first_work[i] <= hot.first[i],
        )
        for i in report
    )
    assert groups == {
        (True, False, False): 5566,
        (True, True, True): 3,
        (False, False, False): 856,
    }
    assert all((first[i] == first_work[i]) for i in report)
    changed = [
        i for i in active if hot.books[i].translate(LOW) != cold.books[i].translate(LOW)
    ]
    final_extra = [i for i in active if hot.credit[i] != cold.credit[i]]
    assert all(hot.credit[i] > cold.credit[i] for i in final_extra)
    assert (len(changed), max(dist[i] for i in changed)) == (2732, 92)
    assert (len(final_extra), max(dist[i] for i in final_extra)) == (160, 32)
    assert hot.credit[1956] == cold.credit[1956] + 1
    for k in ("A", "J", "B"):
        i = names.index(previous["sites"][k])
        assert first[i] == 0 and i not in changed and first_work[i] == 0
    assert min(first[i] for i in report if dist[i] >= 2 and first[i]) == 66
    assert (dist[4860], hot.first[4860], first[4860]) == (2, 2, 66)
    assert (dist[1956], hot.first[1956], first[1956]) == (32, 32, 680)
    assert dist[5066] == 92 and names[4845] and inc[5066].index(4845) == 1
    for run in runs:
        gate = run.record["cuts"]["pilot"]
        end = gate["credit"] + gate["issue"]
        prefix = run.books[5066][:end].translate(LOW)
        assert gate["credit"] == 658 and prefix[-1] == 4 and prefix.count(4) == 244
        sending = run.books[4845]
        door = next(k for k, (v, _) in enumerate(sends[4845]) if v == 5066)
        payer = [w for w in sending if (w & 7) == door]
        assert payer[243] >> 3 == run.books[5066][end - 1] >> 3
        tasks = gate["price"]
        assert [row[1] for row in tasks] == (
            [names[4845]] if run is cold else [names[5295], names[4845]]
        )
        assert bytes(row[2] for row in tasks) == run.books[5066][end : end + len(tasks)]
        for _, payee, _, receipt, _, ordinal in tasks:
            peer = run.books[names.index(payee)]
            assert [w for w in peer if w & 7 >= 3][ordinal - 1] == receipt
    print(
        "Source bit at shortest distance: 5,569/6,425. Only three immediate neighbours have a source-dependent receipt or work difference by the first mark. A/J/B unchanged mechanically through settlement."
    )
    print(
        "Distinct physical mechanical books: 2,732 to distance 92. Terminal credit totals differ at 160 stations to distance 32. First beyond neighbours at distance 2, service 66."
    )
    for u in (4860, 1956, 5066):
        print(
            "Register",
            u,
            "distance",
            dist[u],
            "bit service/credit",
            hot.first[u],
            hot.first_credit[u],
            "first changed intake",
            first[u],
        )
    for run in runs:
        gate = run.record["cuts"]["pilot"]
        print(
            "Source stock",
            0 if run is cold else 4,
            "pilot gate (cut, credit, issues, price)",
            (gate["at"], gate["credit"], gate["issue"], len(gate["price"])),
            "settled counts at 1956",
            run.credit[1956],
        )
    changed_at_cut = [i for i in report if first[i]]
    assert (len(changed_at_cut), max(dist[i] for i in changed_at_cut)) == (5001, 97)
    print(
        "Distinct intake schedules",
        len(changed_at_cut),
        "maximum distance",
        max(dist[i] for i in changed_at_cut),
    )
    return groups


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()

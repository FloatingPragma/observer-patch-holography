"""Read the phase at 8 from paired local payments, then check the drive and peers."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from math import comb, cos, log, pi, sqrt
from pathlib import Path
from runpy import run_path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
LOCAL = run_path(str(HERE.parent / "check.py"))
REPLAY = run_path(str(HERE.parents[1] / "check.py"))
SHA = "42146ef6d69c7d4c8fe287098d09e284a2367b5ddd245fe5bb6f94b72a99cf3b"


def dial(bits, warm, lengths):
    # The appointment, gap lengths and intake numbers are public. No grant
    # decision, hidden opening or remote record enters this decoder.
    reports = []
    pos = warm
    for gap in (0, *lengths):
        pos += gap
        hits = bits[pos + 1 : pos + 80 : 2]
        assert len(hits) == 40 and sum(hits) == 1
        reports.append((-19 * hits.index(1)) % 40)
        pos += 80
    assert pos == len(bits)
    return reports


def spectrum(samples):
    # Count shifts modulo 40. Translation by one is chosen positive.
    hist = Counter()
    for k in range(81):
        hist[k % 40] += comb(80, k)
    assert sum(hist.values()) == 2**80
    assert all(hist[k] == hist[-k % 40] for k in range(40))
    estimates = []
    for k in (1, 2):
        target = cos(pi * k / 40) ** 80
        assert (
            abs(
                sum(n * cos(2 * pi * k * j / 40) for j, n in hist.items()) / 2**80
                - target
            )
            < 1e-14
        )
        rates = [mean(cos(2 * pi * k * j / 40) for j in row) for row in samples]
        estimates.append(
            (mean(rates), stdev(rates) / sqrt(len(rates)), target, -log(target))
        )
    return estimates


def path(words, row, mark):
    # Navigation uses only the recorded local orders and matching ordinals.
    data = dict(zip(row["sites"], map(bytes.fromhex, words), strict=True))

    def edge(u, v):
        i, j = [row["sites"].index(s) for s in (u, v)]
        send = row["doors"][i].index(v)
        receive = row["incoming"][j].index(u) + 3
        a = [k for k, x in enumerate(data[u]) if x == send]
        b = [k for k, x in enumerate(data[v]) if x == receive]
        assert len(a) == len(b)
        return list(zip(a, b, strict=True))

    codes = data[8]
    sponsor = [j for _, j in edge(19, 8)]
    begin = sponsor[mark - 1]
    while begin > 0 and codes[begin - 1] >= 3:
        begin -= 1
    end = begin
    while codes[end] >= 3:
        end += 1
    ((issue, receipt),) = [p for p in edge(3, 8) if begin <= p[1] < end]
    assert any(i == end for i, _ in edge(8, 3))
    to3 = max((pair for pair in edge(10, 3) if pair[1] < issue), key=lambda p: p[1])
    to10 = max((pair for pair in edge(23, 10) if pair[1] < to3[0]), key=lambda p: p[1])
    return tuple((x + 1, y + 1) for x, y in (to10, to3, (issue, receipt)))


def predicted(initial, gap):
    # Predict the full 160-mark follow-up from the first dial alone.
    phase = initial
    prior = 0
    clicks = bytearray()
    for g in gap + LAB["PROBE"]:
        clicks.append(prior and (phase - 30) % 40 == 0)
        phase = (phase + 29 + g) % 40
        prior = g
    return bytes(clicks)


def verify(audit=False):
    raw = decompress(LAB["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == SHA
    runs = json.loads(raw)
    settings = [REPLAY["setup"](priority) for priority in (False, True)]
    fair = []
    tour = []
    control = {}
    seen = Counter()
    shared = [0, 0]
    peer = run_path(str(HERE.parent / "peer.py"))
    for (name, priority, warm, words), program in zip(
        runs, LAB["programs"](), strict=True
    ):
        tag, rev, start, gaps = program
        assert (name, priority, warm) == (tag, rev, start)
        row = settings[priority]
        lengths = tuple(map(len, gaps))
        length = warm + 80 * (1 + len(gaps)) + sum(lengths)
        bits = LOCAL["clicks"](words[1], row, length)
        local, marks = peer["source"](words[1], row, length)
        remote = peer["peer"](words[6], row)
        assert local == remote and sum(local) == sum(bits)
        shared[0] += len(marks)
        shared[1] += sum(local)
        d = dial(bits, warm, lengths)
        changes = [(b - a) % 40 for a, b in zip(d, d[1:])]
        seen[name] += len(d)
        if name == "motion":
            for offset, delta in enumerate((1, 0, -1, 0, 1, -1, 1)):
                assert changes[offset::7] == [delta % 40] * 40
                assert set(d[:-1][offset::7]) == set(range(40))
            tour.append(d)
        elif name == "fair":
            fair.append(changes)
        else:
            assert changes == [int(name != "blank")]
            follow = bits[warm + 80 :]
            assert follow == predicted(d[0], gaps[0])
            control[warm, name] = follow, d
            if warm == 87 and name == "blank":
                baseline = list(map(bytes.fromhex, words))
            if warm == 87 and name == "early":
                assert follow[1] == 1 and not control[warm, "blank"][0][1]
                assert path(words, row, 169) == ((117, 117), (118, 193), (194, 465))
                # Check the earliest signed differences and actual receipt marks.
                for site, where, tick in (
                    (23, 117, 38),
                    (10, 117, 59),
                    (3, 193, 97),
                    (8, 465, 233),
                ):
                    k = row["sites"].index(site)
                    new = bytes.fromhex(words[k])
                    old = baseline[k]
                    assert (
                        new[: where - 1] == old[: where - 1]
                        and new[where - 1] != old[where - 1]
                    )
                    assert sum(a >= 3 for a in new[:where]) == tick
                assert 116 - 38 == 38 + sum(LAB["PROBE"])
        # Only now inspect the laboratory inputs.
        assert changes == [(29 * len(g) + sum(g)) % 40 for g in gaps]
        seq = LAB["grants"](warm, gaps)
        assert bits[65:] == LOCAL["forecast"](seq)
        if audit:
            books = REPLAY["model"](row, row["first"], seq, 3 * length + 3)
            assert [b.hex() for b in books] == words
    assert tour[0] == tour[1] and len(fair) == 40
    assert len(set(r[0] for r in tour)) == 1
    assert sum(seen.values()) == 2122 and shared == [150114, 3437]
    delays = {}
    for name, skip in (("early", 0), ("late", 79)):
        data = []
        for warm in range(64, 104):
            plain, d = control[warm, "blank"]
            bits, e = control[warm, name]
            assert d[0] == e[0]
            first = next(
                i for i, (a, b) in enumerate(zip(plain, bits, strict=True)) if a != b
            )
            assert first > skip
            data.append(first - skip)
        delays[name] = data
    return tour[0], seen, spectrum(fair), delays, shared


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tour, counts, estimates, delays, shared = verify(True)
    print("3 and 8", shared)
    print(tour[:9], counts)
    print(estimates)
    for name, data in delays.items():
        print(name, Counter(data))

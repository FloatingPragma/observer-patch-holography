"""Independent readers for 19's prices and 8's held phase."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SCAN = HERE.parent
L = run_path(str(SCAN / "check.py"))
LAB = L["LAB"]
PROBES = (bytes([1, 1, 1, 0]), bytes([0, 1, 1, 1]))


def payments(word):
    # 19 is fully funded. Count its own three outgoing payments each time.
    i = 0
    returns = bytearray()
    while i < len(word):
        assert word[i : i + 3] == bytes((0, 1, 2))
        i += 3
        returned = i < len(word) and word[i] >= 3
        returns.append(returned)
        i += returned
    return bytes(returns)


def key(x):
    # Twenty marks up to the end of the scan. The first can be dropped.
    y = x + 1
    first = int(1 <= y <= 9)
    rows = bytearray((first, 1 - first)) * 10
    if y == 20:
        return bytes(rows[1:])
    j = 2 * (y % 10)
    if first:
        rows[j] = 0
        for i in range(j + 1, 20):
            rows[i] = 1 - rows[i]
    else:
        rows[j + 1] = 0
        for i in range(j + 2, 20):
            rows[i] = 1 - rows[i]
    return bytes(rows[1:])


TABLE = {key(x): x for x in range(20)}
assert len(TABLE) == 20


def residue(bits):
    return TABLE[bits[-19:]]


def theorem():
    panel = L["REPLAY"]
    row = panel["setup"](False)
    ev = run_path(str(SCAN.parents[1] / "stationary.py"))
    step = ev["step"]
    _, offset = ev["READ"]["normalize"](row)
    start = tuple(
        (v - a) % 3 for v, a in zip(row["first"][1:], offset[1:], strict=True)
    ) + (0, 0, 0)

    def push(classes):
        result = {}
        for s, d in classes.items():
            for g in (0, 1):
                t = step(s, g)[0]
                target = (d + 29 + g) % 40
                assert result.setdefault(t, target) == target
        return result

    def move(s, seq):
        reply = bytearray()
        for g in seq:
            t = step(s, g)[0]
            # Sponsor is door 2 at 8 in normalized coordinates. Every
            # intake spends one, two or three, so a wrap counts its reply.
            reply.append(t[0] <= s[0])
            s = t
        return s, bytes(reply)

    h = (0, 18, 7, 3, 2, 3, 7, 0)
    ports = ev["PORTS"]
    assert ports[1][2] == 0
    assert all(
        3 * h[i] - sum(h[j] for j in ports[i]) == 40 * (i == 1) for i in range(1, 7)
    )

    def account(s):
        due = 7 * s[6] + 2 * s[7] + 7 * s[8]
        return due + sum(h[i] - h[k] for i in range(1, 7) for k in ports[i][: s[i - 1]])

    before = {start: 37}
    for _ in range(64):
        before = push(before)
    assert len(before) == 91 and before == push(before)
    ends = {}
    for s, d in before.items():
        for g in (0, 1):
            t, bit = move(s, [g])
            assert account(t) - account(s) == 18 + 2 * g - 40 * bit[0]
        t, replies = move(s, LAB["PROBE"])
        assert ends.setdefault(d, t) == t
        assert residue(replies) == d % 20
        assert account(t) == 6 + 2 * ((d + 1) % 20)
    assert len(ends) == 40
    words = {}
    for d, s in ends.items():
        t, w = move(s, LAB["PROBE"])
        assert s == t and sum(w) == 38
        assert words.setdefault(d % 20, w) == w
        wait = (-9 * d) % 20
        a, b = [move(s, bytes(wait) + probe) for probe in PROBES]
        bit = sum(a[1]) - sum(b[1])
        assert bit in (0, 1) and (20 * bit - 29 * wait) % 40 == d
        # The earlier difference has been paid back by the next intake.
        assert sum(a[1][:-1]) == sum(b[1][:-1])
        c, e = [move(z[0], LAB["PROBE"]) for z in (a, b)]
        assert bit + c[1][0] == e[1][0]
        assert c[0] == e[0] and bit + sum(c[1]) == sum(e[1])
    assert len(set(words.values())) == 20
    assert len({w[-18:] for w in words.values()}) < 20


def archive():
    raw = decompress(LAB["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == L["SHA"]
    data = json.loads(raw)
    totals = Counter()
    controls = {}
    for (name, priority, warm, books), program in zip(
        data, LAB["programs"](), strict=True
    ):
        tag, rev, start, gaps = program
        assert (name, priority, warm) == (tag, rev, start)
        row = L["REPLAY"]["setup"](priority)
        lengths = list(map(len, gaps))
        b = payments(bytes.fromhex(books[0]))
        pos = warm + 80
        first = residue(b[:pos])
        x = (first + 1) % 20
        readings = [first]
        results = []
        for n in lengths:
            end = pos + n + 80
            p = residue(b[:end])
            readings.append(p)
            y = (p + 1) % 20
            returns = sum(b[pos:end])
            results.append(20 * (returns - 38) - 9 * n + y - x)
            x, pos = y, end
        assert pos == len(b)
        # Only now inspect the withheld grant counts and 8's book.
        assert results == list(map(sum, gaps))
        bits = L["LOCAL"]["clicks"](books[1], row, pos)
        d = L["dial"](bits, warm, lengths)
        assert readings == [v % 20 for v in d]
        totals[name] += len(results)
        if name == "blank":
            controls[warm] = books
    assert sum(totals.values()) == 1960 and totals["fair"] == 1280
    print("Gaps with exact hidden totals", totals)
    return controls


def trial_bill(bill, row, jobs, bits):
    slot = row["incoming"][1].index(19) + 3
    assert bill["jobs"] == {
        "19": (bytes((0, 1, 2)) * (jobs // 3)).hex(),
        "8": (bytes((slot,)) * (jobs // 3)).hex(),
    }
    assert bill["price"] == 3 * len(bits) - sum(bits)
    return bill["price"]


def verify():
    theorem()
    controls = archive()
    raw = decompress((HERE / "jobs.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "4faff66b6091f45efa278b5e1515b12eb3b606101e101376d7699ee0941823ce"
    )
    records = json.loads(raw)
    assert len(records) == 80
    summary = []
    for k, pair in enumerate(records):
        warm = 64 + k % 40
        priority = k >= 40
        initial = warm + 80
        row = L["REPLAY"]["setup"](priority)
        jobs = 3 * (warm + 240) + 3
        profiles, prices, after = [], [], []
        for arm in pair:
            b = payments(bytes.fromhex(arm["words"][0]))
            p = residue(b[:initial])
            wait = (-9 * p) % 20
            cut = initial + wait + 4
            assert len(b) == cut + 80
            profiles.append(p)
            prices.append(trial_bill(arm["first"], row, jobs, b[:cut]))
            after.append(trial_bill(arm["last"], row, jobs, b))
        assert len(profiles) == 2 and profiles[0] == profiles[1]
        bit = prices[1] - prices[0]
        assert bit in (0, 1) and after[0] == after[1]
        d = (20 * bit - 29 * wait) % 40
        pending = (20 * bit - 1) % 40
        for arm, probe in zip(pair, PROBES, strict=True):
            words = arm["words"]
            seq = LAB["grants"](warm, [bytes(wait) + probe])
            local = L["LOCAL"]["clicks"](words[1], row, len(seq))
            assert L["dial"](local, warm, [wait + 4]) == [d, pending]
            replay = L["REPLAY"]["model"](row, row["first"], seq, jobs)
            assert [b.hex() for b in replay] == words
            if not priority:
                # Same seven prefixes as the older blank arm.
                old = L["REPLAY"]["model"](row, row["first"], seq[:initial], jobs)
                assert all(
                    w.startswith(prefix.hex()) and c.startswith(prefix.hex())
                    for w, c, prefix in zip(words, controls[warm], old, strict=True)
                )
        summary.append((warm, d, wait, bit, prices, after[0]))
    assert summary[:40] == summary[40:]
    assert {x[1] for x in summary} == set(range(40))
    print("Predicted both readings in", 2 * len(summary), "arms")
    return summary[:40]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify()[:4])

"""P gets no source label. Independently replay the signals and each paid job."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BEAT = run_path(str(HERE.parent / "check.py"))
DIGEST = "404d98341d0ffdad8649cf22a52d69571b39b011ab36fc621faae15ef84c636b"
SITES = {
    (0, 0): "blank",
    (1, 0): "C1",
    (3, 0): "C2",
    (8, 0): "C3",
    (0, 1): "D1",
    (0, 3): "D2",
}
P, H = 0, 1


def locate(early, late):
    """Only two lists of differences and the separation of their starts."""
    (old,) = BEAT["split"](early)
    (new,) = BEAT["split"](late)
    lead = []
    for before, after in zip(old, new, strict=True):
        period = len(before)
        (jump,) = [
            k
            for k in range(period)
            if all(before[(96 + k + i) % period] == v for i, v in enumerate(after))
        ]
        lead.append(jump)
    return tuple(lead), old


def whole(before, lead, mark):
    """How much credit remains at receipt 112 after accounting for the lead?"""
    expected = 112
    for word, jump in zip(before, lead, strict=True):
        n = len(word)
        expected += sum(word[(j - 16) % n] for j in range(1, 112 + jump))
        expected -= sum(word) * jump // n
    return mark - expected


def predict(j, lead):
    # H issues 3j payments, taking j back from P and the cleared arm incomes.
    bill = 2 + 2 * j
    for n, k, advance in ((21, 8, lead[0]), (8, 3, lead[1])):
        bill -= (k * j + (k * advance) % n + n - 1) // n
    return bill


def assay(stock, hand, send, take, record, jobs):
    """Both buyers are held. No test dose. Then H pays against blocked replies."""
    stock, hand = stock.copy(), hand.copy()
    posted = defaultdict(bytearray)

    def issue(u):
        assert stock[u] > 1
        d = hand[u]
        v = send[u][d]
        hand[u] = (d + 1) % 3
        stock[u] -= 1
        stock[v] += 1
        posted[u].append(d)
        if v != 11:
            posted[v].append(3 + take[v].index(u))

    def match(want):
        assert {str(i): w.hex() for i, w in posted.items()} == want
        posted.clear()

    while any(z > 1 for z in stock[6:11]):
        for u in range(6, 11):
            if stock[u] > 1:
                issue(u)
    assert stock[6:11] == [1] * 5
    arrivals = Counter(take[H][k - 3] for k in posted.get(H, ()))
    assert set(arrivals) <= {6, 8} and all(n == 1 for n in arrivals.values())
    match(record[0])
    fresh = 0
    for _ in range(1026):
        if stock[H] == 1:
            fresh += 1
            stock[H] += 1
        issue(H)
    match(jobs)
    assert fresh == record[1] and stock[H] == 1


def income(send):
    """Isolated near inputs, with H and the drains absorbing."""
    for branch, n, k in (((6, 7, 10), 21, 8), ((8, 9), 8, 3)):
        home = {
            u: send[u].index(v) for u, v in zip(branch, (H, *branch[:-1]), strict=True)
        }
        hand = home.copy()
        returns = 0
        for j in range(1, n + 1):
            u = branch[0]
            while u not in (H, 11):
                v = send[u][hand[u]]
                hand[u] = (hand[u] + 1) % 3
                u = v
            returns += int(u == H)
            assert returns == (k * j + n - 1) // n
        assert hand == home


def replay(lab, row, jobs, site, dose):
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in q] for q in lab["near"]]
    take = [[ids.index(v) for v in q if v >= 0] for q in lab["priority"]]
    income(send)
    hand = lab["hand"][:]
    stock = lab["stock"] + [0]
    credit = [0] * 11
    tape = [bytearray() for _ in send]
    known = [[0, 0] for _ in send]
    stamped = [[], []]
    step = visits = 0
    assert len(row["bills"]) == 21
    while stock[-1] < 2048 + dose:
        lane = step % 2
        paid = set()
        for u in range(11):
            if ids[u] % 2 != lane:
                continue
            for _ in range(min(stock[u] - 1, 3)):
                d = hand[u]
                v = send[u][d]
                tape[u].append(d)
                hand[u] = (d + 1) % 3
                stock[u] -= 1
                stock[v] += 1
                paid.add((u, v))
        for v in range(11):
            for k, u in enumerate(take[v]):
                if (u, v) in paid:
                    tape[v].append(3 + k)
                    credit[v] += 1
                    for i in (0, 1):
                        known[v][i] = max(known[v][i], known[u][i])
                    if v in (P, H):
                        known[v][v] = credit[v]
                        stamped[v].append(known[v][1 - v])
        if (H, P) in paid:
            visits += 1
            if visits <= 189:
                assert len(tape[H]) - credit[H] == 3 * visits
            if visits == 64:
                stock[site] += dose
            if 169 <= visits <= 189:
                assay(stock, hand, send, take, row["bills"][visits - 169], jobs)
        step += 1
        assert step < 5000
    assert visits >= 189 and stock == [1] * 11 + [2048 + dose]
    assert row["words"] == [w.hex() for w in tape] and row["front"] == stamped


def differences(r, start):
    return tuple(r[j + 1] - r[j] - 1 for j in range(start, start + 27))


def audit(lab, report):
    assert lab["ids"] == report["ids"]
    rows = report["rows"]
    assert set(rows) == set(SITES.values()) | {"threeNear", "threeFar"}
    for key in ("words", "front"):
        assert lab[key] == rows["blank"][key]
    by_name = {}
    baseline, _ = BEAT["buyer"](lab, rows["blank"], P)
    origins = {differences(baseline, i) for i in range(1, 169)}
    assert len(origins) == 168
    for name, row in rows.items():
        r, _ = BEAT["buyer"](lab, row, P)
        lead, old = locate(differences(r, 16), differences(r, 112))
        expected = tuple(predict(j, lead) for j in range(169, 190))
        # A single anonymous post-pulse strip is also possible with no grant.
        assert differences(r, 112) in origins
        _, signals = BEAT["buyer"](lab, row, H)
        for before, k, actual in zip(old, lead, signals, strict=True):
            assert (
                tuple(before[(j - 16 + k) % len(before)] for j in range(139, 307))
                == actual[138:306]
            )
        # A third dose can add a full receipt while preserving both periods.
        carry = whole(old, lead, r[112])
        observed = tuple(v for _, v in row["bills"])
        assert observed == tuple(b - carry for b in expected)
        if name in SITES.values():
            assert SITES[lead] == name and expected == observed and carry == 0
        else:
            assert lead == (3, 0) and carry == int(name == "threeNear")
        by_name[name] = observed
        # Reveal grant labels for validation only.
        site = dict(blank=6, C1=6, C2=7, C3=10, D1=8, D2=9, threeNear=6, threeFar=10)[
            name
        ]
        dose = 0 if name == "blank" else (3 if name.startswith("three") else 1)
        replay(lab, row, report["jobs"], site, dose)
    for key in ("words", "front"):
        assert rows["C2"][key][:2] == rows["threeFar"][key][:2]
    near, _ = BEAT["buyer"](lab, rows["threeNear"], P)
    far, _ = BEAT["buyer"](lab, rows["threeFar"], P)
    assert all(differences(near, j) == differences(far, j) for j in (16, 112))
    assert near[112] == far[112] + 1
    savings = {
        name: tuple(a - b for a, b in zip(by_name["blank"], by_name[name], strict=True))
        for name in SITES.values()
    }
    assert {
        name: sum(w[: 8 if name.startswith("D") else 21]) for name, w in savings.items()
    } == dict(blank=0, C1=8, C2=3, C3=1, D1=3, D2=1)

    assert all(set(bits) <= {0, 1} for bits in savings.values())

    def size(indices):
        return len({tuple(w[k] for k in indices) for w in savings.values()})

    assert max(map(size, combinations(range(21), 3))) < 6
    assert size([1, 4, 7, 20]) == 6
    return by_name


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")

    def read(file, digest):
        raw = decompress(file.read_bytes())
        assert sha256(raw).hexdigest() == digest
        return json.loads(raw)

    labs = read(HERE.parent / "free.json.gz", BEAT["HASH"])
    reports = read(HERE / "bills.json.gz", DIGEST)
    answers = [audit(lab, out) for lab, out in zip(labs, reports, strict=True)]
    assert len(answers) == 16 and all(r == answers[0] for r in answers)
    print(
        "16 layouts, 96 blind calls (blank or one grant), 2016 bills and 672 control bills"
    )
    for name, b in sorted(answers[0].items()):
        print(name, *[b[k] for k in (1, 4, 7, 20)])

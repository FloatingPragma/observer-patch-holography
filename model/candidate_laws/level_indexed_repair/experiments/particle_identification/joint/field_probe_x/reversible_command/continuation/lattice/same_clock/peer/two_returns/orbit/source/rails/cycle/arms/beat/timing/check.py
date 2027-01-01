"""Read P and H first, predict stopped work, then verify every native record."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
BEAT = run_path(str(HERE.parent / "check.py"))
DIGEST = "7a0331b6a42c1c12b3030fcecb247e3811a933afb8fb89d776f159a3910eb0de"
LATER = "97e03db8cda80e4d982999ea5105080a0f31ccc2eb26b91780e39623c257928c"
P, H, NEAR, M, END = 0, 1, 6, 7, 10
PEERS = (1, 2, 4, 7, 9)


def forecast(j, stamp, b, work):
    # C1 next pays H on its third issue. D repeats P's earlier B rhythm.
    assert work in (1, 2) and len(b) == 8
    c = int(work + 1 >= 3)
    next_mark = stamp + 1 + b[(j - 1) % 8] + c
    jobs = 1024 + next_mark - 3 * j
    return c, next_mark, jobs


def compare(lab, panel, n, site):
    def arms(mode):
        return [panel[f"{site}/{late}/{mode}"] for late in (0, 1)]

    for mode in ("blank", "middle", "delay"):
        early, late = arms(mode)
        assert early["words"][:2] == late["words"][:2]
        assert early["1"] == late["1"]
    blank = arms("blank")
    different = [i for i in PEERS if blank[0][str(i)][0] != blank[1][str(i)][0]]
    assert different == ([M] if lab["side"] == 1 else [])
    assert blank[0]["words"][NEAR] != blank[1]["words"][NEAR]
    # Grant labels below are revealed only to score the call.
    early, late = arms("near")
    assert early["words"][P] == late["words"][P]
    _, (a0, b0) = BEAT["buyer"](lab, lab, P, 8)
    order = [lab["ids"].index(u) for u in lab["priority"][P]]
    k = n + 2
    for word, station in ((a0, 2), (b0, 4)):
        k += sum(
            word[i % 8] for i in range(n + 1 + (order.index(station) < order.index(H)))
        )
    # Third comparison. In one orientation D misses the next intake.
    initial, base, rate, final = {
        64: (114, 116, 945, 944),
        85: (151, 153, 919, 918),
        106: (188, 189 + b0[2], 892 + b0[2], 892),
    }[n]
    if n != 106:
        assert k == base

    assert early["1"][0][: k - 1] == late["1"][0][: k - 1]
    assert (early["1"][0][k - 1], late["1"][0][k - 1]) == (base + 1, base)
    results = []
    for index, active in enumerate((early, late)):
        dates, (_, b) = BEAT["buyer"](
            lab, {"words": active["words"], "front": active["1"]}, P
        )
        work = len(bytes.fromhex(blank[index]["work"][0]["6"]))
        first, mark, predicted = forecast(n + 1, dates[n + 1], b[:8], work)
        assert mark == dates[n + 2]
        # P can recover the hidden timing with just its own incoming reports.
        decoded = dates[n + 2] - dates[n + 1] - 1 - b[n % 8]
        assert decoded == first
        assert first == 1 - index
        assert dates[n + 1] == initial and dates[n + 2] == base + first
        # Check against the other observer's separate record and meter.
        _, (c, d) = BEAT["buyer"](
            lab, {"words": active["words"], "front": active["1"]}, H, 570
        )
        assert c[n : n + 2] == (first, 1 - first)
        assert len(bytes.fromhex(blank[index]["work"][0]["6"])) == 1 + first
        now, later = [len(bytes.fromhex(pages["1"])) for pages in active["work"]]
        assert predicted == now == rate + first
        assert later == final
        assert d == (b[:8] * 72)[:570]
        results.append((c, d, dates))
    (c, d, r), (x, y, s) = results
    assert d == y and [i for i in range(570) if c[i] != x[i]] == [n, n + 1]
    assert [i for i, (v, w) in enumerate(zip(r, s, strict=True)) if v != w] == [n + 2]


def stopped(u, stock, hand, send, take):
    # Legal paid prefix when this observer is the only enabled payer.
    posted = defaultdict(bytearray)
    for k in range(stock[u] - 1):
        door = (hand[u] + k) % 3
        posted[u].append(door)
        v = send[u][door]
        if v != 11:
            posted[v].append(3 + take[v].index(u))
    return {str(i): tape.hex() for i, tape in posted.items()}


def replay(lab, row, n, site, late, mode):
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in doors] for doors in lab["near"]]
    take = [[ids.index(v) for v in q if v >= 0] for q in lab["priority"]]
    stock, hand = lab["stock"] + [0], lab["hand"][:]
    words = [bytearray() for _ in send]
    clocks = (P,) + (PEERS if mode == "blank" else (H,))
    known = [[0] * len(clocks) for _ in send]
    histories = {v: [] for v in clocks}
    lanes = [[u for u in range(11) if ids[u] % 2 == side] for side in (0, 1)]
    work = []
    step = j = 0
    while stock[-1] < 2049 + int(mode != "blank"):
        paid = set()
        for u in lanes[step % 2]:
            for _ in range(min(3, stock[u] - 1)):
                v = send[u][hand[u]]
                words[u].append(hand[u])
                hand[u] = (hand[u] + 1) % 3
                paid.add((u, v))
                stock[u] -= 1
                stock[v] += 1
        for v in range(11):
            for slot, u in enumerate(take[v]):
                if (u, v) in paid:
                    words[v].append(3 + slot)
                    known[v] = list(map(max, known[v], known[u]))
                    if v in clocks:
                        known[v][clocks.index(v)] = len(histories[v]) + 1
                        histories[v].append(known[v])
        if (H, P) in paid:
            j += 1
            if j == n + late:
                stock[site] += 1
            if j == n + 1:
                assert (H, NEAR) in paid
                assert [send[NEAR][(hand[NEAR] + k) % 3] for k in range(3)] == (
                    [M, 11, H] if lab["side"] == 1 else [11, M, H]
                )
                if mode == "blank":
                    work.append(stopped(NEAR, stock, hand, send, take))
                if mode in ("near", "middle"):
                    stock[NEAR if mode == "near" else M] += 1
            elif j == n + 2 and mode == "delay":
                stock[NEAR] += 1
        if (P, H) in paid and mode == "near" and j in (n + 1, n + 2):
            work.append(stopped(H, stock, hand, send, take))
        step += 1
        assert step < 5000
    assert stock[:11] == [1] * 11
    assert work == row["work"] and [w.hex() for w in words] == row["words"]
    for i, v in enumerate(clocks[1:], 1):
        assert row[str(v)] == [
            [a[i] for a in histories[P]],
            [a[0] for a in histories[v]],
        ]


def load(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions.")
    source = load(HERE.parent / "free.json.gz", BEAT["HASH"])
    records = load(HERE / "timing.json.gz", DIGEST)
    later = load(HERE / "later.json.gz", LATER)
    assert len(records) == len(later) == 16
    for lab, tests, trial in zip(source, records, later, strict=True):
        for n, panel in zip((64, 85, 106), tests + trial, strict=True):
            assert len(panel) == 16
            for site in (M, END):
                compare(lab, panel, n, site)
                for late in (0, 1):
                    for mode in ("blank", "middle", "delay", "near"):
                        replay(lab, panel[f"{site}/{late}/{mode}"], n, site, late, mode)
    print("96 paired timing tests, 288 controls, 576 stopped job counts")
    print(
        "48 pairs hidden across all five P registrations. H gains one payment for one group."
    )

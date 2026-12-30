"""First deliveries on a loop, dated only by local issue and receipt order."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "loops.py"))
RING = (11, 14, 29, 30, 37, 26, 17, 18)
PATH = RING + RING[:1]
BUYERS = RING[1::2]
ORDERS = ("opposed", "mixed", "reversed")
DOSES = (96, 192, 6480)
FILE = HERE / "order.json.xz"


def neighbours(i, ring=RING):
    """Plus and minus neighbours of the station in slot i."""
    before, after = ring[i - 1], ring[(i + 1) % len(ring)]
    return (after, before) if i % 2 else (before, after)


def load():
    raw = lzma.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "818884058f7834e1d034ec78f60399c261bf6e75f83b3031bdd31d778cd030a9"
    return json.loads(raw)


def edges():
    return {LAB["EDGE"](u, v) for u, v in zip(PATH, PATH[1:])}


def first(sites, order, bits, ring=RING):
    """Match the first issue and receipt in each direction and check local order."""
    buyers = tuple(h for h in ring if h % 2 == 0)
    sent, received, controls = {}, {}, {}
    for i, h in enumerate(ring):
        plus, minus = neighbours(i, ring)
        near, priority, tape = sites[h]
        initial = bits & (1 << buyers.index(h)) if h in buyers else 0
        known = initial
        outgoing, incoming = [], []
        for j, t in enumerate(bytes.fromhex(tape)):
            slot, mark = t % 8, t >> 3
            if slot < 3:
                assert mark == known
                v = near[slot]
                if v in (plus, minus) and v not in outgoing:
                    outgoing.append(v)
                    sent[h, v] = mark
            else:
                assert slot < 6
                v = priority[slot - 3]
                if v in (plus, minus) and v not in incoming:
                    incoming.append(v)
                    received[v, h] = mark
                    # A relay learns the sender's bit. A source learns the other
                    # source's bit by way of their shared relay.
                    source = v if v in buyers else next(u for u in neighbours(ring.index(v), ring) if u != h)
                    bit = 1 << buyers.index(source)
                    assert not (known & bit) and mark & bit == bits & bit
                    controls[v, h] = (bit, j)
                known |= mark
            if len(outgoing) == len(incoming) == 2:
                break
        assert outgoing == ([plus, minus] if order == "reversed" else [minus, plus])
        assert incoming == ([plus, minus] if order == "opposed" else [minus, plus])
    assert len(sent) == 2 * len(ring) and sent == received
    return controls


def switch(trials, order):
    assert len(trials) == 16
    for bits, rows in enumerate(trials):
        sites = dict(enumerate(rows))
        assert set(sites) == set(range(38))
        LAB["FLIGHT"]["tickets"]["network"](sites)
        controls = first(sites, order, bits)
        for h, (near, priority, tape) in sites.items():
            ref = trials[0][h]
            assert ref[:2] == [near, priority]
            assert bytes(t % 8 for t in bytes.fromhex(tape)).hex() == ref[2]
        for (_, h), (bit, j) in controls.items():
            if bits & bit:
                continue
            before, after = [bytes.fromhex(trials[n][h][2]) for n in (bits, bits | bit)]
            assert before[:j] == after[:j] and before[j] ^ after[j] == bit * 8
    return dict(enumerate(trials[15]))


def issues(sites, purchases, q):
    """Read only the eight measured columns. Cross-check each of the 38 stations."""
    ready = LAB["next_slots"](sites)
    d = {}
    for source, rows in zip(RING, purchases[str(q)], strict=True):
        assert len(rows) == 38
        d[source] = []
        for h, (slots, digest) in enumerate(rows):
            assert len(bytes.fromhex(digest)) == 32 and len(slots) == 6 and min(slots) >= 0
            n = sum(slots[:3])
            assert n == sum(slots[3:]) + q * (source == h)
            for k, v in enumerate(sites[h][0]):
                assert slots[k] == n // 3 + ((k - ready[h]) % 3 < n % 3)
                if v in sites:
                    assert slots[k] == rows[v][0][3 + sites[v][1].index(h)]
            if q == 6480:
                assert n % 3 == 0
            d[source].append(n)
    return d


def check():
    rows = load()
    assert set(rows) == set(ORDERS)
    results = {}
    for order, record in rows.items():
        sites = switch(record["trials"], order)
        results[order] = []
        for q in DOSES:
            d = issues(sites, record["purchases"], q)
            w = LAB["prices"](d, edges(), q)
            gap = -LAB["disagreement"](PATH, w)
            assert gap > 0
            if order == "opposed":
                assert LAB["dominates"](PATH, w)
            results[order].append(gap)
            print(order, q, gap)
    assert results["opposed"] == results["mixed"] == [2169082017, 6495607773, 7702407029]
    assert results["reversed"] == [15231957479, 3267401562, 7702407029]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

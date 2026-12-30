"""Match face tickets, construct agreed cuts, and predict the six exterior counts."""

from collections import Counter, defaultdict, deque
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RING = (62832, 62839, 62836, 62795, 62798, 62793)
ANCHOR, CLOCK = 62737, 63112
N = len(RING)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def participants(chart, u, word):
    issue = word % 8 < 3
    port = word % 8 if issue else word % 8 - 3
    assert 0 <= port < 3
    peer = chart[u][int(not issue)][port]
    return (u, peer) if issue else (peer, u)


def matching(chart, books):
    sent, got = defaultdict(list), defaultdict(list)
    for u, pages in books.items():
        for k, w in enumerate(pages):
            edge = participants(chart, u, w)
            (sent if edge[0] == u else got)[edge].append((u, k, w // 8))
    links = {}
    for edge in sent.keys() | got.keys():
        if not all(u in books for u in edge):
            continue
        for a, b in zip(sent[edge], got[edge], strict=True):
            assert a[2] == b[2]
            links[a[:2]], links[b[:2]] = b[:2], a[:2]
    return links


def closes(row, chart, observer, clock):
    clockword = 3 + chart[observer][1].index(clock)
    result = []
    armed = False
    for k, w in enumerate(row):
        if w % 8 == clockword:
            assert not armed
            armed = True
        elif armed and w % 8 < 3:
            result.append(k + 1)
            armed = False
    return result


def prefix(links, observer, anchor_length):
    """Least locally ordered, bilaterally matched prefixes of the seven enrolled homes."""
    upto = dict.fromkeys((*RING, ANCHOR), 0)
    todo = deque([(observer, anchor_length)])
    while todo:
        u, n = todo.popleft()
        last = upto[u]
        if n <= last:
            continue
        upto[u] = n
        for k in range(last, n):
            target = links.get((u, k))
            if target and target[0] in upto and target[1] + 1 > upto[target[0]]:
                todo.append((target[0], target[1] + 1))
    return upto


def unfinished_turn(first, last, doors):
    """Per-edge excess over the exterior counter from the two measured ready doors."""
    remainder = [doors[(first + k) % 3] for k in range((last - first) % 3)]
    return Counter(remainder)


def green(rhs):
    # Inverse of 3I minus the two nearest neighbours on the uniform six-ring.
    weights = (18, 7, 3, 2, 3, 7)
    return tuple(
        sum(Fraction(weights[(j - i) % N], 40) * rhs[j] for j in range(N))
        for i in range(N)
    )


def state(row, chart, books, cut):
    paid = Counter()
    inflow, delta, plus, minus, out = [], [], [], [], []
    for i, u in enumerate(RING):
        prev, following = RING[i - 1], RING[(i + 1) % N]
        dirs = chart[u][0]
        (ext,) = set(dirs) - set(RING)
        words = books[u][: cut[u]]
        sends = [w % 8 for w in words if w % 8 < 3]
        count = Counter(participants(chart, u, w) for w in words)
        h = row["initial"][str(u)][1]
        assert all(port == (h + k) % 3 for k, port in enumerate(sends))
        remainder = unfinished_turn(h, (h + len(sends)) % 3, dirs)
        plus.append(remainder[following] - remainder[ext])
        minus.append(remainder[prev] - remainder[ext])
        inflow.append(count[ext, u])
        delta.append(len(words) - 2 * len(sends))
        for v in dirs:
            paid[u, v] = count[u, v]
        out.append(count[u, ext])
    currents = tuple(
        paid[u, RING[(i + 1) % N]] - paid[RING[(i + 1) % N], u]
        for i, u in enumerate(RING)
    )
    circulation = sum(currents)
    assert circulation == sum(plus) - sum(minus)
    # Each completed internal ticket counts on both ends of this cut.
    rhs = tuple(
        inflow[i] - delta[i] + plus[i - 1] + minus[(i + 1) % N] - plus[i] - minus[i]
        for i in range(N)
    )
    assert green(rhs) == tuple(out)
    return currents, circulation, tuple(inflow), tuple(out), tuple(delta)


def run():
    data = load(HERE / "books.json.gz")
    original = load(HERE.parent / "wider.json.gz")
    for key, cohorts in data.items():
        delay = int(key.rsplit("/", 1)[1])
        controls = {}
        for arm, row in cohorts.items():
            chart = {int(u): v for u, v in row["charts"].items()}
            books = {int(u): bytes.fromhex(w) for u, w in row["pages"].items()}
            for u, book in books.items():
                if str(u) in original[key][arm]["books"]:
                    assert book.hex() == original[key][arm]["books"][str(u)]
            links = matching(chart, books)
            report = {}
            for observer, clock in ((ANCHOR, CLOCK), (RING[0], ANCHOR)):
                dates = closes(books[observer], chart, observer, clock)
                for offset in range(5, 10):
                    n = dates[offset + delay - 1]
                    cut = prefix(links, observer, n)
                    assert cut[observer] == n
                    curve, circ, *_ = state(row, chart, books, cut)
                    report[observer, offset] = curve, circ
            endpoint = state(row, chart, books, {u: len(w) for u, w in books.items()})
            assert endpoint[1] == -3
            controls[arm] = report
        blank = controls["blank"]
        assert set(controls) == {"blank", "both", "swapped", "left", "right"}
        assert controls["left"] == controls["right"] == blank
        joint = controls["both"]
        assert joint == controls["swapped"]
        changed = [tag for tag in blank if blank[tag] != joint[tag]]
        assert changed == [(RING[0], 6)]
        assert blank[RING[0], 6] == ((0, -1, 0, -1, 1, 0), -1)
        assert joint[RING[0], 6] == ((0, -1, 0, 0, 0, 1), 0)
        # Opposite orientation traverses the same six bonds in reverse.
        for report in (blank, joint):
            for curve, circ in report.values():
                assert sum(-v for v in reversed(curve)) == -circ
        print(
            key,
            "both ends of every face ticket verified; transient flank circulation difference +1",
        )


if __name__ == "__main__":
    assert __debug__
    run()

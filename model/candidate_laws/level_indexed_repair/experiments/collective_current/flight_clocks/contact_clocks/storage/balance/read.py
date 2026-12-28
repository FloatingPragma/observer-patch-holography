"""Score only received tickets. Rebuild all bilateral words independently."""

from collections import Counter, defaultdict
from functools import reduce
from itertools import groupby, islice
from hashlib import sha256
import gzip
import json
from operator import or_
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from .mount import LEVELS, MARKED, channels, mount, preparation, settings
else:
    sys.path.insert(0, str(HERE))
    from mount import LEVELS, MARKED, channels, mount, preparation, settings


def replay(layout, setting, chart, sink, words):
    near, order, original, labels = chart
    stock, target, muted = preparation(layout, setting)
    hand = {u: near[u].index(v) for u, v in target.items()}
    marks = {u: 0 for u in muted}
    events = defaultdict(bytearray)
    active = {u for u, n in stock.items() if n > 1}
    lane = 0
    while active:
        waiting = defaultdict(list)
        for u in sorted(active, reverse=True):
            if u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                k = hand.get(u, original[u])
                v = near[u][k]
                code = marks.get(u, labels[u])
                events[u].append(8 * code + k)
                stock[u] -= 1
                hand[u] = (k + 1) % 3
                if v != sink:
                    waiting[v].append((order[v].index(u), code))
            if stock[u] == 1:
                active.remove(u)
        lane ^= 1
        for v, messages in waiting.items():
            assert v % 2 == lane
            for slot, code in sorted(messages):
                stock[v] = stock.get(v, 0) + 1
                events[v].append(8 * code + 3 + slot)
                marks[v] = marks.get(v, labels[v]) | code
            if stock[v] > 1:
                active.add(v)
    assert events == words


def book(words, order, u):
    """Incoming payer and label, or None for a debit."""
    return [None if w % 8 < 3 else (order[u][w % 8 - 3], w // 8)
            for w in words.get(u, b"")]


def intakes(entries):
    for paid, rows in groupby(entries, key=bool):
        if paid:
            yield frozenset(h for h, _ in rows)


def one_reference(x, entries):
    groups = list(intakes(entries))
    if not any(x[7] in row for row in groups):
        return "missing"
    if groups[0] == {x[7], x[33]}:
        return "equal"
    return "early" if x[7] in groups[0] else "late"


def two_references(x, entries):
    """Use only the first two intakes, stopping as soon as the answer is known."""
    a, b, s = x[33], x[29], x[7]
    groups = list(islice(intakes(entries), 2))
    if not groups:
        return None
    if groups[0] == {s}:
        return 0
    if groups[0] == {a, s}:
        return 1
    if groups[0] == {a} and len(groups) > 1:
        return {frozenset({s}): 2, frozenset({s, b}): 3, frozenset({b}): 4}.get(groups[1])
    return None


def replies(x, first, second):
    def packet(entries):
        return next((row[1] for row in entries if row and row[0] == x[16]), None)

    return packet(first), packet(second)


def check_opening(layout, setting, chart, checks):
    """Compare the recorded enrolment pages to the laboratory manifest."""
    near, _, _, labels = chart
    x, paths, _ = layout
    arms = channels(x, paths)
    stocks, targets, muted = preparation(layout, setting)
    tags = [[0 if u in muted else labels[u] for u in arms[k]] for k in "SAB"]
    assert checks == [stocks[x[16]], near[x[16]].index(targets[x[16]]),
                      stocks[x[9]], stocks[x[35]], tags]
    assert all(not labels[x[h]] for h in (16, 18, 42, 46, 10, 44))


def codebook(tags):
    """Use only the three channel readings from an enrolled opening."""
    s, a, b = [reduce(or_, group) for group in tags]
    assert s and a and b and not ((s & a) | (a & b) | (s & b))
    return [(s, s | a), (s | a, s | a), (a, s | a), (a, s | a | b), (a, a | b)]


def archive():
    raw = gzip.decompress((HERE / "readings.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "ca961f2671ca4b8f8fc296d433e941f9e633966ded53c51ef7e6d2d51ba0a77b"
    for g in json.loads(raw):
        sites = {int(u): row for u, row in g["sites"].items()}
        near = {u: row[0] for u, row in sites.items()}
        hands = {u: row[1] for u, row in sites.items()}
        labels = {u: row[2] for u, row in sites.items()}
        level, family, sink = g["level"], g["family"], g["sink"]
        for face, lanes in g["cases"].items():
            centre = 2 * int(face) * 4**level
            layout = mount(level, centre, near, sink, family != "single")
            for reverse, shots in enumerate(lanes):
                order = {u: sorted((v for v in ns if v != sink), reverse=bool(reverse))
                         for u, ns in near.items()}
                for setting, data in zip(settings(family), shots, strict=True):
                    checks = None
                    if family == "marked":
                        checks, data = data
                    words = {u: bytes.fromhex(row) for u, row in data}
                    assert len(words) == len(data)
                    yield (level, family, int(face), reverse, setting, layout,
                           (near, order, hands, labels), sink, words, checks)


def enrolled(x, near, checks, seven):
    """Only recorded opening facts and the first receipts at 7 are visible."""
    stock, hand, at_nine, at_35, tags = checks
    armed = stock == 1 and near[x[16]][hand] == x[33]
    funded = at_nine == at_35 == 1 and all(any(arm) for arm in tags)
    source = len(seven) >= 2 and all(row and row[0] == x[18] for row in seven[:2])
    return armed and funded and source


def audit():
    sizes, counts, calls, controls = Counter(), Counter(), Counter(), Counter()
    seen, signatures, split = {}, defaultdict(set), defaultdict(set)
    tables = {}
    cases = set()
    for level, family, face, rev, setting, layout, chart, sink, words, checks in archive():
        near, order, _, labels = chart
        x = layout[0]
        style, full, left, right, flags = setting
        target = left + right
        at = book(words, order, x[16])
        replay(layout, setting, chart, sink, words)
        sizes[family] += 1
        sizes["entries"] += sum(map(len, words.values()))
        cases.add((level, family, face))
        if style == "full":
            # Validate the hidden setting against the actual outbound books.
            for site, n in [(25, left), (27, right)]:
                assert sum(w % 8 < 3 for w in words[x[site]]) == 1 + n
        if family == "single":
            delta = target - (style == "resident") - flags.bit_count()
            expected = ("missing" if style == "blank" else "early" if delta < 0
                        else "late" if delta > 0 else "equal")
            if full:
                assert one_reference(x, at) == expected
            payers = tuple(row[0] for row in at if row)
            key = level, setting
            if rev == 0:
                seen[key] = payers
            else:
                first = seen.pop(key)
                if expected == "missing":
                    assert first == payers == (x[33],)
                elif expected == "equal":
                    assert set(first) == {x[33], x[7]} and first == payers[::-1]
                else:
                    winner = x[7] if expected == "early" else x[33]
                    assert first == payers and first[0] == winner
            if style == "full":
                counts[expected] += 1
                for role in (0, 5, 7, 12):
                    signatures[level, rev, role].add(words[x[role]])
            continue

        direct = two_references(x, at)
        if style == "full":
            assert direct == target
            calls[family, target] += 1
        if family == "corners":
            continue
        check_opening(layout, setting, chart, checks)
        # Read the intact opening first. Muted controls face the same decoder.
        if all(any(arm) for arm in checks[-1]):
            table = codebook(checks[-1])
            assert tables.setdefault(level, table) == table
        cards = tables[level]
        seven = book(words, order, x[7])
        packets = replies(x, book(words, order, x[33]), seven)
        value = cards.index(packets) if packets in cards else None
        if enrolled(x, near, checks, seven):
            assert value == target and style == "full"
            for j in (0, 1):
                split[level, rev, j].add(packets[j])
        else:
            assert style != "full"
            controls[style, value] += 1
            if style == "blank":
                assert direct == value == 4
            if style.startswith("mute-"):
                assert direct == target

    assert counts == {"early": 3456, "equal": 1584, "late": 1872}
    assert controls["blank", 4] == 72 and sum(controls.values()) == 648
    assert Counter(n for n, k, _ in cases if k == "corners") == dict(
        zip(LEVELS, (16, 16, 14, 15, 20, 1), strict=True)
    )
    assert not seen and sizes == {
        "single": 20736, "corners": 1476, "marked": 720, "entries": 1832130
    }
    assert {k for k in cases if k[1] == "marked"} == {
        (level, "marked", face) for level, (face, _) in MARKED.items()
    }
    for level in LEVELS:
        for rev in (0, 1):
            for role in (0, 5, 7, 12):
                assert len(signatures[level, rev, role]) == (2 if level == 1 else 1)
    assert len(split) == 16 and set(map(len, split.values())) == {3}
    return sizes, counts, calls, controls


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for item in audit():
        print(dict(item))
